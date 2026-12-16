//! Opt-in typed LOOKUP. Never turn a remote template into an arbitrary URI resolver.
use std::collections::HashMap;
use std::ffi::OsStr;
use std::sync::{Arc, Mutex};

use anyhow::{Result, bail, ensure};
use rmcp::model::{
    ClientRequest, ListResourceTemplatesRequest, PaginatedRequestParams, ServerResult,
};
use serde_json::json;
use tokio::time::{Duration, timeout};

use crate::cache::Cache;
use crate::mcp::Client;
use crate::tree::{Entry, Node, Tree};
use crate::{Backend, FileKind, FsError, ROOT};

const BIO: u64 = 1 << 60;
const GENE: u64 = BIO + 1;
const CLINVAR: u64 = BIO + 2;
const REGION: u64 = BIO + 3;
const GRCH38: u64 = BIO + 4;
const FIRST: u64 = BIO + 16;
const END: u64 = BIO * 2;

const JSON: u8 = 1;
const MD: u8 = 2;
const VCV: u8 = 4;
const FASTA: u8 = 8;

impl crate::Attr {
    pub fn needs_size(&self) -> bool {
        self.kind == FileKind::File && self.size == 0 && (FIRST..END).contains(&self.ino)
    }

    /// Dynamic entries may be revoked. A journal's size can change between
    /// opens, and the size pinned to one descriptor must not leak to another.
    pub fn cache_timeout(&self, default: Duration) -> Duration {
        if self.journal || (BIO..END).contains(&self.ino) {
            Duration::ZERO
        } else {
            default
        }
    }
}

// An advertised template can only narrow this typed, local allowlist. The
// same row drives discovery, revocation, child names and URI construction.
struct Schema {
    bit: u8,
    parent: u64,
    index: usize,
    leaf: &'static str,
    uri: &'static str,
    mime: &'static str,
}

const SCHEMAS: &[Schema] = &[
    Schema {
        bit: JSON,
        parent: GENE,
        index: 1,
        leaf: "record.json",
        uri: "bio://gene/{symbol}/record.json",
        mime: "application/json",
    },
    Schema {
        bit: MD,
        parent: GENE,
        index: 2,
        leaf: "summary.md",
        uri: "bio://gene/{symbol}/summary.md",
        mime: "text/markdown",
    },
    Schema {
        bit: VCV,
        parent: CLINVAR,
        index: 0,
        leaf: "",
        uri: "bio://clinvar/{accession}",
        mime: "application/json",
    },
    Schema {
        bit: FASTA,
        parent: GRCH38,
        index: 0,
        leaf: "",
        uri: "bio://region/GRCh38/{interval}.fa",
        mime: "text/x-fasta",
    },
];

fn schema(parent: u64, index: usize) -> Option<&'static Schema> {
    SCHEMAS
        .iter()
        .find(|s| s.parent == parent && s.index == index)
}

fn template(uri: &str, mime: Option<&str>) -> Result<u8> {
    let Some(s) = SCHEMAS.iter().find(|s| s.uri == uri) else {
        return Ok(0);
    };
    ensure!(
        mime.is_none_or(|value| value == s.mime),
        "dynamic template MIME mismatch"
    );
    Ok(s.bit)
}

async fn discover(client: &Client) -> Result<u8> {
    let mut cursor = None;
    let mut mask = 0;
    for _ in 0..8 {
        let request = ListResourceTemplatesRequest::with_param(
            PaginatedRequestParams::default().with_cursor(cursor.take()),
        );
        let ServerResult::ListResourceTemplatesResult(page) = client
            .send_request(ClientRequest::ListResourceTemplatesRequest(request))
            .await?
        else {
            bail!("expected a resources/templates/list result");
        };
        ensure!(page.resource_templates.len() <= 64, "too many templates");
        for row in page.resource_templates {
            let flag = template(&row.uri_template, row.mime_type.as_deref())?;
            ensure!(mask & flag == 0, "duplicate dynamic template");
            mask |= flag;
        }
        cursor = page.next_cursor;
        if cursor.is_none() {
            return Ok(mask);
        }
        ensure!(
            cursor.as_ref().unwrap().len() <= 1024,
            "oversized template cursor"
        );
    }
    bail!("too many template pages")
}

async fn templates(client: &Client) -> Result<u8> {
    timeout(Duration::from_secs(5), discover(client)).await?
}

fn number(s: &str) -> Option<u32> {
    (!s.starts_with('0') && s.len() <= 9 && s.bytes().all(|b| b.is_ascii_digit()))
        .then(|| s.parse().ok())
        .flatten()
}

fn interval(name: &str) -> Option<()> {
    let (chrom, range) = name
        .strip_prefix("chr")?
        .strip_suffix(".fa")?
        .split_once(':')?;
    if !matches!(chrom, "X" | "Y" | "M" | "MT") && number(chrom)? > 22 {
        return None;
    }
    let (a, b) = range.split_once('-')?;
    (number(b)?.checked_sub(number(a)?)? < 10_000).then_some(())
}

fn allowed(parent: u64, name: &str) -> bool {
    if name.is_empty() || name.len() > 64 {
        return false;
    }
    match parent {
        GENE => {
            let alnum = |b: u8| b.is_ascii_uppercase() || b.is_ascii_digit();
            alnum(name.as_bytes()[0]) && name.bytes().all(|b| alnum(b) || b"_@.-".contains(&b))
        }
        CLINVAR => name.strip_prefix("VCV").is_some_and(|s| {
            s.len() == 9 && s != "000000000" && s.bytes().all(|b| b.is_ascii_digit())
        }),
        GRCH38 => interval(name).is_some(),
        _ => false,
    }
}

// A gene directory and its two possible children share a slot. A forgotten
// parent remains addressable while a child has kernel lookup references.
// Retire immediately at zero references. Numbers are never recycled, even
// across a guest reset. The ordinary bounded resource LRU may retain bytes.
struct Key {
    parent: u64,
    name: String,
    refs: [u64; 3],
}

#[derive(Default)]
struct Slots {
    by_name: HashMap<(u64, String), u64>,
    by_id: HashMap<u64, Key>,
    next: u64,
    nodes: usize,
}

fn base(ino: u64) -> u64 {
    ino & !3
}

impl Slots {
    fn admit(
        &mut self,
        parent: u64,
        name: &str,
        nodes: usize,
        limit: usize,
    ) -> Result<u64, FsError> {
        let pair = (parent, name.to_owned());
        if let Some(&id) = self.by_name.get(&pair) {
            return Ok(id);
        }
        if nodes > limit.saturating_sub(self.nodes) || FIRST + self.next >= END {
            return Err(FsError::SnapshotBudget);
        }
        let id = FIRST + self.next;
        self.next += 4;
        self.nodes += nodes;
        self.by_name.insert(pair, id);
        self.by_id.insert(
            id,
            Key {
                parent,
                name: name.to_owned(),
                refs: [0; 3],
            },
        );
        Ok(id)
    }

    fn id(&self, ino: u64) -> Option<(&Key, usize)> {
        let key = self.by_id.get(&base(ino))?;
        let index = (ino - base(ino)) as usize;
        (index == 0 || (index < 3 && key.parent == GENE)).then_some((key, index))
    }
}

type Listing = (&'static str, u64, FileKind);

#[derive(Default)]
pub(crate) struct Dynamic {
    server: usize,
    mask: u8,
    node_limit: usize,
    confirmed: tokio::sync::Mutex<(u64, u8)>,
    slots: Mutex<Slots>,
}

impl Dynamic {
    pub(crate) fn select(core: Option<usize>) -> Result<Option<usize>> {
        match std::env::var_os("MCPFS_DYNAMIC").as_deref() {
            None => Ok(None),
            Some(v) if v == "0" => Ok(None),
            Some(v) if v == "1" => {
                ensure!(
                    core.is_some(),
                    "dynamic lookup requires a stdio core in named mounts"
                );
                Ok(core)
            }
            _ => bail!("MCPFS_DYNAMIC must be 0 or 1"),
        }
    }

    pub(crate) async fn connect(
        tree: &Tree,
        backends: &[Backend],
        core: Option<usize>,
        node_limit: usize,
    ) -> Result<Self> {
        let Some(server) = core else {
            return Ok(Self::default());
        };
        ensure!(
            tree.node(ROOT).unwrap().child("bio").is_none(),
            "reserved dynamic root bio"
        );
        let backend = &backends[server];
        let epoch = backend.cache.catalog_epoch();
        let mask = templates(&backend.client).await?;
        let mut dynamic =
            Self::with_limit(mask, epoch, node_limit.saturating_sub(tree.node_count()))?;
        dynamic.server = server;
        Ok(dynamic)
    }

    fn with_limit(mask: u8, epoch: u64, available: usize) -> Result<Self> {
        ensure!(mask != 0, "no supported Biomount templates");
        let mut dynamic = Self {
            mask,
            confirmed: tokio::sync::Mutex::new((epoch, mask)),
            ..Self::default()
        };
        // Charge the visible directories and leave room for at least one
        // lookup of any admitted family, including its listable children.
        let fixed: usize = [ROOT, BIO, REGION]
            .into_iter()
            .map(|dir| dynamic.children(dir).len())
            .sum();
        ensure!(
            available >= fixed + dynamic.nodes_for(GENE),
            "catalog exceeds projected node limit"
        );
        dynamic.node_limit = available - fixed;
        Ok(dynamic)
    }

    fn nodes_for(&self, parent: u64) -> usize {
        if parent == GENE {
            1 + (self.mask & (JSON | MD)).count_ones() as usize
        } else {
            1
        }
    }

    // Templates form an upper bound fixed at mount. After list_changed, a
    // revoked template may still have a dentry, but it may not supply bytes.
    pub(crate) async fn prepare(&self, ino: u64, client: &Client, cache: &Cache) -> Result<()> {
        if !(FIRST..END).contains(&ino) {
            return Ok(());
        }
        let mut confirmed = self.confirmed.lock().await;
        let epoch = cache.catalog_epoch();
        if confirmed.0 != epoch {
            let mask = templates(client).await?;
            ensure!(
                cache.catalog_epoch() == epoch,
                "catalog changed during refresh"
            );
            *confirmed = (epoch, mask);
        }
        let slots = self.slots.lock().unwrap();
        let Some((key, index)) = slots.id(ino) else {
            bail!("retired inode")
        };
        let flag = schema(key.parent, index)
            .ok_or_else(|| anyhow::anyhow!("expected a template resource"))?
            .bit;
        ensure!(
            self.mask & confirmed.1 & flag != 0,
            "template no longer available"
        );
        Ok(())
    }

    fn parent(&self, ino: u64, slots: &Slots) -> Option<u64> {
        match ino {
            BIO => Some(ROOT),
            GENE if self.mask & (JSON | MD) != 0 => Some(BIO),
            CLINVAR if self.mask & VCV != 0 => Some(BIO),
            REGION if self.mask & FASTA != 0 => Some(BIO),
            GRCH38 if self.mask & FASTA != 0 => Some(REGION),
            _ => {
                let (key, index) = slots.id(ino)?;
                (key.parent == GENE && index == 0).then_some(GENE)
            }
        }
    }

    fn children(&self, ino: u64) -> Vec<Listing> {
        use FileKind::{Directory, File};
        let mut out = Vec::new();
        let mut add = |name, id, kind, bits| {
            if self.mask & bits != 0 {
                out.push((name, id, kind))
            }
        };
        match ino {
            ROOT => add("bio", BIO, Directory, u8::MAX),
            BIO => {
                add("gene", GENE, Directory, JSON | MD);
                add("clinvar", CLINVAR, Directory, VCV);
                add("region", REGION, Directory, FASTA);
            }
            REGION => add("GRCh38", GRCH38, Directory, FASTA),
            FIRST..END => {
                for field in SCHEMAS.iter().filter(|s| s.parent == GENE) {
                    add(field.leaf, ino + field.index as u64, File, field.bit);
                }
            }
            _ => (),
        }
        out
    }

    pub(crate) fn entries(&self, ino: u64) -> Vec<Listing> {
        if self.mask == 0 || ino == ROOT || !(BIO..END).contains(&ino) {
            return self.children(ino);
        }
        let Some(parent) = self.parent(ino, &self.slots.lock().unwrap()) else {
            return vec![];
        };
        let mut out = vec![
            (".", ino, FileKind::Directory),
            ("..", parent, FileKind::Directory),
        ];
        out.extend(self.children(ino));
        out
    }

    pub(crate) fn lookup(&self, parent: u64, name: &OsStr) -> Result<Option<u64>, FsError> {
        if self.mask == 0 || (parent != ROOT && !(BIO..END).contains(&parent)) {
            return Ok(None);
        }
        if parent == ROOT {
            return Ok((name == "bio").then_some(BIO));
        }
        let name = name.to_str().ok_or(FsError::NotFound)?;
        let mut slots = self.slots.lock().unwrap();
        let above = self.parent(parent, &slots).ok_or(FsError::NotDirectory)?;
        let id = match name {
            "." => return Ok(Some(parent)),
            ".." => return Ok(Some(above)),
            _ if allowed(parent, name) => {
                slots.admit(parent, name, self.nodes_for(parent), self.node_limit)?
            }
            _ => self
                .children(parent)
                .into_iter()
                .find(|(label, _, _)| *label == name)
                .map(|(_, ino, _)| ino)
                .ok_or(FsError::NotFound)?,
        };
        if let Some(k) = slots.by_id.get_mut(&base(id)) {
            let count = &mut k.refs[(id - base(id)) as usize];
            *count = count.checked_add(1).ok_or(FsError::SnapshotBudget)?;
        }
        Ok(Some(id))
    }

    pub(crate) fn node(&self, ino: u64) -> Option<Arc<Node>> {
        if self.mask == 0 || !(BIO..END).contains(&ino) {
            return None;
        }
        let slots = self.slots.lock().unwrap();
        let (parent, entry, nlink) = if let Some(parent) = self.parent(ino, &slots) {
            let subdirs = match ino {
                BIO | REGION => self.children(ino).len() as u32,
                _ => 0,
            };
            (parent, Entry::default(), 2 + subdirs)
        } else {
            let (key, index) = slots.id(ino)?;
            let field = schema(key.parent, index).filter(|f| self.mask & f.bit != 0)?;
            let parent = if index == 0 { key.parent } else { base(ino) };
            let arg = if key.parent == GRCH38 {
                key.name.strip_suffix(".fa")?
            } else {
                &key.name
            };
            let (prefix, rest) = field.uri.split_once('{')?;
            let (_, suffix) = rest.split_once('}')?;
            let uri = format!("{prefix}{arg}{suffix}");
            (
                parent,
                Entry::resource(&uri, &json!({"mimeType":field.mime})),
                1,
            )
        };
        Some(Arc::new(Node {
            parent,
            entry,
            nlink,
            server: self.server,
            children: vec![],
        }))
    }

    pub(crate) fn retired(&self, ino: u64) -> bool {
        (FIRST..END).contains(&ino) && self.slots.lock().unwrap().id(ino).is_none()
    }

    pub(crate) fn forget(&self, ino: u64, n: u64) -> Vec<u64> {
        if !(FIRST..END).contains(&ino) || n == 0 {
            return Vec::new();
        }
        let mut slots = self.slots.lock().unwrap();
        let id = base(ino);
        let Some(key) = slots.by_id.get_mut(&id) else {
            return Vec::new();
        };
        let Some(count) = key.refs.get_mut((ino - id) as usize) else {
            return Vec::new();
        };
        *count = count.saturating_sub(n);
        if key.refs != [0; 3] {
            return Vec::new();
        }
        let key = slots.by_id.remove(&id).unwrap();
        slots.nodes -= self.nodes_for(key.parent);
        slots.by_name.remove(&(key.parent, key.name));
        vec![id, id + 1, id + 2]
    }

    pub(crate) fn clear(&self) -> Vec<u64> {
        let mut slots = self.slots.lock().unwrap();
        slots.nodes = 0;
        slots.by_name.clear();
        slots
            .by_id
            .drain()
            .flat_map(|(id, _)| [id, id + 1, id + 2])
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tree::{MIME, URI};
    use std::os::unix::ffi::OsStrExt;

    fn configured(mask: u8) -> Dynamic {
        Dynamic::with_limit(mask, 0, usize::MAX).unwrap()
    }

    fn lookup(dynamic: &Dynamic, parent: u64, name: &str) -> u64 {
        dynamic.lookup(parent, OsStr::new(name)).unwrap().unwrap()
    }

    #[test]
    fn only_the_advertised_subset_and_exact_local_uris_are_visible() {
        assert!(Dynamic::default().entries(ROOT).is_empty());
        assert_eq!(Dynamic::default().lookup(ROOT, OsStr::new("bio")), Ok(None));
        let d = configured(JSON | VCV | FASTA);
        let bio = lookup(&d, ROOT, "bio");
        let gene = lookup(&d, bio, "gene");
        let tp53 = lookup(&d, gene, "TP53");
        assert_eq!(d.entries(gene).len(), 2);
        assert_eq!(d.entries(tp53).len(), 3);
        let id = lookup(&d, tp53, "record.json");
        assert_eq!(
            d.node(id).unwrap().entry.attrs[URI],
            b"bio://gene/TP53/record.json"
        );
        assert_eq!(
            d.lookup(tp53, OsStr::new("summary.md")),
            Err(FsError::NotFound)
        );
        assert!(d.node(id + 1).is_none());
        assert_eq!(d.lookup(id, OsStr::new("x")), Err(FsError::NotDirectory));
        let vcv = lookup(&d, lookup(&d, bio, "clinvar"), "VCV000018088");
        assert_eq!(
            d.node(vcv).unwrap().entry.attrs[URI],
            b"bio://clinvar/VCV000018088"
        );
        let region = lookup(&d, lookup(&d, bio, "region"), "GRCh38");
        let seq = lookup(&d, region, "chr11:5227001-5227003.fa");
        let node = d.node(seq).unwrap();
        assert_eq!(
            node.entry.attrs[URI],
            b"bio://region/GRCh38/chr11:5227001-5227003.fa"
        );
        assert_eq!(node.entry.attrs[MIME], b"text/x-fasta");
        assert_eq!(d.entries(CLINVAR).len(), 2);
        assert_eq!(d.entries(GRCH38).len(), 2);
    }

    #[test]
    fn invalid_names_fail_before_allocation() {
        let d = configured(JSON | MD | VCV | FASTA);
        let bad: &[(u64, &[&str])] = &[
            (
                GENE,
                &[
                    "",
                    ".foo",
                    "tp53",
                    "BRCA1/..",
                    "TP%2F53",
                    "A\0",
                    "A?foo",
                    "A#bar",
                    "A\\B",
                    "Α",
                    &"A".repeat(65),
                ],
            ),
            (
                CLINVAR,
                &["VCV000000000", "VCV1", "VCV000000001.1", "VCV00000000X"],
            ),
            (
                GRCH38,
                &[
                    "chr1:1-10001.fa",
                    "chr1:1-2.fa%00",
                    "chrX:0-2.fa",
                    "chrY:2-1.fa",
                    "chrMT:01-2.fa",
                    "chr23:1-2.fa",
                    "chr01:1-2.fa",
                    "chrX:1-1000000000.fa",
                ],
            ),
        ];
        for &(parent, names) in bad {
            for name in names {
                assert_eq!(
                    d.lookup(parent, OsStr::new(name)),
                    Err(FsError::NotFound),
                    "{name:?}"
                );
            }
        }
        assert_eq!(
            d.lookup(GENE, OsStr::from_bytes(&[255])),
            Err(FsError::NotFound)
        );
        assert!(d.slots.lock().unwrap().by_id.is_empty());
        assert!(allowed(GENE, &"A".repeat(64)));
        assert!(allowed(GENE, "HLA-DQA1"));
        assert!(allowed(CLINVAR, "VCV000000001"));
        assert!(allowed(GRCH38, "chr22:7-10006.fa"));
        assert!(allowed(GRCH38, "chrM:1-1.fa"));
        assert!(allowed(GRCH38, "chrMT:1-1.fa"));
    }

    #[test]
    fn references_pin_families_and_reset_never_reuses_an_inode() {
        let d = configured(MD);
        let id = lookup(&d, GENE, "TP53");
        let leaf = lookup(&d, id, "summary.md");
        assert_eq!(lookup(&d, id, "summary.md"), leaf);
        assert!(d.forget(id, 1).is_empty());
        assert!(d.forget(leaf, 1).is_empty());
        assert!(d.node(id).is_some());
        assert!(d.node(leaf).is_some());
        assert!(d.forget(leaf, 1).contains(&leaf));
        assert!(d.retired(id));
        assert!(d.node(leaf).is_none());
        let next = lookup(&d, GENE, "TP53");
        assert!(next > leaf);
        assert!(d.clear().contains(&next));
        assert!(d.retired(next));
        assert!(lookup(&d, GENE, "TP53") > next);
    }

    #[test]
    fn projected_node_limit_includes_fixed_directories_and_hidden_children() {
        let mask = JSON | MD | VCV | FASTA;
        assert!(Dynamic::with_limit(0, 0, usize::MAX).is_err());
        assert!(Dynamic::with_limit(mask, 0, 7).is_err());
        let d = Dynamic::with_limit(mask, 0, 8).unwrap();
        let id = lookup(&d, GENE, "BRCA1");
        assert_eq!(
            d.lookup(CLINVAR, OsStr::new("VCV000000001")),
            Err(FsError::SnapshotBudget)
        );
        d.forget(id, 1);
        for i in 1..=3 {
            lookup(&d, CLINVAR, &format!("VCV{i:09}"));
        }
        assert_eq!(
            d.lookup(GENE, OsStr::new("BRCA1")),
            Err(FsError::SnapshotBudget)
        );
        d.clear();
        assert!(lookup(&d, GENE, "BRCA1") > id);
    }

    #[test]
    fn typed_schema_refuses_mismatched_media_and_unknown_templates() {
        for schema in SCHEMAS {
            assert_eq!(template(schema.uri, Some(schema.mime)).unwrap(), schema.bit);
            assert!(template(schema.uri, Some("text/html")).is_err());
        }
        assert_eq!(template("file:///{path}", None).unwrap(), 0);
    }

    #[test]
    fn dot_lookups_do_not_pin_a_forgotten_family() {
        let d = configured(JSON);
        let parent = lookup(&d, GENE, "TP53");
        let child = lookup(&d, parent, "record.json");
        for _ in 0..16 {
            assert_eq!(lookup(&d, parent, "."), parent);
            assert_eq!(lookup(&d, parent, ".."), GENE);
        }
        assert!(d.forget(parent, 1).is_empty());
        assert!(d.forget(child, 1).contains(&parent));
    }

    #[test]
    fn no_forget_walk_is_limited_only_by_the_projected_node_budget() {
        const KEYS: usize = 30_000;
        let d = Dynamic::with_limit(JSON, 0, 2 + 2 * KEYS).unwrap();
        let first = lookup(&d, GENE, "0");
        for i in 1..KEYS {
            lookup(&d, GENE, &i.to_string());
        }
        assert_eq!(
            d.lookup(GENE, OsStr::new("NEW")),
            Err(FsError::SnapshotBudget)
        );
        assert_eq!(lookup(&d, GENE, "0"), first);
        assert!(d.forget(first, 2).contains(&first));
        assert_ne!(lookup(&d, GENE, "NEW"), first);
        assert_eq!(d.entries(GENE).len(), 2);
    }

    #[tokio::test]
    async fn templates_paginate_and_list_changed_revokes_access_on_next_open() {
        let fixture = r#"
import json, sys
sent = False
for line in sys.stdin:
    req = json.loads(line)
    if 'id' not in req:
        continue
    if req['method'] == 'initialize':
        result = dict(protocolVersion='2025-11-25', capabilities={'resources': {'listChanged': True}},
                      serverInfo={'name': 'fixture', 'version': '1'})
    elif req['method'] == 'resources/templates/list':
        if sent:
            result = {'resourceTemplates': []}
        elif req.get('params', {}).get('cursor') == 'next':
            sent = True
            result = {'resourceTemplates': [{'name': 'gene', 'uriTemplate': 'bio://gene/{symbol}/record.json'}]}
        else:
            result = {'resourceTemplates': [{'name': 'skip', 'uriTemplate': 'file:///{path}'}], 'nextCursor': 'next'}
    elif req['method'] == 'ping':
        print(json.dumps({'jsonrpc':'2.0', 'method': 'notifications/resources/list_changed'}), flush=True)
        result = {}
    else:
        raise RuntimeError(req['method'])
    print(json.dumps(dict(jsonrpc='2.0', id=req['id'], result=result)), flush=True)
"#;
        let command = ["python3".into(), "-c".into(), fixture.into()];
        let service = crate::mcp::connect("stdio://", &command, None, &[], true)
            .await
            .unwrap();
        let client = service.peer();
        let cache = service.service();
        let mask = templates(client).await.unwrap();
        assert_eq!(mask, JSON);
        let d = configured(mask);
        let id = lookup(&d, lookup(&d, GENE, "BRCA1"), "record.json");
        d.prepare(id, client, cache).await.unwrap();
        client
            .send_request(ClientRequest::PingRequest(Default::default()))
            .await
            .unwrap();
        timeout(Duration::from_secs(3), async {
            while cache.catalog_epoch() == 0 {
                tokio::time::sleep(Duration::from_millis(5)).await;
            }
        })
        .await
        .unwrap();
        let err = d.prepare(id, client, cache).await.unwrap_err();
        assert!(err.to_string().contains("template no longer available"));
        service.cancel().await.unwrap();
    }
}
