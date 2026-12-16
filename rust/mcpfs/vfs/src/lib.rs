// Modified by the Biomount project. See UPSTREAM.md for the origin and changes.
mod cache;
mod catalog_budget;
mod catalog_result;
mod dynamic;
mod http;
mod mcp;
mod observed;
mod paged;
mod search;
mod session;
mod stdio;
mod tool;
mod tree;

use std::borrow::Cow;
use std::collections::HashMap;
use std::ffi::OsStr;
use std::ops::Range;
use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, SystemTime};

use serde_json::{Map, Value, json};
use sha2::{Digest, Sha256};
use tokio::sync::{OwnedSemaphorePermit, Semaphore};

use crate::cache::{Cache, FetchTime};
use crate::tree::{Entry, Kind, MIME, Node, Tree};

pub use catalog_budget::CatalogLimits;
pub use search::run as search_script;
pub use session::{Server, Sessions, parse_mount};
pub use tool::input as tool_input;

pub const ROOT: u64 = tree::ROOT;
pub const MAX_TOOL_INPUT: usize = 8 * 1024 * 1024;
const SHA256: &str = "user.bio.sha256";
type BioAttrs = std::collections::BTreeMap<&'static str, Vec<u8>>;
fn attr_bytes(attrs: &BioAttrs) -> usize {
    attrs
        .values()
        .map(|v| size_of::<(&str, Vec<u8>)>() + v.capacity())
        .sum()
}

enum NodeRef<'a> {
    Catalog(&'a Node),
    Template(Arc<Node>),
}

impl std::ops::Deref for NodeRef<'_> {
    type Target = Node;
    fn deref(&self) -> &Node {
        match self {
            Self::Catalog(node) => node,
            Self::Template(node) => node,
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum FsError {
    NotFound,
    NotDirectory,
    IsDirectory,
    BadHandle,
    NoAttribute,
    NotTool,
    TooManyOpenFiles,
    SnapshotBudget,
    Io,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum FileKind {
    Directory,
    File,
}

impl FileKind {
    fn of(node: &Node) -> Self {
        match node.entry.kind {
            Kind::Directory => Self::Directory,
            _ => Self::File,
        }
    }
}

pub struct Attr {
    journal: bool,
    pub ino: u64,
    pub size: u64,
    pub perm: u16,
    pub kind: FileKind,
    pub nlink: u32,
    pub timestamp: SystemTime,
    pub modified: SystemTime,
}

pub struct DirEntry<'a> {
    pub name: &'a str,
    pub ino: u64,
    pub kind: FileKind,
    pub next_offset: usize,
}

pub struct Opened {
    pub fh: u64,
    pub immutable: bool,
}

/// Pin the open description before handing a read to a bounded worker.
pub struct PreparedRead {
    file: Arc<OpenFile>,
    fh: u64,
    offset: u64,
    size: u32,
}

impl PreparedRead {
    pub fn paged(&self) -> bool {
        self.file.paged.is_some()
    }
}

pub struct ReadBytes {
    file: Arc<OpenFile>,
    range: Range<usize>,
    page: Option<Vec<u8>>,
}

impl AsRef<[u8]> for ReadBytes {
    fn as_ref(&self) -> &[u8] {
        self.page
            .as_deref()
            .unwrap_or_else(|| &self.file.bytes[self.range.clone()])
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ToolStatus {
    Json,
    Error,
    Text,
}

pub struct ToolOutput {
    /// Compact JSON, including the encoded string for verbatim text.
    pub bytes: Vec<u8>,
    pub status: ToolStatus,
}

struct OpenFile {
    paged: Option<usize>,
    ino: u64,
    bytes: Arc<[u8]>,
    modified: SystemTime,
    _handle: Option<OwnedSemaphorePermit>,
    _snapshot: Option<OwnedSemaphorePermit>,
    _report: Option<OwnedSemaphorePermit>,
}

/// Optional limits for adapters serving untrusted filesystem clients.
pub struct OpenLimits {
    pub handles: usize,
    pub snapshot_bytes: usize,
}

struct OpenBudget {
    handles: Arc<Semaphore>,
    snapshots: Arc<Semaphore>,
}

struct ObservedResource {
    bio: BioAttrs,
    size: u64,
    mime: Option<String>,
    digest: [u8; 32],
    fetched: FetchTime,
    modified: SystemTime,
}

impl ObservedResource {
    fn attr_bytes(&self) -> usize {
        self.mime.as_ref().map_or(0, String::capacity) + attr_bytes(&self.bio)
    }
}

#[derive(Default)]
struct Handles {
    open: HashMap<u64, Arc<OpenFile>>,
    // Attributes remain available after the cached bytes are evicted.
    observed: HashMap<u64, ObservedResource>,
    observed_attr_bytes: usize,
}

impl Handles {
    fn discard(&mut self, retired: Vec<u64>) {
        for ino in retired {
            if let Some(old) = self.observed.remove(&ino) {
                self.observed_attr_bytes -= old.attr_bytes();
            }
        }
    }
    fn observe(
        &mut self,
        ino: u64,
        mut resource: ObservedResource,
        attr_budget: usize,
    ) -> Result<SystemTime, FsError> {
        let previous = self.observed.get(&ino);
        if let Some(previous) = previous {
            let unchanged = previous.digest == resource.digest;
            // An in-flight fetch can finish after a newer one if invalidation
            // detached its cache slot. Give it a snapshot without rolling back stat.
            if previous.fetched.started > resource.fetched.started {
                return Ok(if unchanged {
                    previous.modified
                } else {
                    resource.fetched.timestamp
                });
            }
            resource.modified = if unchanged {
                previous.modified
            } else {
                resource
                    .fetched
                    .timestamp
                    .max(previous.modified + Duration::from_nanos(1))
            };
        }
        // Never silently strip provenance. Reserve all attributes before
        // replacing the previous revision or publishing a handle to the log.
        let kept = self.observed_attr_bytes - previous.map_or(0, ObservedResource::attr_bytes);
        let cost = resource.attr_bytes();
        if cost > attr_budget.saturating_sub(kept) {
            return Err(FsError::SnapshotBudget);
        }
        self.observed_attr_bytes = kept + cost;
        let modified = resource.modified;
        self.observed.insert(ino, resource);
        Ok(modified)
    }
}

struct Backend {
    client: mcp::Client,
    cache: Cache,
    peer_domain: Option<String>,
}

impl Backend {
    // Keep core URIs compatible with the snapshot reader. A peer advertising
    // the same URI or tool name must not generate a core observation.
    fn observed_key<'a>(&self, name: &'a str) -> Cow<'a, str> {
        match &self.peer_domain {
            None => Cow::Borrowed(name),
            Some(domain) => Cow::Owned(format!("\0peer\0{domain}\0{name}")),
        }
    }
}

/// A frozen MCP namespace with live clients, cached resource reads and open handles.
pub struct Vfs {
    tree: Tree,
    dynamic: dynamic::Dynamic,
    observer: Option<observed::Observed>,
    reports: Arc<Semaphore>,
    paged: Vec<(String, paged::Paged)>,
    backends: Vec<Backend>,
    core: Option<usize>,
    named: bool,
    handles: Mutex<Handles>,
    attr_budget: usize,
    open_budget: Option<OpenBudget>,
    next: AtomicU64,
    mounted: SystemTime,
}

impl Vfs {
    /// Discover the namespace, embed the helper path and apply any open-file limits.
    pub async fn connect(
        servers: Vec<Server>,
        helper: &Path,
        limits: Option<OpenLimits>,
    ) -> anyhow::Result<(Arc<Self>, Sessions)> {
        Self::connect_with_catalog_limits(servers, helper, limits, CatalogLimits::default()).await
    }

    pub async fn connect_with_catalog_limits(
        servers: Vec<Server>,
        helper: &Path,
        limits: Option<OpenLimits>,
        mut catalog: CatalogLimits,
    ) -> anyhow::Result<(Arc<Self>, Sessions)> {
        let open_budget = if let Some(limits) = limits {
            anyhow::ensure!(
                limits.handles <= Semaphore::MAX_PERMITS
                    && limits.snapshot_bytes <= Semaphore::MAX_PERMITS,
                "open limits exceed semaphore capacity"
            );
            Some(OpenBudget {
                handles: Arc::new(Semaphore::new(limits.handles)),
                snapshots: Arc::new(Semaphore::new(limits.snapshot_bytes)),
            })
        } else {
            None
        };
        let observer = match std::env::var_os("MCPFS_OBSERVE").as_deref() {
            None => None,
            Some(v) if v == "0" => None,
            Some(v) if v == "1" => Some(observed::Observed::default()),
            _ => anyhow::bail!("MCPFS_OBSERVE must be 0 or 1"),
        };
        let core = Server::core_index(&servers);
        let templates = dynamic::Dynamic::select(core)?;
        let named = servers.first().is_some_and(|s| s.name().is_some());
        let domains = servers
            .iter()
            .enumerate()
            .map(|(i, s)| {
                s.name()
                    .filter(|_| core != Some(i))
                    .map(|name| format!("{:x}", Sha256::digest(name)))
            })
            .collect::<Vec<_>>();
        // Consume the local broker before any stdio process is spawned.
        let paged = paged::Paged::connect()?;
        let node_limit = catalog.nodes;
        let extra =
            3 * usize::from(observer.is_some()) + paged.len() + usize::from(!paged.is_empty());
        catalog.nodes = catalog
            .nodes
            .checked_sub(extra)
            .ok_or_else(|| anyhow::anyhow!("catalog exceeds projected node limit"))?;
        let (mut tree, sessions) = session::start_servers(servers, helper, catalog).await?;
        let backends: Vec<_> = sessions
            .0
            .iter()
            .zip(domains)
            .map(|(service, peer_domain)| Backend {
                client: service.peer().clone(),
                cache: service.service().clone(),
                peer_domain,
            })
            .collect();
        let setup = async {
            if observer.is_some() {
                let journal = |stream, mime: &[u8]| Entry {
                    kind: Kind::Readset(stream),
                    attrs: BioAttrs::from([
                        (MIME, mime.to_vec()),
                        ("user.bio.privacy_class", b"private".to_vec()),
                    ]),
                    size: 0,
                };
                tree.add_local(
                    ".session",
                    [
                        ("readset.json", journal(false, b"application/json")),
                        ("events.ndjson", journal(true, b"application/x-ndjson")),
                    ],
                )?;
            }
            if !paged.is_empty() {
                let files = paged.iter().enumerate().map(|(index, (name, p))| {
                    let attrs = [
                        (MIME, p.mime()),
                        (SHA256, p.sha256.as_str()),
                        ("user.bio.privacy_class", "private"),
                        ("user.bio.projection_id", &p.projection_id),
                        (
                            "user.bio.io_mode",
                            if p.immutable { "fs-verity" } else { "direct" },
                        ),
                        ("user.bio.merkle_root", &p.merkle_root),
                        ("user.bio.release", &p.release),
                        ("user.bio.assembly", &p.assembly),
                    ]
                    .into_iter()
                    .map(|(key, v)| (key, v.as_bytes().to_vec()))
                    .collect();
                    (
                        name.as_str(),
                        Entry {
                            kind: Kind::Paged(index),
                            attrs,
                            size: p.len(),
                        },
                    )
                });
                tree.add_local("local", files)?;
            }
            dynamic::Dynamic::connect(&tree, &backends, templates, node_limit).await
        }
        .await;
        let dynamic = match setup {
            Ok(value) => value,
            Err(error) => {
                let _ = sessions.shutdown().await;
                return Err(error);
            }
        };
        let vfs = Self {
            tree,
            dynamic,
            observer,
            reports: Arc::new(Semaphore::new(8)),
            paged,
            backends,
            core,
            named,
            handles: Mutex::default(),
            attr_budget: catalog.bytes,
            open_budget,
            next: AtomicU64::new(1),
            mounted: SystemTime::now(),
        };
        Ok((Arc::new(vfs), sessions))
    }

    fn node(&self, ino: u64) -> Result<NodeRef<'_>, FsError> {
        self.tree
            .node(ino)
            .map(NodeRef::Catalog)
            .or_else(|| self.dynamic.node(ino).map(NodeRef::Template))
            .ok_or(FsError::NotFound)
    }

    pub fn lookup(&self, parent: u64, name: &OsStr) -> Result<Attr, FsError> {
        if let Some(ino) = self.dynamic.lookup(parent, name)? {
            return self.attr(ino, None);
        }
        let dir = self.node(parent)?;
        if FileKind::of(&dir) != FileKind::Directory {
            return Err(FsError::NotDirectory);
        }
        let ino = match name.to_str() {
            Some(".") => parent,
            Some("..") => dir.parent,
            Some(name) => dir.child(name).ok_or(FsError::NotFound)?,
            None => return Err(FsError::NotFound),
        };
        self.attr(ino, None)
    }

    pub fn attr(&self, ino: u64, fh: Option<u64>) -> Result<Attr, FsError> {
        // LOOKUP references may be forgotten before the last open description.
        if let Some(id) = fh
            && self.dynamic.retired(ino)
        {
            let handles = self.handles.lock().unwrap();
            let file = handles
                .open
                .get(&id)
                .filter(|f| f.ino == ino)
                .ok_or(FsError::BadHandle)?;
            return Ok(Attr {
                journal: false,
                ino,
                size: file.bytes.len() as u64,
                perm: 0o400,
                kind: FileKind::File,
                nlink: 1,
                timestamp: self.mounted,
                modified: file.modified,
            });
        }
        let node = self.node(ino)?;
        let (perm, size, modified) = match &node.entry.kind {
            Kind::Directory => (0o500, 0, self.mounted),
            Kind::Tool(tool) => (0o500, tool.script.len() as u64, self.mounted),
            Kind::Search(script) => (0o500, script.len() as u64, self.mounted),
            Kind::Paged(_) => (0o400, node.entry.size, self.mounted),
            Kind::Readset(stream) => {
                let pinned = fh.and_then(|id| {
                    self.handles
                        .lock()
                        .unwrap()
                        .open
                        .get(&id)
                        .filter(|file| file.ino == ino)
                        .map(|file| file.bytes.len())
                });
                let size = pinned.unwrap_or_else(|| self.observer.as_ref().unwrap().len(*stream));
                (0o400, size as u64, self.mounted)
            }
            Kind::Resource(_) => {
                let handles = self.handles.lock().unwrap();
                let (size, modified) = fh
                    .and_then(|id| handles.open.get(&id))
                    .filter(|file| file.ino == ino)
                    .map(|file| (file.bytes.len() as u64, file.modified))
                    .or_else(|| {
                        handles
                            .observed
                            .get(&ino)
                            .map(|entry| (entry.size, entry.modified))
                    })
                    .unwrap_or((node.entry.size, self.mounted));
                (0o400, size, modified)
            }
        };
        Ok(Attr {
            journal: matches!(node.entry.kind, Kind::Readset(_)),
            ino,
            size,
            perm,
            kind: FileKind::of(&node),
            nlink: node.nlink + u32::from(ino == ROOT && !self.dynamic.entries(ROOT).is_empty()),
            timestamp: self.mounted,
            modified,
        })
    }

    pub fn readdir(
        &self,
        ino: u64,
        offset: usize,
    ) -> Result<impl Iterator<Item = DirEntry<'_>>, FsError> {
        if FileKind::of(&*self.node(ino)?) != FileKind::Directory {
            return Err(FsError::NotDirectory);
        }
        // Seek directly into large static catalogs before appending the bounded overlay.
        let dir = self.tree.node(ino);
        let count = dir.map_or(0, |dir| 2 + dir.children.len());
        let catalog = dir.into_iter().flat_map(move |dir| {
            [(".", ino), ("..", dir.parent)]
                .into_iter()
                .skip(offset)
                .chain(
                    dir.children
                        .iter()
                        .skip(offset.saturating_sub(2))
                        .map(|(name, id)| (name.as_str(), *id)),
                )
                .map(|(name, id)| (name, id, FileKind::of(self.tree.node(id).unwrap())))
        });
        Ok(catalog
            .chain(
                self.dynamic
                    .entries(ino)
                    .into_iter()
                    .skip(offset.saturating_sub(count)),
            )
            .enumerate()
            .map(move |(index, (name, ino, kind))| DirEntry {
                name,
                ino,
                kind,
                next_offset: offset + index + 1,
            }))
    }

    async fn fetch(
        &self,
        ino: u64,
        node: &NodeRef<'_>,
        resource: &tree::Resource,
    ) -> Result<cache::Data, FsError> {
        let backend = &self.backends[node.server];
        self.dynamic
            .prepare(ino, &backend.client, &backend.cache)
            .await
            .map_err(|_| FsError::Io)?;
        backend
            .cache
            .read(&backend.client, resource)
            .await
            .map_err(|e| {
                if matches!(e.downcast_ref::<rmcp::service::ServiceError>(),
                            Some(rmcp::service::ServiceError::McpError(err))
                                if err.code == rmcp::model::ErrorCode::RESOURCE_NOT_FOUND)
                {
                    return FsError::NotFound;
                }
                // Dynamic identifiers can disclose research interests.
                if matches!(node, NodeRef::Catalog(_)) {
                    eprintln!("mcpfs: resources/read: {e:#}");
                }
                FsError::Io
            })
    }

    /// Linux sendfile clients can treat an initial i_size of zero as EOF
    /// without attempting a read. Resolve only the explicitly named leaf.
    /// Fetching metadata never opens a handle or credits observed bytes.
    pub async fn describe(&self, attr: Attr) -> Result<Attr, FsError> {
        if !attr.needs_size() {
            return Ok(attr);
        }
        let ino = attr.ino;
        let node = self.node(ino)?;
        let Kind::Resource(resource) = &node.entry.kind else {
            return Ok(attr);
        };
        let data = self.fetch(ino, &node, resource).await?;
        let mut handles = self.handles.lock().unwrap();
        if self.dynamic.retired(ino) {
            return Err(FsError::NotFound);
        }
        handles.observe(
            ino,
            ObservedResource {
                bio: data.bio,
                size: data.bytes.len() as u64,
                mime: data.mime,
                digest: data.digest,
                fetched: data.fetched,
                modified: self.mounted,
            },
            self.attr_budget,
        )?;
        drop(handles);
        self.attr(ino, None)
    }

    pub async fn open(&self, ino: u64) -> Result<Opened, FsError> {
        let node = self.node(ino)?;
        if matches!(node.entry.kind, Kind::Directory) {
            return Err(FsError::IsDirectory);
        }
        let handle = self
            .open_budget
            .as_ref()
            .map(|budget| {
                budget
                    .handles
                    .clone()
                    .try_acquire_owned()
                    .map_err(|_| FsError::TooManyOpenFiles)
            })
            .transpose()?;
        // Local FUSE can run without an OpenBudget. Still bound simultaneously
        // retained copies of the volatile journal, including in-flight reads.
        let report = matches!(node.entry.kind, Kind::Readset(_))
            .then(|| {
                self.reports
                    .clone()
                    .try_acquire_owned()
                    .map_err(|_| FsError::TooManyOpenFiles)
            })
            .transpose()?;
        let (bytes, metadata) = match &node.entry.kind {
            Kind::Directory => unreachable!(),
            Kind::Tool(tool) => (tool.script.clone(), None),
            Kind::Search(script) => (script.clone(), None),
            Kind::Readset(stream) => (self.observer.as_ref().unwrap().export(*stream), None),
            Kind::Paged(_) => (Arc::from([]), None),
            Kind::Resource(resource) => {
                let data = self.fetch(ino, &node, resource).await?;
                (
                    data.bytes,
                    Some((
                        data.mime,
                        data.digest,
                        data.fetched,
                        data.bio,
                        &resource.uri,
                    )),
                )
            }
        };
        // The catalog already owns script bytes. Charge each resource snapshot,
        // including shared cache hits, so cache eviction cannot increase this budget.
        let snapshot = self
            .open_budget
            .as_ref()
            .filter(|_| {
                (metadata.is_some() || matches!(node.entry.kind, Kind::Readset(_)))
                    && !bytes.is_empty()
            })
            .map(|budget| {
                let size = u32::try_from(bytes.len()).map_err(|_| FsError::SnapshotBudget)?;
                budget
                    .snapshots
                    .clone()
                    .try_acquire_many_owned(size)
                    .map_err(|_| FsError::SnapshotBudget)
            })
            .transpose()?;
        let fh = self.next.fetch_add(1, Ordering::Relaxed);
        let paged = match node.entry.kind {
            Kind::Paged(index) => Some(index),
            _ => None,
        };
        let immutable = matches!(node.entry.kind, Kind::Search(_) | Kind::Tool(_))
            || paged.is_some_and(|i| self.paged[i].1.immutable);
        let mut handles = self.handles.lock().unwrap();
        if self.dynamic.retired(ino) {
            return Err(FsError::NotFound);
        }
        if let (Some(i), Some(log)) = (paged, &self.observer) {
            log.paged(fh, &self.paged[i].1.projection_id, node.entry.size);
        }
        let modified = if let Some((mime, digest, fetched, bio, uri)) = metadata {
            let time = handles.observe(
                ino,
                ObservedResource {
                    bio,
                    size: bytes.len() as u64,
                    mime,
                    digest,
                    fetched,
                    modified: self.mounted,
                },
                self.attr_budget,
            )?;
            if let Some(log) = &self.observer {
                let key = self.backends[node.server].observed_key(uri);
                log.open(fh, &key, &digest, bytes.len() as u64);
            }
            time
        } else {
            self.mounted
        };
        handles.open.insert(
            fh,
            Arc::new(OpenFile {
                paged,
                ino,
                bytes,
                modified,
                _handle: handle,
                _snapshot: snapshot,
                _report: report,
            }),
        );
        Ok(Opened { fh, immutable })
    }

    pub fn read(&self, ino: u64, fh: u64, offset: u64, size: u32) -> Result<ReadBytes, FsError> {
        self.read_prepared(self.prepare_read(ino, fh, offset, size)?)
    }

    pub fn prepare_read(
        &self,
        ino: u64,
        fh: u64,
        offset: u64,
        size: u32,
    ) -> Result<PreparedRead, FsError> {
        let file = self
            .handles
            .lock()
            .unwrap()
            .open
            .get(&fh)
            .filter(|file| file.ino == ino)
            .cloned()
            .ok_or(FsError::BadHandle)?;
        Ok(PreparedRead {
            file,
            fh,
            offset,
            size,
        })
    }

    pub fn read_prepared(&self, read: PreparedRead) -> Result<ReadBytes, FsError> {
        let PreparedRead {
            file,
            fh,
            offset,
            size,
        } = read;
        if let Some(i) = file.paged {
            let page = self.paged[i].1.read(offset, size)?;
            if let Some(log) = &self.observer {
                log.read(fh, offset, page.len());
            }
            return Ok(ReadBytes {
                file,
                range: 0..0,
                page: Some(page),
            });
        }
        let start = usize::try_from(offset)
            .unwrap_or(usize::MAX)
            .min(file.bytes.len());
        let end = start.saturating_add(size as usize).min(file.bytes.len());
        if let Some(log) = &self.observer {
            log.read(fh, offset, end - start);
        }
        Ok(ReadBytes {
            file,
            page: None,
            range: start..end,
        })
    }

    pub fn release(&self, ino: u64, fh: u64) -> bool {
        let file = {
            let mut handles = self.handles.lock().unwrap();
            if !handles.open.get(&fh).is_some_and(|file| file.ino == ino) {
                return false;
            }
            if let Some(log) = &self.observer {
                log.release(fh);
            }
            handles.open.remove(&fh)
        };
        file.is_some()
    }

    pub fn forget(&self, ino: u64, n: u64) {
        let retired = self.dynamic.forget(ino, n);
        if !retired.is_empty() {
            self.handles.lock().unwrap().discard(retired);
        }
    }

    pub fn clear_handles(&self) {
        let mut handles = self.handles.lock().unwrap();
        let open = std::mem::take(&mut handles.open);
        handles.discard(self.dynamic.clear());
        if let Some(log) = &self.observer {
            log.clear_handles();
        }
        drop(handles);
        drop(open);
    }

    pub fn getxattr(&self, ino: u64, name: &OsStr) -> Result<Cow<'_, [u8]>, FsError> {
        let node = self.node(ino)?;
        let name = name.to_str().ok_or(FsError::NoAttribute)?;
        if let Some(entry) = self.handles.lock().unwrap().observed.get(&ino) {
            if name == MIME
                && let Some(mime) = &entry.mime
            {
                return Ok(Cow::Owned(mime.as_bytes().to_vec()));
            }
            if name == SHA256 {
                let digest = sha2::digest::Output::<sha2::Sha256>::from(entry.digest);
                return Ok(Cow::Owned(format!("{digest:x}").into_bytes()));
            }
            if let Some(value) = entry.bio.get(name) {
                return Ok(Cow::Owned(value.clone()));
            }
        }
        match node {
            NodeRef::Catalog(n) => n.entry.attrs.get(name).map(|v| Cow::Borrowed(v.as_slice())),
            NodeRef::Template(n) => n.entry.attrs.get(name).cloned().map(Cow::Owned),
        }
        .ok_or(FsError::NoAttribute)
    }

    pub fn listxattr(&self, ino: u64) -> Result<Vec<&'static str>, FsError> {
        let node = self.node(ino)?;
        let mut names: Vec<_> = node.entry.attrs.keys().copied().collect();
        if let Some(entry) = self.handles.lock().unwrap().observed.get(&ino) {
            if !node.entry.attrs.contains_key(MIME) && entry.mime.is_some() {
                names.push(MIME);
            }
            names.push(SHA256);
            names.extend(entry.bio.keys().copied());
        }
        Ok(names)
    }

    pub fn named_mount(&self) -> bool {
        self.named
    }

    /// Bypass the merged namespace even for unambiguous peer tools.
    pub fn control_tool(&self, name: &str) -> Option<u64> {
        let core = self.core?;
        let root = self.tree.node(ROOT)?;
        let server = if self.named {
            self.tree.node(root.child("core")?)?
        } else {
            root
        };
        let tools = self.tree.node(server.child("tools")?)?;
        let ino = tools.child(name)?;
        let node = self.tree.node(ino)?;
        (node.server == core && matches!(node.entry.kind, Kind::Tool(_))).then_some(ino)
    }

    pub fn validate_tool(&self, ino: u64, fh: u64) -> Result<(), FsError> {
        if !matches!(
            self.tree.node(ino).map(|node| &node.entry.kind),
            Some(Kind::Tool(_))
        ) {
            return Err(FsError::NotTool);
        }
        let handles = self.handles.lock().unwrap();
        if !handles.open.get(&fh).is_some_and(|file| file.ino == ino) {
            return Err(FsError::BadHandle);
        }
        Ok(())
    }

    pub async fn invoke(
        &self,
        ino: u64,
        fh: u64,
        arguments: Map<String, Value>,
    ) -> Result<ToolOutput, FsError> {
        self.validate_tool(ino, fh)?;
        let node = self.node(ino)?;
        let Kind::Tool(tool) = &node.entry.kind else {
            return Err(FsError::NotTool);
        };
        let backend = &self.backends[node.server];
        let has_schema = node.entry.attrs.contains_key("user.mcp.output_schema");
        let input = self
            .observer
            .as_ref()
            .map(|log| (log, observed::arguments(&arguments)));
        let result = mcp::call(&backend.client, &tool.name, arguments, has_schema).await;
        // A mutating or unannotated tool may change state even when it fails.
        if !tool.read_only {
            backend.cache.clear();
        }
        let output = result.unwrap_or_else(|error| ToolOutput {
            bytes: serde_json::to_vec(&json!({"error": {"message": error.to_string()}})).unwrap(),
            status: ToolStatus::Error,
        });
        if let Some((log, digest)) = input {
            log.tool(fh, &backend.observed_key(&tool.name), digest, &output);
        }
        Ok(output)
    }
}

#[cfg(test)]
mod tests {
    use std::time::{Instant, UNIX_EPOCH};

    use super::*;

    #[test]
    fn attribute_pressure_is_atomic_and_the_budget_can_be_reclaimed() {
        let mut handles = Handles::default();
        let make = || ObservedResource {
            bio: BioAttrs::from([("user.bio.release", vec![42; 1024])]),
            size: 1 << 22,
            mime: Some("application/json".into()),
            digest: [1; 32],
            fetched: FetchTime::now(),
            modified: UNIX_EPOCH,
        };
        let budget = make().attr_bytes() * 2048;
        for ino in 1..=2048 {
            handles.observe(ino, make(), budget).unwrap();
        }
        assert_eq!(handles.observed[&2048].bio["user.bio.release"].len(), 1024);
        assert_eq!(
            handles.observe(2049, make(), budget),
            Err(FsError::SnapshotBudget)
        );
        assert!(!handles.observed.contains_key(&2049));
        let mut next = make();
        next.digest[0] = 2;
        next.bio.insert("user.bio.assembly", b"GRCh38".to_vec());
        assert_eq!(
            handles.observe(1, next, budget),
            Err(FsError::SnapshotBudget)
        );
        assert_eq!(handles.observed[&1].digest, [1; 32]);
        handles.discard(vec![1]);
        handles.observe(2049, make(), budget).unwrap();
    }

    #[test]
    fn older_fetch_cannot_rollback_resource_attributes() {
        let started = Instant::now();
        let resource = |ordinal: u8| {
            let age = Duration::from_secs(u64::from(ordinal));
            ObservedResource {
                bio: Default::default(),
                size: u64::from(ordinal),
                mime: None,
                digest: [ordinal; 32],
                fetched: FetchTime {
                    started: started + age,
                    timestamp: UNIX_EPOCH + age,
                },
                modified: UNIX_EPOCH,
            }
        };
        let mut handles = Handles::default();
        let ino = ROOT + 1;
        handles.observe(ino, resource(0), 64).unwrap();
        let latest = handles.observe(ino, resource(2), 64).unwrap();
        let detached = handles.observe(ino, resource(1), 64).unwrap();
        assert!(detached < latest);
        assert_eq!(handles.observed[&ino].modified, latest);
        assert_eq!(handles.observed[&ino].size, 2);
    }
}

/// Capability negotiation does no I/O with a server and needs no credentials.
pub fn capabilities(binary: &str) {
    println!(
        "{}",
        serde_json::json!({
            "binary": binary, "protocol": 1,
            "upstream": "48b359f59fb58b7d679594d42dadaa205fd2e62c",
            "features": ["catalog_limits", "deadlines", "initialize_first", "read_only_cache",
                         "observation", "dynamic", "verified_backing", "control", "verified_lru", "fs_verity_cache", "typed_templates", "audit_stream", "control_bearer", "control_backpressure", "named_core", "multi_backing"]
        })
    );
}
