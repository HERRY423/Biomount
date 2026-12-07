//! Drive biomount through openai/mcpfs's own VFS crate, exactly as a FUSE mount would,
//! but without needing /dev/fuse or fusermount3. Used for CI and for environments
//! (containers, gVisor) where mounting is not permitted.
//!
//!   vfs_probe HELPER [--resource URI]... -- python3 -m biomount
//!
//! HELPER is the path of the `mcpfs` helper binary embedded in generated tool scripts.

use std::ffi::{OsStr, OsString};
use std::path::Path;
use std::time::{Duration, Instant};

use anyhow::{Context, Result, anyhow, bail};
use mcpfs_vfs::{FileKind, ROOT, ToolStatus, Vfs, parse_mount};
use serde_json::{Map, Value, json};

fn lookup(vfs: &Vfs, path: &str) -> Result<u64> {
    let mut ino = ROOT;
    for part in path.split('/').filter(|p| !p.is_empty()) {
        ino = vfs
            .lookup(ino, OsStr::new(part))
            .map_err(|_| anyhow!("path not found: {path}"))?
            .ino;
    }
    Ok(ino)
}

fn walk(vfs: &Vfs, ino: u64, prefix: &str, out: &mut Vec<(String, bool)>) {
    let entries: Vec<(String, u64, bool)> = match vfs.readdir(ino, 0) {
        Ok(it) => it
            .filter(|e| e.name != "." && e.name != "..")
            .map(|e| (e.name.to_owned(), e.ino, matches!(e.kind, FileKind::Directory)))
            .collect(),
        Err(_) => return,
    };
    for (name, child, is_dir) in entries {
        let path = if prefix.is_empty() { name } else { format!("{prefix}/{name}") };
        out.push((path.clone(), is_dir));
        if is_dir {
            walk(vfs, child, &path, out);
        }
    }
}

async fn read(vfs: &Vfs, path: &str) -> Result<Vec<u8>> {
    let ino = lookup(vfs, path)?;
    let opened = vfs.open(ino).await.map_err(|_| anyhow!("open failed (EIO): {path}"))?;
    let bytes = vfs
        .read(ino, opened.fh, 0, 16 * 1024 * 1024)
        .map_err(|_| anyhow!("read failed: {path}"))?
        .as_ref()
        .to_vec();
    vfs.release(ino, opened.fh);
    Ok(bytes)
}

async fn invoke(vfs: &Vfs, tool: &str, args: Value) -> Result<(ToolStatus, String, Duration)> {
    let path = format!("tools/{tool}");
    let ino = lookup(vfs, &path)?;
    let opened = vfs.open(ino).await.map_err(|_| anyhow!("open failed: {path}"))?;
    let Value::Object(map) = args else { bail!("args must be an object") };
    let t = Instant::now();
    let out = vfs
        .invoke(ino, opened.fh, map as Map<String, Value>)
        .await
        .map_err(|_| anyhow!("invoke failed: {path}"))?;
    let dt = t.elapsed();
    vfs.release(ino, opened.fh);
    // Text results are JSON-encoded strings; decode them like the shell helper does.
    let text = match out.status {
        ToolStatus::Text => serde_json::from_slice::<String>(&out.bytes)?,
        _ => String::from_utf8_lossy(&out.bytes).into_owned(),
    };
    Ok((out.status, text, dt))
}

fn clip(s: &str, n: usize) -> String {
    if s.len() <= n { s.to_owned() } else { format!("{}…[{} bytes]", &s[..s.floor_char_boundary(n)], s.len()) }
}

/// Re-invoke while the server answers BIOMOUNT_PENDING, like scripts/bioretry.
async fn invoke_retry(vfs: &Vfs, tool: &str, args: Value) -> Result<()> {
    for attempt in 1..=10 {
        let (status, text, dt) = invoke(vfs, tool, args.clone()).await?;
        println!("  attempt {attempt}: status={status:?} in {:.2}s", dt.as_secs_f64());
        if status == ToolStatus::Error && text.contains("BIOMOUNT_PENDING") {
            tokio::time::sleep(Duration::from_secs(3)).await;
            continue;
        }
        println!("  {}", clip(&text, 700).replace('\n', "\n  "));
        return Ok(());
    }
    bail!("{tool} still pending after 10 attempts")
}

#[tokio::main]
async fn main() -> Result<()> {
    let mut args: Vec<OsString> = std::env::args_os().skip(1).collect();
    if args.is_empty() {
        bail!("usage: vfs_probe HELPER [--resource URI]... -- PROGRAM ARGS...");
    }
    let helper = args.remove(0);
    // Re-use mcpfs's own CLI parser: stdio:// MOUNTPOINT [--resource URI]... -- argv
    let mut mount_args: Vec<OsString> = vec!["stdio://".into(), "/nonexistent-mountpoint".into()];
    mount_args.extend(args);
    let (_, servers) = parse_mount(&mount_args).context("parsing server arguments")?;

    let t = Instant::now();
    let (vfs, sessions) = Vfs::connect(servers, Path::new(&helper), None).await?;
    println!("# discovery finished in {:.2}s", t.elapsed().as_secs_f64());

    let mut tree = Vec::new();
    walk(&vfs, ROOT, "", &mut tree);
    let files = tree.iter().filter(|(_, d)| !d).count();
    println!("# {} nodes ({} files)", tree.len(), files);
    for (p, is_dir) in &tree {
        let gene = p.starts_with("resources/bio/gene/") && !p.ends_with("/TP53") && !p.contains("/TP53/")
            && !p.contains("GATA1");
        if !gene {
            println!("  {}{}", p, if *is_dir { "/" } else { "" });
        }
    }
    let genes = tree.iter().filter(|(p, _)| p.starts_with("resources/bio/gene/") && p.ends_with("summary.md")).count();
    println!("  … resources/bio/gene/<SYMBOL>/{{summary.md,record.json}} for {genes} genes");

    println!("\n# tool script header (tools/variant_annotate)");
    let script = String::from_utf8(read(&vfs, "tools/variant_annotate").await?)?;
    for line in script.lines().take(24) {
        println!("  {line}");
    }

    for p in [
        "resources/bio/about/README.md",
        "skills/variant-annotation/SKILL.md",
        "resources/bio/panel/genes.tsv",
        "resources/bio/about/status.json",
    ] {
        let b = read(&vfs, p).await?;
        println!("\n# cat {p}  ({} bytes)\n  {}", b.len(), clip(&String::from_utf8_lossy(&b), 300).replace('\n', "\n  "));
    }

    for p in ["resources/bio/gene/TP53/summary.md", "resources/bio/gene/GATA1/summary.md"] {
        println!("\n# cat {p}");
        for attempt in 1..=10 {
            let t = Instant::now();
            match read(&vfs, p).await {
                Ok(b) => {
                    println!("  attempt {attempt}: ok in {:.2}s, {} bytes", t.elapsed().as_secs_f64(), b.len());
                    println!("  {}", clip(&String::from_utf8_lossy(&b), 600).replace('\n', "\n  "));
                    break;
                }
                Err(e) => {
                    println!("  attempt {attempt}: {e} after {:.2}s (expected while PENDING)", t.elapsed().as_secs_f64());
                    tokio::time::sleep(Duration::from_secs(3)).await;
                }
            }
        }
    }

    let calls = [
        ("gene_lookup", json!({"gene": "BRCA1"})),
        ("variant_annotate", json!({"variant": "7-140753336-A-T,12-25245350-C-A", "format": "tsv"})),
        ("gnomad_variant", json!({"variant": "13-32338131-GT-G"})),
        ("clinvar_search", json!({"query": "BRAF[gene] AND V600E", "max": 2, "format": "tsv"})),
        ("structure_search", json!({"protein": "BRAF", "max": 2})),
        ("protein_sequence", json!({"protein": "P69905"})),
        ("region_sequence", json!({"region": "chr7:140753326-140753346"})),
        ("compound_lookup", json!({"name": "vemurafenib"})),
        ("pathways", json!({"protein": "BRAF", "format": "tsv"})),
        ("pubmed_search", json!({"query": "BRAF V600E[tiab] AND review[pt]", "max": 2, "format": "tsv"})),
        ("gnomad_constraint", json!({"gene": "BRAF"})),
        ("protein_lookup", json!({"protein": "BRAF"})),
        ("gene_search", json!({"query": "dystrophin", "size": 2, "format": "tsv"})),
    ];
    for (tool, a) in calls {
        println!("\n# tools/{tool} {a}");
        invoke_retry(&vfs, tool, a).await?;
    }

    println!("\n# invalid input is a tool error (non-zero exit in the shell)");
    let (status, text, _) = invoke(&vfs, "variant_annotate", json!({"variant": "not-a-variant"})).await?;
    println!("  status={status:?} {}", clip(&text, 300));

    sessions.shutdown().await?;
    println!("\nOK");
    Ok(())
}
