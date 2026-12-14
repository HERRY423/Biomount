//! Run from tests/mcpfs_deadlines.py against the real userspace VFS. No /dev/fuse required.

use std::ffi::{OsStr, OsString};
use std::time::Instant;

use anyhow::{Result, anyhow, ensure};
use mcpfs_vfs::{ROOT, ToolStatus, Vfs, parse_mount};
use serde_json::json;

fn lookup(vfs: &Vfs, path: &str) -> Result<u64> {
    let mut ino = ROOT;
    for part in path.split('/') {
        ino = vfs
            .lookup(ino, OsStr::new(part))
            .map_err(|_| anyhow!("missing fixture path {path}"))?
            .ino;
    }
    Ok(ino)
}

#[tokio::main]
async fn main() -> Result<()> {
    let mut args: Vec<OsString> = vec!["stdio://".into(), "/unused".into(), "--".into()];
    args.extend(std::env::args_os().skip(1));
    let (_, servers) = parse_mount(&args)?;
    let (vfs, sessions) = Vfs::connect(servers, &std::env::current_exe()?, None).await?;
    let resource = lookup(&vfs, "resources/bio/about/README.md")?;
    let tool = lookup(&vfs, "tools/gene_lookup")?;
    let start = Instant::now();
    let opened = vfs
        .open(resource)
        .await
        .map_err(|_| anyhow!("slow resource failed to open"))?;
    let data = vfs
        .read(resource, opened.fh, 0, 100)
        .map_err(|_| anyhow!("slow resource failed to read"))?;
    vfs.release(resource, opened.fh);
    let read = start.elapsed().as_secs_f64();
    ensure!(data.as_ref() == b"slow resource" && read > 5.0);

    let mut elapsed = json!({"read": read});
    for (label, gene) in [("tool", "HBB"), ("total", "TP53")] {
        let opened = vfs.open(tool).await.map_err(|_| anyhow!("open tool"))?;
        let args = serde_json::from_value(json!({"gene": gene}))?;
        let start = Instant::now();
        let result = vfs
            .invoke(tool, opened.fh, args)
            .await
            .map_err(|_| anyhow!("invoke tool"))?;
        vfs.release(tool, opened.fh);
        let time = start.elapsed().as_secs_f64();
        elapsed[label] = json!(time);
        match label {
            "tool" => {
                ensure!(result.status == ToolStatus::Text && time > 1.8);
                ensure!(serde_json::from_slice::<String>(&result.bytes)? == "slow tool");
            }
            _ => {
                ensure!(result.status == ToolStatus::Error && (6.3..7.9).contains(&time));
                ensure!(String::from_utf8(result.bytes)?.contains("request timeout"));
            }
        }
    }
    sessions.shutdown().await?;
    println!("{elapsed}");
    Ok(())
}
