//! Paired startup benchmark. See benchmarks/mcpfs_lookup.py.
use anyhow::{Result, anyhow, ensure};
use mcpfs_vfs::{CatalogLimits, ROOT, Vfs, parse_mount};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::ffi::{OsStr, OsString};
use std::time::Instant;

#[tokio::main]
async fn main() -> Result<()> {
    let lazy = std::env::var_os("MCPFS_DYNAMIC").is_some();
    let mut args: Vec<OsString> = vec!["stdio://".into(), "/unused".into(), "--".into()];
    args.extend(std::env::args_os().skip(1));
    let (_, servers) = parse_mount(&args)?;
    let helper = std::env::current_exe()?;
    let mut limits = CatalogLimits::default();
    if !lazy {
        limits.bytes = 256 << 20;
    }
    let start = Instant::now();
    let (vfs, sessions) = Vfs::connect_with_catalog_limits(servers, &helper, None, limits).await?;
    let connect_ms = start.elapsed().as_secs_f64() * 1000.;
    let start = Instant::now();
    let lookup = |ino, part: &str| {
        vfs.lookup(ino, OsStr::new(part))
            .map(|attr| attr.ino)
            .map_err(|e| anyhow!("{part}: {e:?}"))
    };
    let base = if lazy {
        ROOT
    } else {
        lookup(ROOT, "resources")?
    };
    let dir = lookup(lookup(base, "bio")?, "gene")?;
    let file = lookup(lookup(dir, "SYN000001")?, "record.json")?;
    let handle = vfs.open(file).await.unwrap();
    let record = vfs.read(file, handle.fh, 0, 1 << 20).unwrap();
    let first_ms = start.elapsed().as_secs_f64() * 1000.;
    ensure!(vfs.release(file, handle.fh));
    ensure!(serde_json::from_slice::<Value>(record.as_ref())?["gene"]["symbol"] == "SYN000001");
    let visible = vfs.readdir(dir, 0).unwrap().skip(2).count();
    let digest = format!("{:x}", Sha256::digest(record.as_ref()));
    sessions.shutdown().await?;
    println!(
        "{}",
        json!({"connect_ms":connect_ms,"first_read_ms":first_ms,"listed_symbols":visible,
        "sha256":digest,"debug_assertions":cfg!(debug_assertions)})
    );
    Ok(())
}
