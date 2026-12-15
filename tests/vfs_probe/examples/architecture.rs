//! Exercise the same Vfs used by the kernel adapters. Only run via mcpfs_architecture.py.
//! The launcher creates a disposable projection and enables a controlled mutation test.
use std::ffi::{OsStr, OsString};
use std::fs::OpenOptions;
use std::os::unix::fs::FileExt;
use std::time::Instant;

use anyhow::{Result, anyhow, ensure};
use mcpfs_vfs::{FsError, OpenLimits, ROOT, ToolStatus, Vfs, parse_mount};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};

fn lookup(vfs: &Vfs, path: &str) -> Result<u64> {
    path.split('/').try_fold(ROOT, |ino, name| {
        Ok(vfs
            .lookup(ino, OsStr::new(name))
            .map_err(|e| anyhow!("{path}: {e:?}"))?
            .ino)
    })
}

fn sha(data: &[u8]) -> String {
    format!("{:x}", Sha256::digest(data))
}

fn attr(vfs: &Vfs, ino: u64, name: &str) -> Result<String> {
    let key = format!("user.bio.{name}");
    ensure!(
        vfs.listxattr(ino).unwrap().contains(&key.as_str()),
        "missing {key}"
    );
    Ok(String::from_utf8(
        vfs.getxattr(ino, OsStr::new(&key)).unwrap().into_owned(),
    )?)
}

async fn contents(vfs: &Vfs, ino: u64) -> Result<Vec<u8>> {
    let handle = vfs
        .open(ino)
        .await
        .map_err(|e| anyhow!("open {ino}: {e:?}"))?;
    ensure!(!handle.immutable);
    let view = vfs.read(ino, handle.fh, 0, 1 << 20).unwrap();
    ensure!(vfs.release(ino, handle.fh));
    Ok(view.as_ref().to_vec())
}

async fn observations(vfs: &Vfs, ino: u64) -> Result<Value> {
    let bytes = contents(vfs, ino).await?;
    let report: Value = serde_json::from_slice(&bytes)?;
    ensure!(report["format"] == "biomount.observed.v1" && report["truncated"] == false);
    ensure!(!String::from_utf8(bytes)?.contains("HBB"));
    Ok(report)
}

#[tokio::main]
async fn main() -> Result<()> {
    let mut cli = std::env::args_os().skip(1);
    let work = std::path::PathBuf::from(cli.next().unwrap());
    let mut args: Vec<OsString> = vec!["stdio://".into(), "/unused".into(), "--".into()];
    args.extend(cli);
    let (_, servers) = parse_mount(&args)?;
    // The Parquet fixture exceeds this budget. Only open byte snapshots are charged.
    let limits = OpenLimits {
        handles: 8,
        snapshot_bytes: 1 << 20,
    };
    let start = Instant::now();
    let (vfs, sessions) = Vfs::connect(servers, &std::env::current_exe()?, Some(limits)).await?;
    let connect_ms = start.elapsed().as_secs_f64() * 1000.;
    let root: Vec<_> = vfs
        .readdir(ROOT, 0)
        .unwrap()
        .map(|entry| entry.name)
        .collect();
    for (i, name) in root.iter().enumerate() {
        ensure!(vfs.readdir(ROOT, i).unwrap().next().unwrap().name == *name);
    }
    ensure!(root.contains(&"bio") && root.contains(&".session") && root.contains(&"local"));
    let report = lookup(&vfs, ".session/readset.json")?;
    ensure!(observations(&vfs, report).await?["resources"] == json!([]));
    let gene = lookup(&vfs, "bio/gene")?;
    ensure!(vfs.readdir(gene, 0).unwrap().count() == 2);
    ensure!(vfs.lookup(gene, OsStr::new("%2F")).is_err());
    ensure!(lookup(&vfs, "resources/bio/gene/HBB/record.json").is_err());
    let dir = vfs.lookup(gene, OsStr::new("HBB")).unwrap().ino;
    let record = vfs.lookup(dir, OsStr::new("record.json")).unwrap().ino;
    ensure!(vfs.getxattr(record, OsStr::new("user.bio.sha256")) == Err(FsError::NoAttribute));
    let opened = vfs.open(record).await.unwrap();
    ensure!(!opened.immutable);
    let fh = opened.fh;
    let n = vfs.attr(record, Some(fh)).unwrap().size;
    ensure!(n > 25);
    let pinned = vfs.open(report).await.unwrap();
    let part = |off, size| vfs.read(record, fh, off, size).unwrap().as_ref().to_vec();
    let mut data = part(0, 10);
    ensure!(part(0, 10) == data && part(u64::MAX, 10).is_empty());
    let tail = part(20, 1 << 20);
    let before: Value =
        serde_json::from_slice(vfs.read(report, pinned.fh, 0, 1 << 20).unwrap().as_ref())?;
    ensure!(before["resources"][0]["state"] == "open");
    ensure!(vfs.release(report, pinned.fh));
    let partial = observations(&vfs, report).await?;
    ensure!(partial["resources"][0]["state"] == "observed_partial");
    ensure!(partial["resources"][0]["ranges"] == json!([[0, 10], [20, n]]));
    data.extend(part(10, 10));
    data.extend(tail);
    ensure!(serde_json::from_slice::<Value>(&data)?["gene"]["symbol"] == "HBB");
    ensure!(attr(&vfs, record, "sha256")? == sha(&data));
    ensure!(attr(&vfs, record, "privacy_class")? == "private");
    ensure!(vfs.readdir(gene, 0).unwrap().count() == 2);
    vfs.forget(record, 1);
    vfs.forget(dir, 1);
    ensure!(vfs.attr(record, None).is_err() && part(0, 10) == data[..10]);
    ensure!(vfs.attr(record, Some(fh)).unwrap().size == n);
    ensure!(vfs.release(record, fh));
    ensure!(vfs.read(record, fh, 0, 10).is_err());
    let done = observations(&vfs, report).await?;
    ensure!(
        done["resources"][0]["state"] == "byte_complete"
            && done["resources"][0]["released"] == true
    );
    ensure!(done["resources"][0]["sha256"] == sha(&data));
    let renewed = lookup(&vfs, "bio/gene/HBB/record.json")?;
    ensure!(renewed != record && contents(&vfs, renewed).await? == data);
    let fasta = lookup(&vfs, "bio/region/GRCh38/chr11:5227001-5227003.fa")?;
    ensure!(
        contents(&vfs, fasta).await?.ends_with(b"\nCTC\n")
            && attr(&vfs, fasta, "assembly")? == "GRCh38"
    );
    let absent = lookup(&vfs, "bio/clinvar/VCV000000009")?;
    ensure!(matches!(vfs.open(absent).await, Err(FsError::NotFound)));
    let vcv = lookup(&vfs, "bio/clinvar/VCV000000001")?;
    ensure!(
        serde_json::from_slice::<Value>(&contents(&vfs, vcv).await?)?["vcv"] == "VCV000000001.3"
    );
    ensure!(
        attr(&vfs, vcv, "release")? == "fixture"
            && attr(&vfs, vcv, "vrs_id")? == format!("ga4gh:VA.{}", "a".repeat(32))
    );
    let tool = lookup(&vfs, "tools/gene_lookup")?;
    let handle = vfs.open(tool).await.unwrap();
    let input = json!({"gene":"HBB"});
    let output = vfs
        .invoke(tool, handle.fh, serde_json::from_value(input.clone())?)
        .await
        .unwrap();
    ensure!(output.status != ToolStatus::Error && vfs.release(tool, handle.fh));
    let file = lookup(&vfs, "local/records.parquet")?;
    let size = vfs.attr(file, None).unwrap().size;
    let pin = std::env::var("MCPFS_BACKING_EXPECT")?;
    ensure!(size > 1 << 20 && attr(&vfs, file, "projection_id")? == pin);
    let h = vfs.open(file).await.unwrap();
    ensure!(!h.immutable);
    let source = OpenOptions::new()
        .read(true)
        .write(true)
        .open(work.join("records.parquet"))?;
    let mut checked = 0usize;
    let offsets = [0, 65530, 8 * 1024 * 1024 - 6, size - 20, size]
        .into_iter()
        .chain((1..size / (1 << 30)).map(|n| (n << 30) - 6));
    for off in offsets {
        let actual = vfs.read(file, h.fh, off, 96).unwrap();
        let mut expected = vec![0; 96.min((size - off) as usize)];
        source.read_exact_at(&mut expected, off)?;
        ensure!(actual.as_ref() == expected);
        checked += expected.len();
    }
    // Corrupt a byte outside the requested slice but inside the same 64 KiB block.
    let mut one = [0u8; 1];
    source.read_exact_at(&mut one, 80000)?;
    source.write_all_at(&[one[0] ^ 1], 80000)?;
    ensure!(matches!(vfs.read(file, h.fh, 65530, 96), Err(FsError::Io)));
    ensure!(vfs.read(file, h.fh, 0, 8).is_ok());
    source.write_all_at(&one, 80000)?;
    ensure!(vfs.release(file, h.fh));
    let final_log = observations(&vfs, report).await?;
    let rows = final_log["resources"].as_array().unwrap();
    ensure!(
        rows.len() == 5
            && rows[4]["scope"] == "paged_bytes"
            && rows[4]["state"] == "observed_partial"
    );
    ensure!(rows[4]["projection_id"] == pin && rows[4]["ranges"][0] == json!([0, 96]));
    ensure!(final_log["tools"][0]["input_sha256"] == sha(&serde_json::to_vec(&input)?));
    ensure!(final_log["tools"][0]["output_sha256"] == sha(&output.bytes));
    sessions.shutdown().await?;
    println!(
        "{}",
        json!({"connect_ms":connect_ms, "projection_bytes":size, "checked_slice_bytes":checked,
        "corruption_rejected":true, "observations":rows.len(), "template_families":3,
        "xattrs":["sha256","privacy_class","assembly","release","vrs_id"], "held_open_after_forget":true})
    );
    Ok(())
}
