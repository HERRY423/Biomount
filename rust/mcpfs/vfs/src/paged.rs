//! Host-local files, each authorized by an independent operator-supplied digest.
//! No path, descriptor or Merkle metadata comes from the MCP server or guest.

use std::collections::{HashSet, VecDeque};
use std::fs::File;
use std::os::unix::fs::FileExt;
use std::os::unix::fs::MetadataExt;
use std::sync::{Arc, Mutex, OnceLock};

use anyhow::{Context, Result, ensure};
use serde_json::Value;
use sha2::{Digest, Sha256};

use crate::FsError;

const BLOCK: u64 = 64 * 1024;
const PAGE: u64 = 4096;
const HASH: u64 = 32;
const FANOUT: u64 = PAGE / HASH;
const MAX_READ: u32 = 1024 * 1024;

// At most 4 MiB of retained verified payload per mount. Separate slots
// coalesce readers of the same block without serializing unrelated preads.
const CACHE_BLOCKS: usize = 64;
const MAX_PROJECTIONS: usize = 8;
type Block = Arc<OnceLock<Result<Box<[u8]>, FsError>>>;
type Stamp = (u64, i64, i64, i64, i64);

fn stamp(file: &File) -> Result<Stamp, FsError> {
    let m = file.metadata().map_err(|_| FsError::Io)?;
    Ok((
        m.len(),
        m.mtime(),
        m.mtime_nsec(),
        m.ctime(),
        m.ctime_nsec(),
    ))
}

#[derive(Default)]
struct Blocks {
    stamp: Option<[Stamp; 2]>,
    recent: VecDeque<(u64, Block)>,
}

impl Blocks {
    fn slot(&mut self, stamp: [Stamp; 2], number: u64, limit: usize) -> Block {
        if self.stamp != Some(stamp) {
            self.recent.clear();
            self.stamp = Some(stamp);
        }
        let block = self
            .recent
            .iter()
            .position(|(n, _)| *n == number)
            .and_then(|i| self.recent.remove(i))
            .map(|(_, block)| block)
            .filter(|block| !matches!(block.get(), Some(Err(_))))
            .unwrap_or_default();
        if self.recent.len() >= limit {
            self.recent.pop_back();
        }
        self.recent.push_front((number, block.clone()));
        block
    }
}

pub(crate) struct Paged {
    extension: String,
    blocks: Mutex<Blocks>,
    cache_limit: usize,
    pub(crate) immutable: bool,
    #[cfg(test)]
    verifications: std::sync::atomic::AtomicUsize,
    data: File,
    proof: File,
    size: u64,
    levels: Vec<(u64, u64)>,
    root: [u8; 32],
    pub(crate) projection_id: String,
    pub(crate) merkle_root: String,
    pub(crate) sha256: String,
    pub(crate) assembly: String,
    pub(crate) release: String,
}

// FS_IOC_MEASURE_VERITY succeeds only for an immutable fs-verity file.
// This authorizes page caching, never the content. Every cache fill still
// authenticates to the projection root supplied independently by the caller.
#[cfg(target_os = "linux")]
fn sealed(file: &File) -> bool {
    use std::os::fd::AsRawFd;
    #[repr(C)]
    struct Measure {
        algorithm: u16,
        size: u16,
        digest: [u8; 64],
    }
    // The ioctl encodes only the fixed 4-byte header of fsverity_digest.
    let request: libc::Ioctl = libc::_IOWR::<[u16; 2]>(b'f' as u32, 134);
    let mut out = Measure {
        algorithm: 0,
        size: 64,
        digest: [0; 64],
    };
    // SAFETY: out lives through this call and reserves the advertised bytes.
    let status = unsafe { libc::ioctl(file.as_raw_fd(), request, &mut out) };
    status == 0 && matches!((out.algorithm, out.size), (1, 32) | (2, 64))
}

#[cfg(not(target_os = "linux"))]
fn sealed(_: &File) -> bool {
    false
}

fn is_hash(text: &str) -> bool {
    text.len() == 64
        && text
            .bytes()
            .all(|b| b.is_ascii_hexdigit() && !b.is_ascii_uppercase())
}

type Spec = (String, std::path::PathBuf, String);

fn extension(meta: &Value, assembly: &str) -> Result<String> {
    match meta.get("profile") {
        None => {
            ensure!(
                matches!(assembly, "GRCh37" | "GRCh38")
                    && meta["dataset"] != "opaque"
                    && meta.get("extension").is_none(),
                "invalid Parquet projection metadata"
            );
            Ok("parquet".to_owned())
        }
        Some(profile) if profile == "opaque" => {
            ensure!(
                meta["dataset"] == "opaque"
                    && !meta["source"]["release"]
                        .as_str()
                        .unwrap_or_default()
                        .trim()
                        .is_empty()
                    && meta.as_object().is_some_and(|o| o.len() == 7)
                    && meta["source"].as_object().is_some_and(|o| o.len() == 1)
                    && meta["table"].as_object().is_some_and(|o| o.len() == 3)
                    && (1..=64).contains(&assembly.len())
                    && assembly.as_bytes()[0].is_ascii_alphanumeric()
                    && assembly
                        .bytes()
                        .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'_' | b'-' | b'.')),
                "invalid opaque backing metadata"
            );
            let suffix = meta["extension"].as_str().context("missing extension")?;
            ensure!(
                matches!(suffix, "vcf.gz" | "vcf" | "bam" | "cram" | "h5ad" | "bin"),
                "invalid opaque extension"
            );
            Ok(suffix.to_owned())
        }
        _ => anyhow::bail!("unknown backing profile"),
    }
}

fn validate_specs(specs: &[Spec]) -> Result<()> {
    ensure!(specs.len() <= MAX_PROJECTIONS, "too many projections");
    let mut labels = HashSet::new();
    let mut sockets = HashSet::new();
    for (label, path, pin) in specs {
        ensure!(
            (1..=64).contains(&label.len())
                && label.as_bytes()[0].is_ascii_alphanumeric()
                && label
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'_' | b'-'))
                && labels.insert(label),
            "invalid or duplicate projection label"
        );
        ensure!(
            path.is_absolute() && sockets.insert(path),
            "invalid or duplicate backing socket"
        );
        ensure!(is_hash(pin), "invalid backing digest");
    }
    Ok(())
}

impl Paged {
    pub(crate) fn mime(&self) -> &'static str {
        if self.extension == "parquet" {
            "application/vnd.apache.parquet"
        } else {
            "application/octet-stream"
        }
    }

    pub(crate) fn connect() -> Result<Vec<(String, Self)>> {
        let mut specs = Vec::new();
        if let Some(path) = std::env::var_os("MCPFS_BACKING_SOCKET") {
            let pin =
                std::env::var("MCPFS_BACKING_EXPECT").context("missing MCPFS_BACKING_EXPECT")?;
            specs.push(("records".into(), path.into(), pin));
        } else if std::env::var_os("MCPFS_BACKING_EXPECT").is_some() {
            anyhow::bail!("missing MCPFS_BACKING_SOCKET");
        }
        if let Some(raw) = std::env::var_os("MCPFS_BACKING_FILES") {
            ensure!(raw.len() <= 16384, "oversized backing file list");
            let extra: Vec<Spec> = serde_json::from_slice(raw.as_encoded_bytes())
                .context("invalid backing file list")?;
            ensure!(!extra.is_empty(), "empty backing file list");
            specs.extend(extra);
        }
        if specs.is_empty() {
            return Ok(Vec::new());
        }
        // Refuse ambiguous identities and invalid pins before consuming any broker.
        validate_specs(&specs)?;
        #[cfg(not(target_os = "linux"))]
        anyhow::bail!("local fd backing requires Linux");
        #[cfg(target_os = "linux")]
        {
            let limit = CACHE_BLOCKS / specs.len();
            specs
                .into_iter()
                .map(|(label, path, pin)| {
                    let (bytes, [data, proof]) = receive(&path, &pin)?;
                    let mut file = Self::from_files(&bytes, &pin, data, proof)?;
                    file.cache_limit = limit;
                    Ok((format!("{label}.{}", file.extension), file))
                })
                .collect()
        }
    }

    fn from_files(bytes: &[u8], pin: &str, data: File, proof: File) -> Result<Self> {
        // The packet contains the exact canonical preimage of the projection ID.
        ensure!(
            format!("{:x}", Sha256::digest(bytes)) == pin,
            "projection ID mismatch"
        );
        let meta: Value = serde_json::from_slice(bytes)?;
        ensure!(
            meta["format"] == "biomount.columnar.v2",
            "expected v2 projection"
        );
        let table = &meta["table"];
        let size = table["bytes"].as_u64().context("missing byte count")?;
        ensure!(size > 0 && size <= i64::MAX as u64, "invalid table size");
        let merkle_root = table["merkle_root"]
            .as_str()
            .context("missing Merkle root")?;
        let sha256 = table["sha256"].as_str().context("missing file digest")?;
        ensure!(
            is_hash(merkle_root) && is_hash(sha256),
            "invalid projection hashes"
        );
        let release = meta["source"]["release"]
            .as_str()
            .context("missing release")?;
        let assembly = meta["assembly"].as_str().context("missing assembly")?;
        ensure!(
            !release.is_empty() && release.len() <= 1024 && !release.chars().any(char::is_control),
            "invalid release metadata"
        );
        let mut root = [0; 32];
        for (i, byte) in root.iter_mut().enumerate() {
            *byte = u8::from_str_radix(&merkle_root[2 * i..2 * i + 2], 16)?;
        }
        let mut levels = Vec::new();
        let mut count = size.div_ceil(BLOCK);
        let mut offset = 0;
        loop {
            levels.push((offset, count * HASH));
            offset += count * HASH;
            if count <= FANOUT {
                break;
            }
            count = count.div_ceil(FANOUT);
        }
        for (file, len) in [(&data, size), (&proof, offset)] {
            let info = file.metadata()?;
            ensure!(
                info.is_file() && info.len() == len,
                "invalid backing file type or size"
            );
        }
        Ok(Self {
            extension: extension(&meta, assembly)?,
            blocks: Mutex::default(),
            cache_limit: CACHE_BLOCKS,
            immutable: sealed(&data) && sealed(&proof),
            #[cfg(test)]
            verifications: Default::default(),
            data,
            proof,
            size,
            levels,
            root,
            projection_id: pin.to_owned(),
            merkle_root: merkle_root.to_owned(),
            sha256: sha256.to_owned(),
            assembly: assembly.to_owned(),
            release: release.to_owned(),
        })
    }

    pub(crate) fn len(&self) -> u64 {
        self.size
    }

    // v2: packed leaf hashes first, then hashes of each 4 KiB proof page.
    // Check the exact bytes in our buffer before copying any slice to the reply.
    fn checked_block(&self, mut number: u64, buf: &mut [u8]) -> Result<(), FsError> {
        self.data
            .read_exact_at(buf, number * BLOCK)
            .map_err(|_| FsError::Io)?;
        let mut expected = Sha256::new().chain_update([0]).chain_update(buf).finalize();
        let mut page = [0u8; PAGE as usize];
        for &(offset, length) in &self.levels {
            let slot = ((number % FANOUT) * HASH) as usize;
            number /= FANOUT;
            let start = number * PAGE;
            let content = &mut page[..(length - start).min(PAGE) as usize];
            self.proof
                .read_exact_at(content, offset + start)
                .map_err(|_| FsError::Io)?;
            if content[slot..slot + 32] != expected[..] {
                return Err(FsError::Io);
            }
            expected = Sha256::new()
                .chain_update([1])
                .chain_update(content)
                .finalize();
        }
        if expected[..] != self.root {
            return Err(FsError::Io);
        }
        Ok(())
    }

    pub(crate) fn read(&self, offset: u64, size: u32) -> Result<Vec<u8>, FsError> {
        if offset >= self.size || size == 0 {
            return Ok(Vec::new());
        }
        let end = (offset + u64::from(size.min(MAX_READ))).min(self.size);
        let stamp = if self.immutable {
            [(0, 0, 0, 0, 0); 2]
        } else {
            [stamp(&self.data)?, stamp(&self.proof)?]
        };
        let mut output = Vec::with_capacity((end - offset) as usize);
        for n in offset / BLOCK..end.div_ceil(BLOCK) {
            let start = n * BLOCK;
            let slot = self.blocks.lock().unwrap().slot(stamp, n, self.cache_limit);
            let buf = slot
                .get_or_init(|| {
                    #[cfg(test)]
                    self.verifications
                        .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    let mut bytes =
                        vec![0; (self.size - start).min(BLOCK) as usize].into_boxed_slice();
                    self.checked_block(n, &mut bytes)?;
                    Ok(bytes)
                })
                .as_ref()
                .map_err(|err| *err)?;
            output.extend_from_slice(
                &buf[offset.saturating_sub(start) as usize..(end - start).min(BLOCK) as usize],
            );
        }
        Ok(output)
    }
}

#[cfg(target_os = "linux")]
fn receive(path: &std::path::Path, pin: &str) -> Result<(Vec<u8>, [File; 2])> {
    use std::io;
    use std::mem::{size_of, zeroed};
    use std::os::fd::{AsRawFd, FromRawFd};
    use std::os::unix::ffi::OsStrExt;
    use std::os::unix::fs::{FileTypeExt, MetadataExt};

    fn checked(n: i32) -> io::Result<i32> {
        if n < 0 {
            Err(io::Error::last_os_error())
        } else {
            Ok(n)
        }
    }

    ensure!(
        path.is_absolute() && path.canonicalize()? == path,
        "invalid backing socket path"
    );
    let directory = path
        .parent()
        .context("missing backing directory")?
        .symlink_metadata()?;
    let node = path.symlink_metadata()?;
    // SAFETY: geteuid has no arguments, no pointers and no preconditions.
    let uid = unsafe { libc::geteuid() };
    ensure!(
        directory.is_dir()
            && directory.uid() == uid
            && directory.mode() & 0o7777 == 0o700
            && node.file_type().is_socket()
            && node.uid() == uid
            && node.mode() & 0o777 == 0o600,
        "expected an owned 0600 backing socket in an owned 0700 directory"
    );

    // SAFETY: zero is a valid initialization for all C structures here. All
    // pointers address live typed values or bounded buffers of the supplied size.
    // Linux SOCK_SEQPACKET is message-oriented; never reassemble ancillary data.
    unsafe {
        let mut addr: libc::sockaddr_un = zeroed();
        addr.sun_family = libc::AF_UNIX as _;
        let name = path.as_os_str().as_bytes();
        ensure!(name.len() < addr.sun_path.len(), "backing path too long");
        for (dest, &src) in addr.sun_path.iter_mut().zip(name) {
            *dest = src as _;
        }
        let fd = checked(libc::socket(
            libc::AF_UNIX,
            libc::SOCK_SEQPACKET | libc::SOCK_CLOEXEC | libc::SOCK_NONBLOCK,
            0,
        ))?;
        let _socket = File::from_raw_fd(fd);
        checked(libc::connect(
            fd,
            (&addr as *const libc::sockaddr_un).cast(),
            size_of::<libc::sockaddr_un>() as _,
        ))?;
        let mut creds: libc::ucred = zeroed();
        let mut len = size_of::<libc::ucred>() as libc::socklen_t;
        checked(libc::getsockopt(
            fd,
            libc::SOL_SOCKET,
            libc::SO_PEERCRED,
            (&mut creds as *mut libc::ucred).cast(),
            &mut len,
        ))?;
        ensure!(
            len as usize == size_of::<libc::ucred>() && creds.uid == uid,
            "backing peer UID mismatch"
        );
        ensure!(
            libc::send(fd, pin.as_ptr().cast(), pin.len(), libc::MSG_NOSIGNAL) == 64,
            "backing request failed"
        );
        let mut pfd = libc::pollfd {
            fd,
            events: libc::POLLIN,
            revents: 0,
        };
        ensure!(
            checked(libc::poll(&mut pfd, 1, 3000))? > 0,
            "backing response timed out"
        );

        let mut bytes = vec![0u8; 65536];
        let mut iov = libc::iovec {
            iov_base: bytes.as_mut_ptr().cast(),
            iov_len: bytes.len(),
        };
        let mut control = [0usize; 8];
        let mut msg: libc::msghdr = zeroed();
        msg.msg_iov = &mut iov;
        msg.msg_iovlen = 1;
        msg.msg_control = control.as_mut_ptr().cast();
        msg.msg_controllen = size_of_val(&control);
        let n = libc::recvmsg(fd, &mut msg, libc::MSG_CMSG_CLOEXEC);
        ensure!(n >= 0, "backing response failed");
        // Take ownership of *all* received descriptors before validating the
        // packet. Rejected packets, including truncated ones, must not leak fds.
        let mut files = Vec::new();
        let mut unexpected = false;
        let mut header = libc::CMSG_FIRSTHDR(&msg);
        while !header.is_null() {
            if (*header).cmsg_level == libc::SOL_SOCKET && (*header).cmsg_type == libc::SCM_RIGHTS {
                let count = ((*header).cmsg_len - libc::CMSG_LEN(0) as usize) / size_of::<i32>();
                let fds = libc::CMSG_DATA(header).cast::<i32>();
                for i in 0..count {
                    files.push(File::from_raw_fd(*fds.add(i)));
                }
            } else {
                unexpected = true;
            }
            header = libc::CMSG_NXTHDR(&msg, header);
        }
        ensure!(
            !unexpected && n > 0 && msg.msg_flags & (libc::MSG_TRUNC | libc::MSG_CTRUNC) == 0,
            "invalid or incomplete backing response"
        );
        let files: [File; 2] = files
            .try_into()
            .map_err(|_| anyhow::anyhow!("expected two backing fds"))?;
        for file in &files {
            let flags = checked(libc::fcntl(file.as_raw_fd(), libc::F_GETFL))?;
            ensure!(
                flags & (libc::O_ACCMODE | libc::O_PATH) == libc::O_RDONLY,
                "expected read-only backing fds"
            );
        }
        bytes.truncate(n as usize);
        Ok((bytes, files))
    }
}

#[cfg(all(test, target_os = "linux"))]
mod tests {
    use super::*;
    use std::os::fd::FromRawFd;

    fn file(bytes: &[u8]) -> File {
        // SAFETY: a valid static C string and exclusive ownership of the new descriptor.
        let fd = unsafe { libc::memfd_create(c"paged-test".as_ptr(), libc::MFD_CLOEXEC) };
        assert!(fd >= 0);
        let f = unsafe { File::from_raw_fd(fd) };
        f.write_all_at(bytes, 0).unwrap();
        f
    }

    fn hash(tag: u8, bytes: &[u8]) -> [u8; 32] {
        Sha256::new()
            .chain_update([tag])
            .chain_update(bytes)
            .finalize()
            .into()
    }

    #[test]
    fn specs_are_closed_before_any_fd_is_accepted() {
        let spec = |name: &str, path: &str| (name.to_owned(), path.into(), "a".repeat(64));
        let ok = spec("clinic-a", "/a");
        assert!(validate_specs(&[ok.clone(), spec("second_inputs", "/b")]).is_ok());
        for invalid in [
            spec("../a", "/b"),
            spec("v/evil", "/b"),
            spec("é", "/b"),
            spec("clinic-a", "/b"),
            spec("alias", "/a"),
            spec("alias", "relative"),
            spec("", "/b"),
            ("c".into(), "/c".into(), "A".repeat(64)),
        ] {
            assert!(validate_specs(&[ok.clone(), invalid]).is_err());
        }
        let files: Vec<_> = (1..=9)
            .map(|i| spec(&format!("p{i}"), &format!("/{i}")))
            .collect();
        assert!(validate_specs(&files[..8]).is_ok());
        assert!(validate_specs(&files).is_err());
    }

    #[test]
    fn opaque_profile_is_explicit_and_has_no_semantic_parquet_claim() {
        let mut meta = serde_json::json!({
            "format":"biomount.columnar.v2","dataset":"opaque","profile":"opaque",
            "assembly":"T2T-CHM13","extension":"vcf.gz","source":{"release":"frozen"},
            "table":{"bytes": 5, "sha256":"x","merkle_root":"y"}
        });
        assert_eq!(extension(&meta, "T2T-CHM13").unwrap(), "vcf.gz");
        for bad in ["", "x/y", ".hidden", "_", &"A".repeat(65)] {
            assert!(extension(&meta, bad).is_err());
        }
        for (key, value) in [
            ("extension", "../a"),
            ("extension", "parquet"),
            ("profile", ""),
            ("profile", "opaque2"),
            ("dataset", "other"),
        ] {
            let mut bad = meta.clone();
            bad[key] = value.into();
            assert!(extension(&bad, "GRCh38").is_err());
        }
        meta["table"]["rows"] = 1.into();
        assert!(extension(&meta, "GRCh38").is_err());
        meta.as_object_mut().unwrap().remove("profile");
        assert!(extension(&meta, "GRCh38").is_err());
        assert!(extension(&serde_json::json!({}), "T2T-CHM13").is_err());
    }

    #[test]
    fn authenticated_boundary_reads_and_denials() {
        let split = BLOCK * FANOUT;
        let mut payload = vec![7u8; split as usize];
        payload.extend_from_slice(b"end");
        let mut proof: Vec<_> = payload
            .chunks(BLOCK as usize)
            .flat_map(|part| hash(0, part))
            .collect();
        let parents: Vec<_> = proof
            .chunks(PAGE as usize)
            .flat_map(|page| hash(1, page))
            .collect();
        let root = hash(1, &parents);
        proof.extend(parents);
        let json = serde_json::json!({
            "format":"biomount.columnar.v2", "assembly":"GRCh38", "source":{"release":"synthetic"},
            "table":{"bytes": payload.len(), "sha256": format!("{:x}",Sha256::digest(&payload)),
                     "merkle_root": root.iter().map(|b|format!("{b:02x}")).collect::<String>()}
        })
        .to_string();
        let meta = json.as_bytes();
        let pin = format!("{:x}", Sha256::digest(meta));
        let data = file(&payload);
        let index = file(&proof);
        let open = |id: &str| {
            Paged::from_files(
                meta,
                id,
                data.try_clone().unwrap(),
                index.try_clone().unwrap(),
            )
        };
        assert!(open(&"0".repeat(64)).is_err());
        let p = open(&pin).unwrap();
        assert!(!p.immutable);
        assert_eq!(p.read(split - 1, 16).unwrap(), b"\x07end");
        assert!(p.read(u64::MAX, 1).unwrap().is_empty());
        let checks = || p.verifications.load(std::sync::atomic::Ordering::Relaxed);
        let initial = checks();
        for i in 0..16 {
            assert_eq!(p.read(i * 4096, 4096).unwrap().len(), 4096);
        }
        assert_eq!(checks() - initial, 1);
        let before = checks();
        std::thread::scope(|scope| {
            for _ in 0..16 {
                scope.spawn(|| assert_eq!(p.read(BLOCK, 16).unwrap(), [7; 16]));
            }
        });
        assert_eq!(checks() - before, 1);
        assert_eq!(p.read(0, u32::MAX).unwrap().len(), MAX_READ as usize);
        for i in 0..=CACHE_BLOCKS {
            assert_eq!(p.read(i as u64 * BLOCK, 1).unwrap(), [7]);
        }
        assert_eq!(p.blocks.lock().unwrap().recent.len(), CACHE_BLOCKS);
        let before = checks();
        assert_eq!(p.read(0, 1).unwrap(), [7]);
        assert_eq!(checks() - before, 1);
        data.write_all_at(b"x", split + 2).unwrap();
        assert!(p.read(split, 1).is_err());
        assert!(p.read(split - 1, 2).is_err());
        assert_eq!(p.read(0, 2).unwrap(), [7, 7]);
        data.write_all_at(b"d", split + 2).unwrap();
        let last = proof.len() - 1;
        index.write_all_at(&[proof[last] ^ 1], last as u64).unwrap();
        assert!(p.read(0, 2).is_err());
        index.write_all_at(&[proof[last]], last as u64).unwrap();
        assert_eq!(p.read(split, 1).unwrap(), b"e");
        data.set_len(split).unwrap();
        assert!(p.read(split, 1).is_err());
        assert!(open(&pin).is_err());
    }
}
