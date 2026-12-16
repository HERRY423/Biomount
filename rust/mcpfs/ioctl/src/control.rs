//! One bounded tool invocation per local connection. No paths or server configuration on the wire.
use std::ffi::{OsStr, OsString};
use std::fs::{self, File, Permissions};
use std::io;
use std::os::unix::fs::{FileTypeExt, MetadataExt, OpenOptionsExt, PermissionsExt};
use std::os::unix::process::CommandExt;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::Arc;
use std::time::Duration;

use anyhow::{Context, Result, ensure};
use mcpfs_vfs::{CatalogLimits, ToolStatus, Vfs, parse_mount, tool_input};
use subtle::ConstantTimeEq;
use tokio::io::{AsyncReadExt, AsyncWriteExt};
use tokio::net::{UnixListener, UnixStream};
use tokio::runtime::{Builder, Runtime};
use tokio::signal::unix::{SignalKind, signal};
use tokio::task::JoinSet;
use tokio::time::timeout;

use super::{RUN_FAILED, RUN_SUCCEEDED, RUN_TEXT, write_result};

const IO_LIMIT: Duration = Duration::from_secs(5);
const MAX_REQUEST: usize = 1024 * 1024;
const MAX_REPLY: usize = 16 * 1024 * 1024;
const READY: u8 = 0xa1;
const BUSY: u8 = 0xa2;
const DENIED: u8 = 0xa3;
// A path-based helper discards the server name. Refuse this ambiguous
// shortcut on mixed mounts before transmitting any tool name or arguments.
const NAMED_CORE: u8 = 0xa4;
type Token = [u8; 32];

fn uid() -> u32 {
    // SAFETY: geteuid takes no arguments and cannot fail.
    unsafe { libc::geteuid() }
}

struct Endpoint {
    parent: File,
    path: PathBuf,
    token_path: PathBuf,
}

impl Endpoint {
    fn new(path: &Path) -> Result<Self> {
        ensure!(
            path.is_absolute() && path.file_name().is_some(),
            "control socket path must be absolute"
        );
        let dir = path.parent().unwrap();
        ensure!(
            dir.canonicalize()? == dir,
            "use the canonical private control directory"
        );
        let parent = File::options()
            .read(true)
            .custom_flags(libc::O_DIRECTORY | libc::O_NOFOLLOW)
            .open(dir)?;
        let mut token = path.as_os_str().to_owned();
        token.push(".token");
        let endpoint = Self {
            parent,
            path: path.to_owned(),
            token_path: token.into(),
        };
        endpoint.check()?;
        Ok(endpoint)
    }

    fn check(&self) -> Result<()> {
        let dir = self.parent.metadata()?;
        let link = self.path.parent().unwrap().symlink_metadata()?;
        ensure!(
            dir.uid() == uid()
                && dir.mode() & 0o777 == 0o700
                && (dir.dev(), dir.ino()) == (link.dev(), link.ino()),
            "control directory must belong to the caller and have mode 0700"
        );
        Ok(())
    }

    fn token(&self) -> Result<Token> {
        let mut file = File::options()
            .read(true)
            .custom_flags(libc::O_NOFOLLOW | libc::O_NONBLOCK)
            .open(&self.token_path)?;
        let m = file.metadata()?;
        ensure!(
            m.is_file()
                && m.uid() == uid()
                && m.nlink() == 1
                && m.mode() & 0o777 == 0o600
                && m.len() == 32,
            "invalid private control credential"
        );
        let mut token = [0; 32];
        io::Read::read_exact(&mut file, &mut token)?;
        Ok(token)
    }
}

// Clean up only the exact private objects created by this process. A stale
// endpoint is a startup error. No unlink-before-bind or overwrite.
struct OwnedPath(PathBuf, (u64, u64));
impl Drop for OwnedPath {
    fn drop(&mut self) {
        if let Ok(m) = self.0.symlink_metadata()
            && (m.dev(), m.ino()) == self.1
        {
            let _ = fs::remove_file(&self.0);
        }
    }
}

pub struct Bridge {
    listener: UnixListener,
    _paths: [OwnedPath; 2],
    token: Token,
}

impl Bridge {
    pub fn bind(path: &Path) -> Result<Self> {
        Self::start(Endpoint::new(path)?)
    }

    fn start(endpoint: Endpoint) -> Result<Self> {
        endpoint.check()?;
        let mut token = [0; 32];
        getrandom::fill(&mut token).context("generating the private control credential")?;
        let mut file = File::options()
            .create_new(true)
            .write(true)
            .mode(0o600)
            .custom_flags(libc::O_NOFOLLOW)
            .open(&endpoint.token_path)?;
        let meta = file.metadata()?;
        let credential = OwnedPath(endpoint.token_path.clone(), (meta.dev(), meta.ino()));
        file.set_permissions(Permissions::from_mode(0o600))?;
        io::Write::write_all(&mut file, &token)?;
        endpoint.check()?;
        let listener = UnixListener::bind(&endpoint.path).context("binding new control socket")?;
        let meta = endpoint.path.symlink_metadata()?;
        ensure!(
            meta.file_type().is_socket() && meta.uid() == uid(),
            "unexpected control endpoint"
        );
        let socket = OwnedPath(endpoint.path.clone(), (meta.dev(), meta.ino()));
        endpoint.check()?;
        fs::set_permissions(&endpoint.path, Permissions::from_mode(0o600))?;
        Ok(Self {
            listener,
            _paths: [socket, credential],
            token,
        })
    }

    pub async fn run(self, vfs: Arc<Vfs>) -> Result<()> {
        let mut clients = JoinSet::new();
        loop {
            tokio::select! {
                biased;
                Some(_) = clients.join_next(), if !clients.is_empty() => (),
                accepted = self.listener.accept() => {
                    let (mut stream, _) = accepted?;
                    if !stream.peer_cred().is_ok_and(|cred| cred.uid() == uid()) {
                        continue;
                    }
                    // Send admission before any request data. A rejected client
                    // cannot enqueue work or mistake overload for an executed tool.
                    if clients.len() >= 8 {
                        let _ = timeout(IO_LIMIT, stream.write_u8(BUSY)).await;
                    } else {
                        clients.spawn(dispatch(stream, vfs.clone(), self.token));
                    }
                }
            }
        }
    }
}

fn valid(name: &str) -> bool {
    (1..=255).contains(&name.len()) && !matches!(name, "." | "..") && !name.contains(['/', '\0'])
}

async fn dispatch(mut stream: UnixStream, vfs: Arc<Vfs>, expected: Token) -> Result<()> {
    let (name, arguments) = timeout(IO_LIMIT, async {
        stream.write_u8(READY).await?;
        let mut supplied = [0; 32];
        stream.read_exact(&mut supplied).await?;
        if !bool::from(supplied.ct_eq(&expected)) {
            stream.write_u8(DENIED).await?;
            anyhow::bail!("invalid control credential");
        }
        stream
            .write_u8(if vfs.named_mount() { NAMED_CORE } else { READY })
            .await?;
        let n = stream.read_u16().await? as usize;
        let length = stream.read_u32().await? as usize;
        ensure!(
            (1..=255).contains(&n) && length <= MAX_REQUEST,
            "invalid request"
        );
        let mut name = vec![0; n];
        stream.read_exact(&mut name).await?;
        let name = String::from_utf8(name)?;
        ensure!(valid(&name), "invalid tool name");
        let mut body = vec![0; length];
        stream.read_exact(&mut body).await?;
        ensure!(stream.read(&mut [0]).await? == 0, "trailing request data");
        let serde_json::Value::Object(arguments) = serde_json::from_slice(&body)? else {
            anyhow::bail!("expected a JSON object");
        };
        Ok::<_, anyhow::Error>((name, arguments))
    })
    .await??;
    let Some(ino) = vfs.control_tool(&name) else {
        return reply(
            stream,
            RUN_FAILED,
            br#"{"error":{"message":"unknown tool"}}"#,
        )
        .await;
    };
    let fh = vfs.open(ino).await.ok().context("tool unavailable")?.fh;
    let output = vfs.invoke(ino, fh, arguments).await;
    vfs.release(ino, fh);
    let output = output.ok().context("tool invocation failed")?;
    if output.bytes.len() > MAX_REPLY {
        return reply(
            stream,
            RUN_FAILED,
            br#"{"error":{"message":"tool executed but result exceeds 16 MiB"}}"#,
        )
        .await;
    }
    let status = match output.status {
        ToolStatus::Json => RUN_SUCCEEDED,
        ToolStatus::Text => RUN_TEXT,
        ToolStatus::Error => RUN_FAILED,
    };
    reply(stream, status, &output.bytes).await
}

async fn reply(mut stream: UnixStream, status: i32, body: &[u8]) -> Result<()> {
    timeout(IO_LIMIT, async {
        stream.write_u8(status as u8).await?;
        stream.write_u32(body.len() as u32).await?;
        stream.write_all(body).await
    })
    .await??;
    Ok(())
}

pub fn invoke(path: &Path, tool: &OsStr, args: &[OsString]) -> Result<bool> {
    invoke_inner(path, tool, args, true)
}

pub fn invoke_from_path(path: &Path, tool: &OsStr, args: &[OsString]) -> Result<bool> {
    invoke_inner(path, tool, args, false)
}

fn invoke_inner(path: &Path, tool: &OsStr, args: &[OsString], explicit: bool) -> Result<bool> {
    let tool = tool
        .to_str()
        .filter(|s| valid(s))
        .context("expected one tool name")?;
    let (pretty, args) = match args {
        [flag, rest @ ..] if flag == "--pretty" => (true, rest),
        _ => (false, args),
    };
    let input = tool_input(args)?;
    ensure!(input.len() <= MAX_REQUEST, "control request exceeds 1 MiB");
    let endpoint = Endpoint::new(path)?;
    let m = endpoint.path.symlink_metadata()?;
    ensure!(
        m.file_type().is_socket() && m.uid() == uid() && m.mode() & 0o777 == 0o600,
        "expected a private control socket"
    );
    let token = endpoint.token()?;
    let (bytes, status) = Builder::new_current_thread()
        .enable_all()
        .build()?
        .block_on(async {
            let mut stream = timeout(IO_LIMIT, UnixStream::connect(&endpoint.path)).await??;
            ensure!(
                stream.peer_cred()?.uid() == uid(),
                "control peer uid mismatch"
            );
            endpoint.check()?;
            timeout(IO_LIMIT, async {
                match stream.read_u8().await? {
                    READY => (),
                    BUSY => anyhow::bail!("control server busy, no request was accepted"),
                    _ => anyhow::bail!("unexpected control handshake"),
                }
                stream.write_all(&token).await?;
                match stream.read_u8().await? {
                    READY => (),
                    NAMED_CORE if explicit => (),
                    NAMED_CORE => anyhow::bail!(
                        "named mounts require explicit invoke --ctl-sock for core tools"
                    ),
                    _ => anyhow::bail!("control authentication failed"),
                }
                Ok::<_, anyhow::Error>(())
            })
            .await??;
            timeout(IO_LIMIT, async {
                stream.write_u16(tool.len() as u16).await?;
                stream.write_u32(input.len() as u32).await?;
                stream.write_all(tool.as_bytes()).await?;
                stream.write_all(&input).await?;
                stream.shutdown().await
            })
            .await??;
            // Include the MCP maximum total deadline and the outbound transfer.
            timeout(Duration::from_secs(130), async {
                let status = i32::from(stream.read_u8().await?);
                let n = stream.read_u32().await? as usize;
                ensure!(
                    matches!(status, RUN_SUCCEEDED | RUN_TEXT | RUN_FAILED) && n <= MAX_REPLY,
                    "invalid control reply"
                );
                let mut bytes = vec![0; n];
                stream.read_exact(&mut bytes).await?;
                Ok::<_, anyhow::Error>((bytes, status))
            })
            .await?
        })?;
    write_result(&bytes, pretty, status, io::stdout().lock())
}

pub fn serve(path: &OsStr, args: &[OsString]) -> Result<bool> {
    // Install both limits before starting Tokio. Re-exec keeps cancellation,
    // cache invalidation and observed receipts on the normal MCP timeout path.
    let limits = if args.first().is_some_and(|f| f == "--fast-fail-s") {
        let seconds = args
            .get(1)
            .and_then(|s| s.to_str())
            .and_then(|s| s.parse::<u32>().ok())
            .filter(|n| (1..=120).contains(n))
            .context("--fast-fail-s requires 1..120 seconds")?;
        ensure!(
            args.get(2).is_none_or(|f| f != "--fast-fail-s"),
            "duplicate --fast-fail-s"
        );
        let millis = seconds * 1000;
        Some((millis, millis, &args[2..]))
    } else if std::env::var_os("MCPFS_REQUEST_IDLE_MS").is_none()
        && std::env::var_os("MCPFS_REQUEST_MAX_MS").is_none()
    {
        Some((5000, 30000, args))
    } else {
        None
    };
    if let Some((idle, max, rest)) = limits {
        return Err(Command::new(std::env::current_exe()?)
            .args(["serve", "--ctl-sock"])
            .arg(path)
            .args(rest)
            .env("MCPFS_REQUEST_IDLE_MS", idle.to_string())
            .env("MCPFS_REQUEST_MAX_MS", max.to_string())
            .exec()
            .into());
    }
    let (catalog, args) = CatalogLimits::parse(args)?;
    ensure!(
        matches!(args, [flag, _, ..] if flag == "--")
            || matches!(args, [init, flag, _, ..] if init == "--initialize-first" && flag == "--"),
        "expected [--initialize-first] -- PROGRAM [ARGS...]"
    );
    let mut mount = vec![OsString::from("stdio://"), path.to_owned()];
    mount.extend_from_slice(args);
    let (_, servers) = parse_mount(&mount)?;
    let helper = std::env::current_exe()?;
    let endpoint = Endpoint::new(Path::new(path))?;
    ensure!(
        matches!(endpoint.path.symlink_metadata(), Err(e) if e.kind() == io::ErrorKind::NotFound),
        "control endpoint already exists or is inaccessible"
    );
    Runtime::new()?.block_on(async {
        let (vfs, sessions) =
            Vfs::connect_with_catalog_limits(servers, &helper, None, catalog).await?;
        let serving = async {
            let mut term = signal(SignalKind::terminate())?;
            let mut stop = signal(SignalKind::interrupt())?;
            let bridge = Bridge::start(endpoint)?;
            tokio::select! {
                _ = term.recv() => Ok(()),
                _ = stop.recv() => Ok(()),
                result = bridge.run(vfs) => result,
            }
        }
        .await;
        let stopped = sessions.shutdown().await;
        serving?;
        stopped?;
        Ok(true)
    })
}
