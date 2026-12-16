// Modified by the Biomount project. See UPSTREAM.md for the origin and changes.
mod fs;

use std::ffi::OsString;
use std::process::ExitCode;

use anyhow::{Context, Result, ensure};
use fuser::MountOption;
use mcpfs_vfs::{CatalogLimits, Server, Vfs, parse_mount};
use tokio::runtime::Runtime;

const USAGE: &str = "\
mcpfs-fusefs mount [--ctl-sock PATH] [CATALOG_OPTIONS] SERVER_URI MOUNTPOINT [--initialize-first] [--resource URI]... [-- PROGRAM ARG...]
mcpfs-fusefs mount [--ctl-sock PATH] [CATALOG_OPTIONS] MOUNTPOINT --server NAME URI [--initialize-first] [--resource URI]... [--bearer-token-env VAR] [--command PROGRAM ARG...] [--server NAME URI ...]...

In a named mount, --command consumes arguments up to the next --server.
The control socket and dynamic templates select only the stdio server named core.";

fn mount(args: &[OsString]) -> Result<bool> {
    let (control, args) = match args {
        [flag, path, args @ ..] if flag == "--ctl-sock" => (Some(path), args),
        _ => (None, args),
    };
    let (catalog, args) = CatalogLimits::parse(args)?;
    let (mountpoint, servers) = parse_mount(args)?;
    ensure!(
        control.is_none() || Server::core_index(&servers).is_some(),
        "control socket requires a stdio core in named mounts"
    );
    ensure!(
        mountpoint.is_dir(),
        "mountpoint must be an existing directory"
    );
    let rt = Runtime::new()?;
    let helper = std::env::current_exe()?;
    let (vfs, sessions) = rt.block_on(Vfs::connect_with_catalog_limits(
        servers, &helper, None, catalog,
    ))?;
    let control_task = if let Some(path) = control {
        let _guard = rt.enter();
        let bridge = match mcpfs_ioctl::control::Bridge::bind(path.as_ref()) {
            Ok(bridge) => bridge,
            Err(error) => {
                let _ = rt.block_on(sessions.shutdown());
                return Err(error);
            }
        };
        Some(rt.spawn(bridge.run(vfs.clone())))
    } else {
        None
    };
    let fs = fs::Mount::new(vfs, rt.handle().clone());
    let mounted = fuser::mount2(
        fs,
        mountpoint,
        &[
            MountOption::FSName("mcpfs".into()),
            MountOption::RO,
            MountOption::DefaultPermissions,
            MountOption::NoDev,
            MountOption::NoSuid,
            MountOption::Exec,
        ],
    );
    if let Some(task) = control_task {
        task.abort();
        let _ = rt.block_on(task);
    }
    let stopped = rt.block_on(sessions.shutdown());
    mounted.context("mounting FUSE filesystem")?;
    stopped?;
    Ok(true)
}

fn run() -> Result<bool> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    match args.as_slice() {
        [flag] if flag == "--capabilities-json" => {
            mcpfs_vfs::capabilities("mcpfs-fusefs");
            Ok(true)
        }
        [op, rest @ ..] if op == "mount" => mount(rest),
        [flag] if flag == "--help" || flag == "-h" => {
            println!("{USAGE}\n\n{}", CatalogLimits::HELP);
            Ok(true)
        }
        _ => mcpfs::run_helper(&args),
    }
}

fn main() -> ExitCode {
    match run() {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::FAILURE,
        Err(e) => {
            eprintln!("mcpfs-fusefs: {e:#}");
            ExitCode::FAILURE
        }
    }
}
