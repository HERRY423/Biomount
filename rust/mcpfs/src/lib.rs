// Modified by the Biomount project. See UPSTREAM.md for the origin and changes.
use std::ffi::OsString;
use std::path::Path;

use anyhow::{Context, Result, bail};

const USAGE: &str = "\
mcpfs serve --ctl-sock PATH [--fast-fail-s N] [--catalog-budget-mib M] [--max-nodes N] [--initialize-first] -- PROGRAM [ARGS...]
mcpfs invoke --ctl-sock PATH NAME [--pretty] [JSON_OBJECT | -]
mcpfs invoke TOOL_PATH [--pretty] [JSON_OBJECT | -]
mcpfs search SEARCH_SCRIPT [--tools] [--resources] [--skills] QUERY";

/// Run the helper commands used by generated tool and search scripts.
pub fn run_helper(args: &[OsString]) -> Result<bool> {
    match args {
        [flag] if flag == "--capabilities-json" => {
            mcpfs_vfs::capabilities("mcpfs");
            Ok(true)
        }
        [op, flag, path, rest @ ..] if op == "serve" && flag == "--ctl-sock" => {
            mcpfs_ioctl::control::serve(path, rest)
        }
        [op, flag, path, tool, rest @ ..] if op == "invoke" && flag == "--ctl-sock" => {
            mcpfs_ioctl::control::invoke(Path::new(path), tool, rest)
        }
        [op, flag, ..] if op == "invoke" && flag == "--ctl-sock" => bail!("{USAGE}"),
        [op, file, rest @ ..] if op == "invoke" => {
            let file = Path::new(file);
            if let Some(socket) = std::env::var_os("MCPFS_CTL_SOCK") {
                let name = file
                    .file_name()
                    .filter(|_| {
                        file.parent()
                            .and_then(Path::file_name)
                            .is_some_and(|p| p == "tools")
                    })
                    .context("MCPFS_CTL_SOCK needs a tools/NAME path")?;
                return mcpfs_ioctl::control::invoke_from_path(Path::new(&socket), name, rest);
            }
            mcpfs_ioctl::invoke_cli(file, rest)
        }
        [op, file, rest @ ..] if op == "search" => mcpfs_vfs::search_script(Path::new(file), rest),
        [flag] if flag == "--help" || flag == "-h" => {
            println!("{USAGE}");
            Ok(true)
        }
        _ => bail!("{USAGE}"),
    }
}
