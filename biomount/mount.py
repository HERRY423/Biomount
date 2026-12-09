"""Compose independent MCP servers using the pinned mcpfs named-mount syntax."""

import argparse
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
from pathlib import Path
from urllib.parse import urlsplit

from . import policy
from .config import CONFIG


def _stack(path):
    if path.suffix == ".json":
        data = json.loads(path.read_text(encoding="utf-8"))
    else:
        try:
            import tomllib
        except ImportError:
            raise ValueError("TOML stacks require Python 3.11+; JSON stacks work on older Python") from None
        with path.open("rb") as stream:
            data = tomllib.load(stream)
    if not isinstance(data, dict) or set(data) != {"servers"} or not isinstance(data["servers"], list):
        raise ValueError("stack must contain a servers array")
    return data["servers"]


def _peer(server, used):
    if not isinstance(server, dict) or set(server) - {"name", "command", "url", "bearer_token_env", "resources", "initialize_first"}:
        raise ValueError("invalid stack server fields")
    name = server.get("name")
    if not isinstance(name, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name) or name in used:
        raise ValueError("each peer needs a unique name different from core")
    used.add(name)
    if ("url" in server) == ("command" in server):
        raise ValueError("select exactly one command or URL for " + name)
    uri = server.get("url", "stdio://")
    if "url" in server and (not isinstance(uri, str) or urlsplit(uri).scheme not in ("http", "https") or not urlsplit(uri).hostname):
        raise ValueError("expected an HTTP(S) MCP endpoint for " + name)
    args = ["--server", name, uri]
    if not isinstance(server.get("initialize_first", False), bool):
        raise ValueError("initialize_first must be boolean")
    if server.get("initialize_first"):
        args.append("--initialize-first")
    resources = server.get("resources", [])
    if not isinstance(resources, list) or not all(isinstance(s, str) and "://" in s for s in resources):
        raise ValueError("resources must be an array of resource URIs")
    for resource in resources:
        args.extend(("--resource", resource))
    if "bearer_token_env" in server:
        key = server["bearer_token_env"]
        if not uri.startswith("https://") or not isinstance(key, str) or not re.fullmatch("[A-Za-z_][A-Za-z0-9_]*", key):
            raise ValueError("bearer_token_env requires an HTTPS endpoint and an environment variable name")
        args.extend(("--bearer-token-env", key))
    if "command" in server:
        command = server["command"]
        if not isinstance(command, list) or not command or not all(isinstance(s, str) for s in command) or "--server" in command:
            raise ValueError("expected a nonempty command argv array without the mcpfs --server separator")
        # mcpfs strips named HTTP credentials. Scope Biomount's project, data and mode to core.
        args.extend(("--command", "env"))
        for key in sorted(k for k in os.environ if k.startswith("BIOMOUNT_")):
            args.extend(("-u", key))
        args.extend(("--", *command))
    return args


def run(argv, prefix):
    parser = argparse.ArgumentParser(prog="biomount mount", description=__doc__)
    parser.add_argument("mountpoint", type=Path, nargs="?", default=Path.home() / "bio")
    parser.add_argument("--background", action="store_true")
    parser.add_argument("--mode", choices=policy.MODES)
    select = parser.add_mutually_exclusive_group()
    select.add_argument("--project", type=Path)
    select.add_argument("--snapshot", type=Path)
    parser.add_argument("--resource", action="append", default=[], help="extra core resource URI")
    parser.add_argument("--with-biomcp", action="store_true", help="add local 'biomcp serve' as wide")
    parser.add_argument("--extra-server", nargs=2, action="append", default=[], metavar=("NAME", "COMMAND"),
                        help="repeat to add stdio peers; COMMAND is a quoted argv string")
    parser.add_argument("--stack", type=Path, help="TOML or JSON file declaring named peers")
    opts = parser.parse_args(argv)
    peers = _stack(opts.stack) if opts.stack else []
    if opts.with_biomcp:
        peers.append({"name": "wide", "command": ["biomcp", "serve"], "initialize_first": True})
    peers.extend({"name": name, "command": shlex.split(command)} for name, command in opts.extra_server)
    root = Path(__file__).resolve().parent.parent
    local = root / "third_party/mcpfs/target/release/mcpfs-fusefs"
    binary = os.environ.get("MCPFS_FUSEFS") or (str(local) if local.is_file() else shutil.which("mcpfs-fusefs"))
    if not binary:
        raise ValueError("install mcpfs-fusefs with scripts/install_mcpfs.sh or set MCPFS_FUSEFS")
    mountpoint = opts.mountpoint.expanduser().resolve()
    if mountpoint.is_mount():
        raise ValueError(f"{mountpoint} is already mounted")
    env = os.environ.copy()
    core = [sys.executable, "-m", "biomount", *prefix]
    if opts.mode:
        mode = max((policy.current().mode, opts.mode), key=policy.MODES.index)
        core.extend(("--mode", mode))
    core.append("serve")
    if opts.project:
        core.extend(("--project", str(opts.project.resolve())))
    if opts.snapshot:
        core.extend(("--snapshot", str(opts.snapshot.resolve())))
    if (not (opts.project or opts.snapshot or env.get("BIOMOUNT_PROJECT") or env.get("BIOMOUNT_SNAPSHOT"))
            and (CONFIG.data_dir / "gene-catalog/active.json").is_file()):
        env["MCPFS_BIOMOUNT_GENE_CATALOG"] = "1"
    extra = [v for uri in opts.resource for v in ("--resource", uri)]
    if peers:
        cmd = [binary, "mount", str(mountpoint), "--server", "core", "stdio://", *extra, "--command", *core]
        used = {"core"}
        for server in peers:
            cmd.extend(_peer(server, used))
    else:
        cmd = [binary, "mount", "stdio://", str(mountpoint), *extra, "--", *core]
    mountpoint.mkdir(parents=True, exist_ok=True)
    print(f"For hosts running updatedb, include {mountpoint} in PRUNEPATHS in /etc/updatedb.conf.", file=sys.stderr)
    if not opts.background:
        os.execvpe(binary, cmd, env)
    log = Path(env.get("XDG_STATE_HOME", Path.home() / ".local/state")) / "biomount/mount.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("a") as output:
        proc = subprocess.Popen(cmd, env=env, start_new_session=True, stdin=subprocess.DEVNULL,
                                stdout=output, stderr=subprocess.STDOUT)
    end = time.monotonic() + 60
    while proc.poll() is None and time.monotonic() < end:
        if mountpoint.is_mount():
            print(f"mounted at {mountpoint} (pid {proc.pid}, log {log})")
            return 0
        time.sleep(0.1)
    if proc.poll() is None:
        proc.terminate()
        try:
            proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            proc.kill()
            proc.wait()
    raise ValueError(f"mount did not come up; see {log}")
