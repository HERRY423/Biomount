"""Compose independent MCP servers using the pinned mcpfs named-mount syntax."""

from __future__ import annotations

import argparse
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import urlsplit

from . import policy
from .config import CONFIG, current_config, scoped
from .projects import Project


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


@dataclass
class Peer:
    name: str
    options: list[str]
    command: list[str] | None
    managed: bool
    public_project: tuple = ()

    def arguments(self, mode, netns, env=None):
        args = self.options.copy()
        if self.managed:
            if not netns:
                raise ValueError(f"{self.name}: managed stdio requires working Linux unshare -Urn; use core alone on this host")
            return [*args, "--command", sys.executable, "-m", "biomount.peer_proxy", mode, self.name,
                    *self.public_project, netns, *self.command]
        isolate = self.command and mode == "offline" and netns
        if self.command:
            args.extend(("--command", "env"))
            inherited = os.environ if env is None else env
            for key in sorted(k for k in inherited if k.startswith("BIOMOUNT_") or k == "NCBI_API_KEY"):
                args.extend(("-u", key))
            args.append("--")
            if isolate:
                args.extend((netns, "-Urn", "--"))
            args.extend(self.command)
        if mode != "open":
            network = "separate network namespace" if isolate else "host network"
            print(f"WARNING: unmanaged peer {self.name} ({network}); peer calls bypass Biomount policy and audit.", file=sys.stderr)
        return args


def _peer(server, used, *, mode="open", govern=False, unsafe=False):
    if not isinstance(server, dict) or set(server) - {"name", "command", "url", "bearer_token_env", "resources", "initialize_first", "managed"}:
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
    managed = server.get("managed", False)
    if not isinstance(managed, bool):
        raise ValueError("managed must be boolean")
    managed = managed or govern
    if managed and "command" not in server:
        raise ValueError(f"{name}: managed peers require a local stdio command")
    if mode != "open" and not managed and not unsafe:
        raise ValueError(f"{mode} mount refuses unmanaged peer {name}; use a managed stdio peer "
                         "or explicitly accept --unsafe-unmanaged-peers")
    args = ["--server", name, uri]
    if not isinstance(server.get("initialize_first", False), bool):
        raise ValueError("initialize_first must be boolean")
    if managed or server.get("initialize_first"):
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
    command = server.get("command")
    if "command" in server and (not isinstance(command, list) or not command or not all(isinstance(s, str) for s in command)
                                or not command[0] or "--server" in command):
        raise ValueError("expected a nonempty command argv array without the mcpfs --server separator")
    return Peer(name, args, command, managed)


def _network_namespace():
    binary = shutil.which("unshare")
    if binary:
        try:
            if subprocess.run([binary, "-Urn", "--", "true"], capture_output=True, timeout=5).returncode == 0:
                return binary
        except (OSError, subprocess.TimeoutExpired):
            pass
    return None


_RUNTIME_PIN = "48b359f59fb58b7d679594d42dadaa205fd2e62c"
_BASE = {"catalog_limits", "deadlines", "initialize_first", "read_only_cache"}


def _require_runtime(binary, options):
    """Fail before creating a mountpoint or passing any selectors or credentials."""
    files = getattr(options, "backing_add", ())
    backing = options.backing_socket or files
    required = _BASE | {feature for feature, enabled in (
        ("dynamic", options.dynamic), ("typed_templates", options.dynamic),
        ("observation", options.observe), ("audit_stream", options.observe),
        ("verified_lru", backing), ("control_bearer", options.ctl_sock),
        ("control_backpressure", options.ctl_sock),
        ("named_core", getattr(options, "named_core", False)), ("multi_backing", backing),
        ("verified_backing", backing), ("control", options.ctl_sock)) if enabled}
    try:
        result = subprocess.run([binary, "--capabilities-json"], stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                                stderr=subprocess.DEVNULL, timeout=10, env={"PATH": os.defpath, "LANG": "C"})
        if result.returncode or len(result.stdout) > 16384:
            raise ValueError()
        doc = json.loads(result.stdout)
        if (not isinstance(doc, dict) or doc.get("binary") != "mcpfs-fusefs" or type(doc.get("protocol")) is not int
                or doc["protocol"] != 1 or doc.get("upstream") != _RUNTIME_PIN
                or not isinstance(doc.get("features"), list)
                or not all(isinstance(v, str) for v in doc["features"])
                or not required.issubset(doc["features"])):
            raise ValueError()
    except (OSError, ValueError, subprocess.TimeoutExpired, RecursionError):
        raise ValueError("incompatible mcpfs capabilities, rebuild with scripts/install_mcpfs.sh") from None


def run(argv, prefix):
    parser = argparse.ArgumentParser(prog="biomount mount", description=__doc__, allow_abbrev=False)
    parser.add_argument("mountpoint", type=Path, nargs="?", default=Path.home() / "bio")
    parser.add_argument("--background", action="store_true")
    parser.add_argument("--live", action="store_true", help="follow local release updates instead of pinning them at mount")
    parser.add_argument("--dynamic", action="store_true", help="offline /bio template lookups without catalog preload")
    parser.add_argument("--observe", action="store_true", help="record VFS operations in .session/readset.json")
    parser.add_argument("--fast-fail-s", type=int, help="fixed MCP deadline in seconds, 1–120 (disables progress renewal)")
    parser.add_argument("--ctl-sock", type=Path, help="core-only tool socket under a private directory")
    parser.add_argument("--backing-socket", type=Path, help="one-shot local projection fd broker")
    parser.add_argument("--backing-expect", help="trusted v2 projection ID for the local broker")
    parser.add_argument("--backing-add", nargs=3, action="append", default=[], metavar=("LABEL", "SOCKET", "ID"),
                        help="repeat for independently pinned local/LABEL.ext projections (8 files total)")
    parser.add_argument("--catalog-budget-mib", type=int, help="mount-wide mcpfs discovery budget in MiB")
    parser.add_argument("--max-nodes", type=int, help="mount-wide mcpfs projected node limit")
    parser.add_argument("--mode", choices=policy.MODES, action="append", default=[])
    select = parser.add_mutually_exclusive_group()
    select.add_argument("--project", type=Path)
    select.add_argument("--snapshot", type=Path)
    select.add_argument("--workspace", type=Path)
    parser.add_argument("--resource", action="append", default=[], help="extra core resource URI")
    parser.add_argument("--with-biomcp", action="store_true", help="add local 'biomcp serve' as wide")
    parser.add_argument("--biomcp-public", action="store_true",
                        help="allow typed BioMCP get/search for approved public project genes/proteins via Biomount")
    parser.add_argument("--extra-server", nargs=2, action="append", default=[], metavar=("NAME", "COMMAND"),
                        help="repeat to add stdio peers; COMMAND is a quoted argv string")
    parser.add_argument("--stack", type=Path, help="TOML or JSON file declaring named peers")
    safety = parser.add_mutually_exclusive_group()
    safety.add_argument("--govern-peers", action="store_true", help="isolate local stdio peers and audit peer requests")
    safety.add_argument("--unsafe-unmanaged-peers", action="store_true", help="allow peers outside mount policy and audit")
    opts = parser.parse_args(argv)
    if opts.fast_fail_s is not None and not 1 <= opts.fast_fail_s <= 120:
        raise ValueError("--fast-fail-s requires 1 to 120 seconds")
    for limit in (opts.catalog_budget_mib, opts.max_nodes):
        if limit is not None and limit <= 0:
            raise ValueError("--catalog-budget-mib and --max-nodes require positive integers")
    peers = _stack(opts.stack) if opts.stack else []
    if opts.with_biomcp:
        peers.append({"name": "wide", "command": ["biomcp", "serve"], "initialize_first": True})
    peers.extend({"name": name, "command": shlex.split(command)} for name, command in opts.extra_server)
    env = current_config().child_env() if scoped() else os.environ.copy()
    project_path = opts.project or (None if opts.snapshot or opts.workspace else env.get("BIOMOUNT_PROJECT"))
    snapshot = opts.snapshot or (None if opts.project or opts.workspace else env.get("BIOMOUNT_SNAPSHOT"))
    if project_path and snapshot:
        raise ValueError("choose either a project or a snapshot")
    if opts.live and (snapshot or opts.workspace):
        raise ValueError("--live cannot follow updates on a snapshot or workspace")
    if (opts.backing_socket is None) != (opts.backing_expect is None):
        raise ValueError("--backing-socket and --backing-expect must be set together")
    if opts.backing_socket and not re.fullmatch("[0-9a-f]{64}", opts.backing_expect):
        raise ValueError("--backing-expect requires a lowercase SHA-256")
    files = {"records": opts.backing_socket} if opts.backing_socket else {}
    for label, path, pin in opts.backing_add:
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,63}", label) or label in files:
            raise ValueError("each projection requires a unique, safe label")
        if not re.fullmatch("[0-9a-f]{64}", pin):
            raise ValueError("--backing-add requires a lowercase SHA-256")
        files[label] = Path(path)
    if len(files) > 8:
        raise ValueError("at most 8 projections per mount")
    endpoints = list(files.values())
    if opts.ctl_sock:
        endpoints.extend((opts.ctl_sock, Path(str(opts.ctl_sock) + ".token")))
    if any(not p.is_absolute() for p in endpoints):
        raise ValueError("socket paths must be absolute")
    if len({p.resolve() for p in endpoints}) != len(endpoints):
        raise ValueError("use distinct sockets for local data and tool calls")
    mixed = bool(peers and (endpoints or opts.dynamic))
    opts.named_core = mixed or bool(peers and opts.observe)
    if opts.ctl_sock and (snapshot or opts.workspace):
        raise ValueError("frozen views do not expose a tool socket")
    if opts.dynamic and opts.resource:
        raise ValueError("dynamic views do not accept arbitrary extra resources")
    if opts.dynamic and snapshot and not (Path(snapshot) / "manifest.json").is_file():
        raise ValueError("expected a snapshot manifest")
    if opts.dynamic and opts.workspace and not (opts.workspace / "workspace.json").is_file():
        raise ValueError("expected a review workspace")
    try:
        project = Project.load(project_path) if project_path else None
    except OSError as exc:
        raise ValueError("cannot open project") from exc
    requested = max(opts.mode, key=policy.MODES.index, default=None)
    requires_offline = snapshot or opts.workspace or opts.dynamic or files
    with policy.mount("offline" if requires_offline else requested, project) as effective:
        mode = effective.mode
    # Validate every peer before discovery, namespace probing or mountpoint creation.
    used = {"core"}
    peers = [_peer(spec, used, mode=mode, govern=opts.govern_peers, unsafe=opts.unsafe_unmanaged_peers)
             for spec in peers]
    if mixed and any(not peer.managed for peer in peers):
        raise ValueError("dynamic or socket mounts require managed stdio peers, use --govern-peers")
    if (opts.dynamic and "bio" in used) or (files and "local" in used):
        raise ValueError("peer name conflicts with a reserved mount directory")
    if opts.biomcp_public:
        if not (opts.with_biomcp and opts.govern_peers):
            raise ValueError("--biomcp-public requires --govern-peers --with-biomcp")
        from .peer_public import Lookups, fingerprint
        Lookups(mode, project)
        wide = next(peer for peer in peers if peer.name == "wide")
        wide.public_project = ("--biomcp-public", str(Path(project_path).resolve()), fingerprint(project))
    needs_ns = any(peer.command and (mode == "offline" or peer.managed) for peer in peers)
    netns = _network_namespace() if needs_ns else None
    root = Path(__file__).resolve().parent.parent
    local = root / "rust/mcpfs/target/release/mcpfs-fusefs"
    binary = os.environ.get("MCPFS_FUSEFS") or (str(local) if local.is_file() else shutil.which("mcpfs-fusefs"))
    if not binary:
        raise ValueError("install mcpfs-fusefs with scripts/install_mcpfs.sh or set MCPFS_FUSEFS")
    mountpoint = opts.mountpoint.expanduser().resolve()
    # Binding under the mountpoint would hide the control endpoint on mount.
    for endpoint in endpoints:
        if endpoint.resolve().is_relative_to(mountpoint) or endpoint.parent.resolve().is_relative_to(mountpoint):
            raise ValueError("choose a private socket directory outside the mountpoint")
    if mountpoint.is_mount():
        raise ValueError(f"{mountpoint} is already mounted")
    if scoped():
        env["BIOMOUNT_MODE"] = mode
        if effective.approved_hosts is not None:
            env["BIOMOUNT_LOCAL_HOSTS"] = ",".join(sorted(CONFIG.local_hosts & effective.approved_hosts))
        if effective.legacy_local:
            env["BIOMOUNT_PRIVACY"] = "local"
    # Each mount requires explicit opt-in, even if another mcpfs client set these.
    for key in ("MCPFS_BACKING_SOCKET", "MCPFS_BACKING_EXPECT", "MCPFS_BACKING_FILES",
                "MCPFS_OBSERVE", "MCPFS_DYNAMIC", "MCPFS_CTL_SOCK"):
        env.pop(key, None)
    if opts.fast_fail_s is not None:
        fixed = str(opts.fast_fail_s * 1000)
        env.update(MCPFS_REQUEST_IDLE_MS=fixed, MCPFS_REQUEST_MAX_MS=fixed)
    elif not {"MCPFS_REQUEST_IDLE_MS", "MCPFS_REQUEST_MAX_MS"}.intersection(env):
        env.update(MCPFS_REQUEST_IDLE_MS="5000", MCPFS_REQUEST_MAX_MS="30000")
        # Give a progressing single core time to finish before the RPC ceiling.
        if not peers:
            env.setdefault("BIOMOUNT_DEADLINE", "25")
    if opts.observe:
        env["MCPFS_OBSERVE"] = "1"
    if opts.backing_socket:
        env.update(MCPFS_BACKING_SOCKET=str(opts.backing_socket), MCPFS_BACKING_EXPECT=opts.backing_expect)
    if opts.backing_add:
        env["MCPFS_BACKING_FILES"] = json.dumps(opts.backing_add, separators=(",", ":"))
    # mcpfs projects individual named tools and resources into the mount.
    core = [sys.executable, "-m", "biomount", *prefix, "--mode", mode, "serve", "--classic"]
    if opts.dynamic:
        env["MCPFS_DYNAMIC"] = "1"
        core.append("--dynamic")
    if opts.live:
        core.append("--live")
    if opts.project:
        core.extend(("--project", str(opts.project.resolve())))
    if opts.snapshot:
        core.extend(("--snapshot", str(opts.snapshot.resolve())))
    if opts.workspace:
        core.extend(("--workspace", str(opts.workspace.resolve())))
    budget, nodes = opts.catalog_budget_mib, opts.max_nodes
    if not (project_path or snapshot or opts.workspace or opts.dynamic) and (CONFIG.data_dir / "gene-catalog/active.json").is_file():
        budget = budget or 256
        nodes = nodes or (524288 if peers else 262144)
    limits = ["--ctl-sock", str(opts.ctl_sock)] if opts.ctl_sock else []
    for option, value in (("--catalog-budget-mib", budget), ("--max-nodes", nodes)):
        if value is not None:
            limits.extend((option, str(value)))
    extra = [v for uri in opts.resource for v in ("--resource", uri)]
    if peers:
        cmd = [binary, "mount", *limits, str(mountpoint), "--server", "core", "stdio://", *extra, "--command", *core]
        for peer in peers:
            cmd.extend(peer.arguments(mode, netns, env))
    else:
        cmd = [binary, "mount", *limits, "stdio://", str(mountpoint), *extra, "--", *core]
    _require_runtime(binary, opts)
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
