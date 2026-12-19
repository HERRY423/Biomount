"""Mount-scoped egress decisions. Only trusted adapters classify their requests."""

from __future__ import annotations

import csv
import ipaddress
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass
from functools import lru_cache
from importlib import resources
from urllib.parse import urlsplit

from .config import CONFIG, ENSEMBL, current_config

MODES = ("open", "private", "offline")
CLASSES = ("S0", "S1", "S2", "S3")


def mode_name(value):
    if value not in MODES:
        raise ValueError("Biomount mode must be open, private or offline")
    return value


@dataclass(frozen=True)
class Policy:
    mode: str
    public_ids: bool = False
    legacy_local: bool = False
    project_bound: bool = False
    approved_hosts: frozenset[str] | None = None


_mounted = ContextVar("biomount_policy", default=None)


def current():
    mounted = _mounted.get()
    cfg = current_config()
    mode = "offline" if cfg.private else mode_name(cfg.mode)
    if mounted is None:
        return Policy(mode, legacy_local=cfg.private)
    # Legacy CONFIG assignments can tighten an active scope. They cannot
    # circumvent a restriction that was already in force when it was mounted.
    if (cfg.private and not mounted.legacy_local) or MODES.index(mode) > MODES.index(mounted.mode):
        return Policy(mode, False, cfg.private, mounted.project_bound, mounted.approved_hosts)
    return mounted


def local_host(host):
    if not host:
        return False
    try:
        if ipaddress.ip_address(host).is_loopback:
            return True
    except ValueError:
        pass
    hosts = current().approved_hosts
    return host.lower() in CONFIG.local_hosts and (hosts is None or host.lower() in hosts)


def _local_endpoint(url):
    parts = urlsplit(url)
    return parts.scheme in ("http", "https") and parts.username is None and local_host(parts.hostname)


@contextmanager
def mount(mode=None, project=None, legacy=False, *, _fresh_runtime=False):
    parent = current()
    modes = [parent.mode, mode_name(CONFIG.mode)]
    if mode is not None:
        modes.append(mode_name(mode))
    if project is not None:
        modes.append(project.privacy)
        if project.sample_derived:
            modes.append("private")
    legacy = legacy or parent.legacy_local or CONFIG.private
    effective = "offline" if legacy else max(modes, key=MODES.index)
    # Never transfer a project's permission to a new runtime. A nested project
    # cannot override a denial made by an enclosing project.
    allow = parent.public_ids and not _fresh_runtime
    if project is not None:
        allow = (project.allow_public_ids and not ({"genes", "proteins"} & set(project.sample_derived))
                 and (not parent.project_bound or parent.public_ids))
    hosts = None
    if effective != "open":
        hosts = CONFIG.local_hosts
        if parent.approved_hosts is not None:
            hosts = hosts & parent.approved_hosts
        for name, default in ENSEMBL.items():
            endpoint = getattr(CONFIG, name)
            if (name in CONFIG._explicit_endpoints or endpoint != default) and not _local_endpoint(endpoint):
                key = "BIOMOUNT_" + name.upper()
                raise ValueError(f"{key} must name a loopback or BIOMOUNT_LOCAL_HOSTS endpoint in {effective} mode")
    policy = Policy(effective, bool(effective == "private" and allow), legacy,
                    parent.project_bound or project is not None, hosts)
    token = _mounted.set(policy)
    try:
        yield policy
    finally:
        _mounted.reset(token)


@lru_cache(maxsize=1)
def rules():
    with (resources.files("biomount") / "egress-policy.tsv").open(encoding="utf-8") as stream:
        return {r["source"].casefold(): r for r in csv.DictReader(stream, delimiter="\t")}


class PolicyDenied(Exception):
    def __init__(self, req, tool):
        self.mode, self.tool, self.input_class = current().mode, tool, req.input_class
        super().__init__(f"BIOMOUNT_POLICY_DENIED: {self.mode} mode, {tool}, {req.source}, "
                         f"{req.input_class}. Use a local dataset or verified snapshot for this operation.")


def peer_input_class(params, recognized):
    """Unreviewed peer arguments never qualify for transmission through the stdio gateway."""
    args = params.get("arguments") if isinstance(params, dict) else None
    if args:
        sensitive = {"variant", "variants", "coordinate", "coordinates", "sample", "sample_id"}
        return "S2" if isinstance(args, dict) and args.keys() <= sensitive else "S3"
    return "S0" if recognized else "S3"


def permits(req):
    policy = current()
    parts = urlsplit(req.url)
    if (parts.scheme not in ("http", "https") or not parts.hostname or policy.mode == "offline"
            or req.input_class not in CLASSES):
        return False
    row = rules().get(req.source.casefold())
    if req.source.casefold() in ("biomount observatory", "biomount radar"):
        # Also applies at every redirect before the next HTTP request.
        if not row or parts.scheme != "https" or parts.netloc != parts.hostname or parts.fragment:
            return False
    if policy.mode == "open":
        if not row:
            return True  # Open mounts also support extension and bulk-download adapters.
        hosts = row["hosts"].split(",")
        mirror = req.source in ("Ensembl REST", "Ensembl VEP") and any(
            req.url.startswith(base + "/") for base in (CONFIG.ensembl_url, CONFIG.ensembl_grch37_url))
        return (parts.hostname in hosts or mirror) and "open" in row[req.input_class].split(",")
    if parts.username is not None or parts.fragment:
        return False
    if req.source in ("Ensembl REST", "Ensembl VEP") and _local_endpoint(req.url):
        return req.input_class in ("S0", "S1", "S2") and any(
            req.url.startswith(base + "/") for base in (CONFIG.ensembl_url, CONFIG.ensembl_grch37_url))
    return bool(policy.public_ids and row and req.input_class == "S0" and parts.scheme == "https"
                and parts.port in (None, 443) and parts.hostname in row["hosts"].split(",")
                and "private" in row["S0"].split(","))


def check(req, *, sending=False, redirected=False):
    from .fetch import LocalMiss, current as call_context
    from . import ledger
    policy = current()
    if policy.legacy_local:
        raise LocalMiss()
    tool = call_context().tool
    allowed = not redirected and permits(req)
    if sending or not allowed:
        ledger.record(req, tool, policy.mode, allowed)
    if not allowed:
        raise PolicyDenied(req, tool)
