"""Mount-scoped egress decisions. Only trusted adapters classify their requests."""

from __future__ import annotations

import csv
import ipaddress
import os
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass
from functools import lru_cache
from importlib import resources
from urllib.parse import urlsplit

from .config import CONFIG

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


_mounted = ContextVar("biomount_policy", default=None)


def current():
    mounted = _mounted.get()
    if mounted is not None:
        return mounted
    return Policy("offline" if CONFIG.private else mode_name(CONFIG.mode), legacy_local=CONFIG.private)


def local_host(host):
    if not host:
        return False
    try:
        return ipaddress.ip_address(host).is_loopback or host in CONFIG.local_hosts
    except ValueError:
        return host.lower() in CONFIG.local_hosts


def _local_endpoint(url):
    parts = urlsplit(url)
    return parts.scheme in ("http", "https") and parts.username is None and local_host(parts.hostname)


@contextmanager
def mount(mode=None, project=None, legacy=False):
    parent = current()
    modes = [parent.mode]
    if mode is not None:
        modes.append(mode_name(mode))
    if project is not None:
        modes.append(project.privacy)
        if project.sample_derived:
            modes.append("private")
    legacy = legacy or parent.legacy_local
    effective = "offline" if legacy else max(modes, key=MODES.index)
    allow = parent.public_ids if project is None else (
        project.allow_public_ids and not ({"genes", "proteins"} & set(project.sample_derived)))
    policy = Policy(effective, bool(effective == "private" and allow), legacy)
    if effective != "open":
        for key in ("BIOMOUNT_ENSEMBL_URL", "BIOMOUNT_ENSEMBL_GRCH37_URL"):
            if key in os.environ and not _local_endpoint(os.environ[key]):
                raise ValueError(f"{key} must name a loopback or BIOMOUNT_LOCAL_HOSTS endpoint in {effective} mode")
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
