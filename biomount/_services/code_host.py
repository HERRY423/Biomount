"""Assemble Code Mode once, from host options. Paths and public keys stay outside the program."""

import argparse
from contextlib import ExitStack
import json
import os
from pathlib import Path
import sys
from types import SimpleNamespace

from . import code_channel, evidence_bus, evidence_session, fact_replica, policy, predicate_core, server, session_review


def _config(path):
    p = Path(path)
    if not p.is_file() or p.stat().st_size > 1 << 20:
        raise ValueError("use a bounded local JSON profile")
    cfg = predicate_core._decode(p.read_bytes())
    if not isinstance(cfg, dict):
        raise ValueError("expected a host profile")
    return cfg


def _options(argv):
    parser = argparse.ArgumentParser(prog="bm serve --code", allow_abbrev=False,
                                     description="Combine two-tool MCP sources. Only host options can name files.")
    parser.add_argument("--code", action="store_true")
    parser.add_argument("--profile", type=Path, help="host JSON, with paths relative to the profile")
    parser.add_argument("--lookup", action="store_true", help="enable the public lookup adapters under mount policy")
    parser.add_argument("--session", help="new private capture directory, implies --lookup")
    parser.add_argument("--locked", help="public session or linked study")
    parser.add_argument("--expect-lock")
    parser.add_argument("--previous-lock", help="previous public edition for incremental compilation")
    parser.add_argument("--previous-pin")
    parser.add_argument("--author", action="store_true", help="enable templates, implied by --locked")
    parser.add_argument("--workspace")
    parser.add_argument("--report-rules")
    parser.add_argument("--evidence-cache")
    parser.add_argument("--expect-snapshot")
    parser.add_argument("--connect-daemon", help="host-pinned biomountd directory for local resource reads")
    parser.add_argument("--a2a-config", help="signed host card and public key JSON for /a2a")
    parser.add_argument("--receiver", help="trusted issuer keys and policy JSON, no private keys")
    parser.add_argument("--require-claim", action="append", help="optional legacy envelope receiver")
    parser.add_argument("--http-config")
    parser.add_argument("--http-port", type=int)
    values = vars(parser.parse_args(argv))
    path = values.pop("profile")
    values.pop("code")
    screens = None
    if path:
        raw = _config(path)
        if "screens" in raw:
            screens = (path.resolve().parent, raw.pop("screens"))
        if set(raw) - values.keys():
            raise ValueError("unknown profile setting")
        for k, v in raw.items():
            if values[k] not in (None, False) or v is None:
                raise ValueError("each host setting must have one value")
            if k in ("lookup", "author"):
                if type(v) is not bool:
                    raise ValueError("expected a boolean host option")
            elif k == "require_claim":
                if not isinstance(v, list) or not v or not all(isinstance(n, str) for n in v):
                    raise ValueError("expected legacy claim names")
            elif k == "http_port":
                if type(v) is not int:
                    raise ValueError("expected an HTTP port")
            elif not isinstance(v, str) or not v:
                raise ValueError("expected a host path or pin")
            elif k not in ("expect_lock", "expect_snapshot", "previous_pin"):
                v = str(path.absolute().parent / v)
            values[k] = v
    opt = SimpleNamespace(**values, screens=screens)
    if screens and (opt.http_config or opt.session or opt.lookup or opt.connect_daemon):
        raise ValueError("screens require offline stdio without external sources")
    if (bool(opt.locked or opt.evidence_cache) != bool(opt.expect_lock)
            or bool(opt.previous_lock) != bool(opt.previous_pin)
            or bool(opt.workspace) != bool(opt.report_rules)
            or bool(opt.evidence_cache) != bool(opt.expect_snapshot)
            or opt.previous_lock and not opt.locked or (opt.author or opt.require_claim) and not opt.locked
            or opt.http_port is not None and not opt.http_config):
        raise ValueError("pair sources with their required files and independent pins")
    if os.environ.get("BIOMOUNT_PROJECT") or os.environ.get("BIOMOUNT_SNAPSHOT"):
        raise ValueError("choose the project or snapshot service for an environment-bound mount")
    if not any((opt.locked, opt.workspace, opt.evidence_cache, opt.connect_daemon, opt.receiver, screens)):
        if path and not (opt.lookup or opt.session):
            raise ValueError("declare at least one host capability")
        opt.lookup = True
    if opt.session:
        if path and raw.get("lookup") is False:
            raise ValueError("private capture needs the lookup capability")
        opt.lookup = True
    if bool(opt.a2a_config) != bool(opt.http_config and opt.receiver):
        raise ValueError("pair an HTTP receiver with an explicit signed --a2a-config")
    if opt.http_config and (opt.session or opt.lookup or opt.connect_daemon
                            or opt.require_claim or opt.evidence_cache):
        raise ValueError("HTTP accepts only public locked studies and verification workspaces")
    return opt


def command(argv):
    from . import verification_tools
    opt = _options(argv)
    with ExitStack() as stack:
        if not opt.lookup:
            stack.enter_context(policy.mount("offline"))
        with policy.mount("offline"):
            workspace = cache = receiver = legacy = prior = view = a2a = screens = None
            if opt.screens:
                from . import native_packs
                screens = native_packs.mount_screens(*opt.screens)
            if opt.workspace:
                opt.watch_observatory = None
                workspace = verification_tools.open_workspace(opt)
            if opt.evidence_cache:
                cache = evidence_bus.PlanningChannel(opt.evidence_cache, opt.expect_snapshot, opt.expect_lock)
            # CodeChannel authenticates the two references on mount. Avoid parsing
            # large public tables twice on the ordinary server startup path.
            if opt.locked:
                view = SimpleNamespace(path=Path(opt.locked), pin=opt.expect_lock)
            if opt.previous_lock:
                prior = SimpleNamespace(path=Path(opt.previous_lock), pin=opt.previous_pin)
            if opt.require_claim:
                legacy = evidence_bus.Channel(session_review.load(view.path, view.pin), require_claim=opt.require_claim)
            if opt.receiver:
                cfg = _config(opt.receiver)
                strict = cfg.pop("require_table_replay", False)
                if type(strict) is not bool or strict and view is None:
                    raise ValueError("table replay requires a pinned public reference lock")
                if set(cfg) - {"trusted", "packs", "status", "require_bh", "max_age_days", "scope", "rules", "capacity",
                                "journal", "expect_checkpoint"}:
                    raise ValueError("unsupported receiver policy")
                try:
                    if "journal" in cfg:
                        cfg["journal"] = Path(opt.receiver).absolute().parent / cfg["journal"]
                    receiver = fact_replica.FactBus(**cfg, reference=view if strict else None)
                except (KeyError, TypeError) as exc:
                    raise ValueError("invalid receiver configuration") from exc
            if opt.a2a_config:
                from . import fact_transport
                credentials = _config(opt.a2a_config)
                if set(credentials) != {"card", "public_key"}:
                    raise ValueError("expected a signed service card and its independently pinned public key")
                a2a = fact_transport.Endpoint(receiver, **credentials)
        capture = stack.enter_context(evidence_session.Session("stdio", root=opt.session)) if opt.session else None
        channel = code_channel.CodeChannel(review=view, previous=prior, lookup=opt.lookup, capture=capture,
                                           workspace=workspace, cache=cache, receiver=receiver, legacy=legacy,
                                           daemon=opt.connect_daemon, a2a=a2a, screens=screens)
        if opt.http_config:
            from . import mcp_http
            return mcp_http.serve(channel, opt.http_config, opt.http_port)
        server.serve_stdio(snapshot=channel)
    if capture:
        print(json.dumps(capture.receipt), file=sys.stderr)
    return 0
