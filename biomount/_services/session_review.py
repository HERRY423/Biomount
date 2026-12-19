"""Replay named sessions. Bind four-valued claims to standard paired BCR predicates."""

import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import re

from . import bcr, belnap, capture, claim_v3, claims, evidence_session as session, evaluator, execution, observed_facts, study, unified
from .projects import json_bytes
from .readset import claim_id
from .snapshots import digest, safe_path


def _ledger(root, expected):
    raw = unified._read(safe_path(root, ".biomount/session.ledger"))
    if digest(raw) != expected:
        raise ValueError("changed ledger")
    events, objects, total = [], {}, 0
    for n, line in enumerate(raw.splitlines(keepends=True), 1):
        event = claims._decode(line)
        if n > session.MAX_EVENTS or session.log_line(event) != line:
            raise ValueError("invalid ledger encoding")
        core = {"kind", "handle", "observed_on", "retracted", "baseline", "current", "previous", "sha256"}
        if event["kind"] == "tool":
            core.update(("tool", "arguments_sha256"))
            claim_id(event["tool"])
            if not re.fullmatch("[0-9a-f]{64}", event["arguments_sha256"]):
                raise ValueError("invalid tool input pin")
        elif event["kind"] in ("table", "anndata-var", "anndata-obs"):
            core.update(("key", "where", "identity", "delimiter", "check_bh"))
            if "evidence_type" in event:
                if event["kind"] != "table" or event["evidence_type"] not in session.EVIDENCE_TYPES:
                    raise ValueError("invalid table evidence type")
                core.add("evidence_type")
        else:
            raise ValueError("unknown source type")
        session._day(event["observed_on"])
        if (set(event) != core or event["handle"] != f"@e{n}" or
                event["previous"] != (events[-1]["sha256"] if events else None) or
                event["sha256"] != execution.digest({k: v for k, v in event.items() if k != "sha256"}) or
                event["retracted"] is not None and type(event["retracted"]) is not bool):
            raise ValueError("invalid observation chain")
        for side in study.SIDES:
            pin = event[side]
            if not re.fullmatch("[0-9a-f]{64}", pin):
                raise ValueError("invalid object digest")
            if pin not in objects:
                data = session._bytes(safe_path(root, ".biomount/objects/" + pin))
                total += len(data)
                if total > session.MAX_TOTAL or digest(data) != pin:
                    raise ValueError("invalid observation object")
                objects[pin] = data
        events.append(event)
    return events, objects


def _evaluate(sources, nodes, roots, *, native=None, incremental=None):
    plan, facts, depth = {}, {}, {}
    if not isinstance(nodes, dict) or not isinstance(roots, dict) or len(nodes) > session.MAX_NODES:
        raise ValueError("invalid session graph")
    if not roots and not nodes:
        return {}, {}, {"claims": [], "events": [], "nodes": 0, "visited": 0, "summary": {}}
    if not 1 <= len(roots) <= session.MAX_CLAIMS:
        raise ValueError("invalid claim count")
    edges = 0

    def visit(key, level):
        nonlocal edges
        if level > claim_v3.MAX_DEPTH or key not in nodes:
            raise ValueError("cycle, missing node or excessive depth")
        if key not in plan:
            node = nodes[key]
            if key != claim_v3._intern({}, node):
                raise ValueError("invalid expression hash")
            if "inputs" in node:
                facts[key] = (incremental.fact(key, sources, node) if incremental is not None
                              else sources.evaluate(node))
                plan[key], depth[key] = ("predicate", []), 1
            else:
                (op, children), = node.items()
                if (op not in ("merge", "all", "any", "not") or not isinstance(children, list)
                        or len(children) < (1 if op == "not" else 2) or len(set(children)) != len(children)):
                    raise ValueError("expected distinct operands")
                edges += len(children)
                if edges > session.MAX_EDGES:
                    raise ValueError("excessive edges")
                depth[key] = 1 + max(visit(child, level + 1) for child in children)
                plan[key] = op, children
            if depth[key] > claim_v3.MAX_DEPTH:
                raise ValueError("excessive graph depth")
        return depth[key]
    for name, key in roots.items():
        claim_id(name)
        visit(key, 1)
    if len(plan) != len(nodes):
        raise ValueError("unreachable expressions")
    states = [{k: pair[side]["state"] for k, pair in facts.items()} for side in study.SIDES]
    radar = belnap.compare(plan, roots, *states, native=native, incremental=incremental)
    return plan, facts, radar


def _priors(view):
    priors = {}
    for name, declaration in view.config.get("priors", {}).items():
        claim, _, slot = name.rpartition("#")
        if not re.fullmatch("[1-9][0-9]*", slot) or set(declaration) != {"input", "model"}:
            raise ValueError("expected a claim#ordinal and a model probability")
        node = view.leaves(claim)[int(slot) - 1]
        ref, model = declaration["input"], declaration["model"]
        if node in priors or not isinstance(model, str) or not model.isprintable() or not 1 <= len(model) <= 128:
            raise ValueError("repeated prior or invalid model name")
        event = view.sources.events[ref["handle"]]
        if event.get("evidence_type") != "in_silico_prior" or event["retracted"] is True:
            raise ValueError("expected an unretracted in-silico source")
        observation = view.sources.resolve(ref, "current", True)
        p = observation["actual"]
        if p is None or not 0 <= p <= 1:
            raise ValueError("prior probability must be between zero and one")
        priors[node] = {"type": "in_silico_prior", "model": model, "p_support": p,
                        "source_sha256": event["current"], "receipt": observation["receipt"]}
    return priors


class Review:
    def __init__(self, path, config, *, archived_reader=None, native=None, incremental=None, expected_bytes=None):
        if (set(config) - {"previous_lock", "links", "reviewed", "priors", "checks"} != {"name", "public", "date", "ledger_sha256", "nodes", "roots"}
                or "previous_lock" in config and not re.fullmatch("[0-9a-f]{64}", config["previous_lock"])
                or type(config["public"]) is not bool or session._day(config["date"]) is None):
            raise ValueError("invalid session configuration")
        claim_id(config["name"])
        self.path, self.config = path, config
        self.events, objects = _ledger(path.parent.resolve(), config["ledger_sha256"])
        self._public = config["public"]
        self.restricted_handles = frozenset(
            item["handle"] for item in self.events
            if any(session._restricted(item["kind"], objects[pin], item)
                   for pin in {item["baseline"], item["current"]}))
        if self._public and self.restricted_handles:
            raise ValueError("private observation in public session")
        self.native = native
        self.legacy_reader = evaluator.old_session(archived_reader, config, self.events)
        dialect = "linked" if "links" in config else "session"
        quantitative = (config.get("checks") or any(item.get("check_bh") for item in self.events) or
                        any(node.get("op") in ("meta", "posterior") for node in config["nodes"].values()))
        self.quantitative = bool(quantitative and not self.legacy_reader and archived_reader != evaluator.pin(dialect))
        self.sources = observed_facts.Sources(self.events, objects, modern=self.quantitative)
        self.methodology = {}
        if "checks" in config:
            from . import methodology
            if not self.quantitative or not config["checks"]:
                raise ValueError("methodology requires the quantitative contract")
            self.methodology = methodology.enforce(self.sources, config["checks"])
        self.plan, self.facts, self.radar = _evaluate(self.sources, config["nodes"], config["roots"],
                                                      native=native, incremental=incremental)
        if native is not None:
            native.check_readings(self, incremental.reused if incremental is not None else ())
        self.radar["radar_sha256"] = execution.digest([self.radar, self.facts, config])
        self.rows = {r["id"]: r for r in self.radar["claims"]}
        self._bound_claims = {k: (r["root"], r["current"]) for k, r in self.rows.items()}
        self.priors = _priors(self)
        from . import session_proposals
        session_proposals.check_reviewed(self)
        kernel = self.legacy_reader or evaluator.pin(dialect, quantitative=self.quantitative)
        self.doc = {"format": unified.FORMAT,
                    "inputs": {"workflow": None, "paper": None, "bindings": [], "session": config},
                    "sources": {"session": {"reader_sha256": kernel, "reads": len(self.events),
                                            "radar_sha256": self.radar["radar_sha256"]}},
                    "bindings": None, "artifacts": {},
                    "graph_sha256": execution.digest([config["nodes"], config["roots"]])}
        if not self.legacy_reader:
            self.doc["sources"]["session"]["evaluator"] = evaluator.contract(dialect, quantitative=self.quantitative)
        if "links" in config:
            from . import linked_study
            linked_study.connect(self)
        # Check raw editions as well as handles. Projection can produce
        # different compact tables from the very same model output.
        roles = {}
        for event in self.events:
            prior = event.get("evidence_type") == "in_silico_prior"
            for side in study.SIDES:
                raw_pin = getattr(self, "table_context", {}).get(event["handle"], {}).get(side, event[side])
                if roles.setdefault(raw_pin, prior) != prior:
                    raise ValueError("a prior source cannot also be bound as observed evidence")
        raw = json_bytes(self.doc)
        if expected_bytes is not None and raw != expected_bytes:
            raise ValueError("session differs from inputs")
        # The size bound concerns stored fact payloads, not indentation in a
        # pretty-printed report. Avoid formatting the entire graph a second time.
        encoded = json.dumps(self.facts, ensure_ascii=False, allow_nan=False, separators=(",", ":")).encode()
        if len(raw) > study.MAX_SESSION_LOCK or len(encoded) > session.MAX_FACTS:
            raise ValueError("session exceeds replay bounds")
        self.pin = digest(raw)

    def advance(self, root, updates):
        """Carry the previous current observations and exact graph into a fresh session."""
        prior = load(self.path, self.pin)
        if "links" in prior.config:
            raise ValueError("rebind linked workflow outputs with bm lock --plan in a new directory")
        if not isinstance(updates, dict) or not updates or not updates.keys() <= prior.sources.events.keys():
            raise ValueError("provide updates for known table handles")
        with session.Session(prior.config["name"], root=root, public=prior.config["public"]) as owner:
            owner.previous_lock = prior.pin
            owner.checks = prior.config.get("checks", [])
            owner.priors = prior.config.get("priors", {})
            owner.nodes, owner.roots = prior.config["nodes"], prior.config["roots"]
            for item in prior.events:
                handle = item["handle"]
                previous = session._bytes(safe_path(prior.path.parent.resolve(), ".biomount/objects/" + item["current"]))
                if digest(previous) != item["current"]:
                    raise ValueError("previous observation changed")
                meta = {k: v for k, v in item.items()
                        if k not in {"kind", "baseline", "current", "previous", "sha256", "handle"}}
                new = previous
                if handle in updates:
                    update = updates[handle]
                    if (item["kind"] != "table" or not isinstance(update, dict) or "path" not in update
                            or set(update) - {"path", "observed_on", "retracted"}):
                        raise ValueError("provide a table path with optional evidence date and retraction status")
                    new = session._bytes(update["path"])
                    meta.update(observed_on=update.get("observed_on"), retracted=update.get("retracted"))
                owner._append(item["kind"], new, before=previous, **meta)
        return load(owner.lock, owner.receipt["sha256"])

    def leaves(self, name):
        return claim_v3._closure(self.rows[name]["root"], self.plan)

    def public(self):
        if not self._public or not self.config["public"] or not self.rows:
            raise ValueError("public session with explicit claims required")

    def prepared(self, full_graph=False):
        """Two presence bits per claim. Neither a missing bit nor a conflict is a Boolean verdict."""
        self.public()
        if len(self.rows) > claim_v3.MAX_CLAIMS // 2:
            raise ValueError("split a large planning graph into smaller portable receipts")
        graph = {"format": claim_v3.FORMAT, "nodes": {}, "claims": []}
        cells = {s: {} for s in study.SIDES}
        for name, row in self.rows.items():
            for polarity in ("support", "refute"):
                column = polarity + "." + name
                for side in study.SIDES:
                    cells[side][column] = int(getattr(belnap.Truth.of(row[side]), polarity))
                term = {"field": "workflow.cell", "record": unified.RECORD, "key": "session",
                        "row_id": self.config["name"], "column": column, "op": "==", "value": 1}
                ident = column if len(column) <= 96 else polarity + "." + execution.digest(name)
                graph["claims"].append({"id": ident, "root": claim_v3._intern(graph["nodes"], term)})
        graph = claim_v3.parse(json_bytes(graph))
        snaps = {}
        for side, values in cells.items():
            data = {"key": "session", "row": self.config["name"], "cells": values,
                    "table_sha256": self.radar["radar_sha256"], "row_sha256": execution.digest(values)}
            snaps[side] = unified.Projection(None, data, "unspecified", True, self.pin)
        report = {"items": [], "claims": [], "contains_sample_data": False,
                  "drift_id": "sha256:" + execution.digest([self.pin, self.radar["radar_sha256"]])}
        if full_graph or "links" in self.config:
            from .native_graph import proof
            report["discovery"] = proof(self)
        return snaps, report, graph

    def preview_public(self, spec):
        """Inspect exactly what a reviewed projection would release."""
        from .public_projection import preview
        return preview(self, spec)

    def promote_public(self, root, spec, *, expect_promotion):
        """Build a separate public session from a pinned scalar projection."""
        from .public_projection import promote
        return promote(self, root, spec, expect_promotion=expect_promotion)

    def report(self, template, bindings=None):
        """Compile a declarative report from this verified public review."""
        from .living_report import Template
        return Template(template, bindings).render(self)

    def gaps(self, policy=None):
        from . import gap_planner
        return gap_planner.result(load(self.path, self.pin, native=self.native), policy, native=self.native)

    def triage(self, policy=None, *, limit=None, fraction=None, budget=None):
        from . import triage
        return triage.plan(load(self.path, self.pin, native=self.native), policy, native=self.native,
                           limit=limit, fraction=fraction, budget=budget)

    def statement(self):
        return bcr.materialize(*self.prepared(), self.config["date"], engine=bcr.session_engine(self.legacy_reader, quantitative=self.quantitative))[3]

    def envelope(self, name):
        from .evidence_bus import issue
        return issue(self, name)

    def accept(self, envelope, **policy):
        from .evidence_bus import receive
        return receive(self, envelope, **policy)

    def summary(self, trace=False):
        if self.config["public"]:
            return {**self.radar, **({"observations": self.facts, "rules": self.config["nodes"]} if trace else {})}
        return {"redacted": True, "summary": self.radar["summary"], "radar_sha256": self.radar["radar_sha256"]}


def seal(owner):
    raw = unified._read(owner.ledger)
    if raw != b"".join(session.log_line(event) for event in owner.events):
        raise ValueError("ledger changed during capture")
    config = dict(name=owner.name, public=owner.public, date=datetime.now(timezone.utc).date().isoformat(),
                  ledger_sha256=digest(raw), nodes=owner.nodes, roots=owner.roots)
    if owner.checks:
        config["checks"] = owner.checks
    if owner.priors:
        config["priors"] = owner.priors
    if owner.reviewed:
        config["reviewed"] = owner.reviewed
    if hasattr(owner, "links"):
        config["links"] = owner.links
    if hasattr(owner, "previous_lock"):
        config["previous_lock"] = owner.previous_lock
    try:
        review = Review(owner.lock, claims._decode(json_bytes(config)))
    except (KeyError, TypeError, IndexError, csv.Error, AttributeError, RecursionError) as exc:
        raise ValueError("invalid session expression or observation") from exc
    capture._publish(owner.lock, review.doc)
    return {"sha256": review.pin, "reads": len(owner.events), **review.summary()}


def load(path, pin, *, native=None, incremental=None):
    if not isinstance(pin, str) or not re.fullmatch("[0-9a-f]{64}", pin):
        raise ValueError("expected independent session pin")
    try:
        raw = study._v2(path, pin)
        if not raw:
            raise ValueError("expected a unified lock")
        doc = claims._decode(raw)
        review = Review(path, doc["inputs"]["session"], archived_reader=doc["sources"]["session"]["reader_sha256"],
                        native=native, incremental=incremental, expected_bytes=raw)
        return review
    except (OSError, EOFError, TypeError, IndexError, AttributeError, RecursionError, KeyError,
            ValueError, OverflowError, csv.Error) as exc:
        raise ValueError("session differs from pin, inputs or graph") from exc


def execute(command, model, tail):
    import argparse
    options = tail[:tail.index("--")] if "--" in tail else tail
    if command == "verify" and "--grounded" in options:
        at = tail.index("--grounded")
        tail = ["--grounded", *tail[:at], *tail[at + 1:]]
    if command == "publish" and any(s.partition("=")[0] == "--promote-public" for s in options):
        from . import public_projection
        return public_projection.command(model, tail)
    if command == "publish":
        bridge = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
        bridge.add_argument("--full-graph", action="store_true")
        extra, tail = bridge.parse_known_args(tail)
        if not any(s.partition("=")[0] == "--date" for s in tail):
            tail = [*tail, "--date", model.config["date"]]
        return bcr.main(tail, prepared=model.prepared(extra.full_graph),
                        engine=bcr.session_engine(model.legacy_reader, quantitative=model.quantitative))
    if command == "cite" or command == "verify" and tail[:1] == ["--grounded"]:
        from . import grounded
        return grounded.main([command, *(tail if command == "cite" else tail[1:])], compiler=model)
    parser = argparse.ArgumentParser(prog=f"bm {command}", allow_abbrev=False)
    if command == "serve":
        from . import evidence_bus, server
        parser.add_argument("--author", action="store_true", help="expose trusted upstream review tools")
        parser.add_argument("--require-claim", action="append", metavar="ID",
                            help="require this exact claim, repeat to require a complete set")
        parser.add_argument("--also-claim", action="append", nargs=3, metavar=("LOCK", "SHA256", "ID"),
                            help="add a claim from another independently pinned public study")
        parser.add_argument("--require-confirmed", action="store_true",
                            help="require an exact proposal confirmation in this edition")
        parser.add_argument("--expect-statement", help="expected unsigned BCR statement SHA-256")
        parser.add_argument("--max-evidence-age-days", type=int, default=30)
        parser.add_argument("--on-failure", choices=("block", "downgrade"), default="block")
        args = parser.parse_args(tail)
        if args.max_evidence_age_days < 0:
            parser.error("expected a nonnegative age limit")
        if args.also_claim and not args.require_claim:
            parser.error("declare a primary --require-claim before adding another study")
        if args.author and any((args.require_claim, args.also_claim, args.expect_statement, args.require_confirmed)):
            parser.error("claim restrictions belong on the receiving server")
        server.serve_stdio(snapshot=evidence_bus.Channel(model, **vars(args)))
        return 0
    if command in ("watch", "trace"):
        parser.add_argument("--radar", action="store_true")
        if command == "watch":
            parser.add_argument("--html", type=Path, help="write the public discovery review to a new file")
        options = parser.parse_args(tail)
        if command == "watch" and options.html:
            from . import prose_page, radar_page
            prose_page.write(options.html, radar_page.render(model))
        summary = model.summary(trace=command == "trace")
        if command == "trace" and "links" in model.config and model.config["public"]:
            summary.update({k: model.doc[k] for k in ("sources", "artifacts", "bindings", "graph_sha256")})
        print(json.dumps(summary))
        return 0
    if command == "claim":
        parser.add_argument("--out", type=Path, required=True)
    else:
        parser.add_argument("--verify", type=Path, required=True)
    args = parser.parse_args(tail)
    summary = model.summary(trace=True)
    claims.publish({"radar.json": json_bytes(summary)}, getattr(args, "out", None), getattr(args, "verify", None))
    print(json.dumps(model.summary()))
    return 0
