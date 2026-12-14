"""Compile plain text from fully cited fields of a replayed public comparison."""

import argparse
from html import escape
import json
from pathlib import Path
import re
import sys
import unicodedata

from . import claim_dsl, claim_signing, claims, drift, execution, policy
from .local.pubmed import pmid
from .projects import json_bytes
from .snapshots import Snapshot, digest, safe_path
from .workspace import SIDES, Workspace

LIMIT = 65536
SLOT = re.compile(r"\{\{bio:(?:pmid:(?P<pmid>[1-9][0-9]{0,8})|"
                  r"(?P<claim>[a-zA-Z0-9][a-zA-Z0-9_.-]{0,95}):(?:status|"
                  r"(?P<index>[1-9][0-9]{0,5})\.(?P<part>baseline|current|entity|field|record)"
                  r"(?:\|(?P<fmt>f2|sci2))?))\}\}")
NOTICE = "Only the inserted fields were checked. The surrounding prose and scientific interpretation require review."
ANCHORED_NOTICE = ("Machine-checked measurements against declared predicates. "
                   "A failed predicate is a valid result. No human endorsement is recorded.")
ANCHOR = re.compile(r"\{\{bio:(?P<claim>[a-zA-Z0-9][a-zA-Z0-9_.-]{0,95})#(?P<index>[1-9][0-9]{0,5}):"
                    r"(?P<field>[a-zA-Z][a-zA-Z0-9_.]{0,63}):(?:(?P<part>baseline|current)"
                    r"(?:\|(?P<fmt>f2|sci2))?|pmid:(?P<pmid>[1-9][0-9]{0,8}))\}\}")
V2 = "biomount.report.v2"
SEPARATOR = re.compile(r"(?:[ \t\n]|\r\n)*")


class Refusal(ValueError):
    def __init__(self, code, offset=0, **details):
        super().__init__(code)
        self.issue = {"code": code, "offset": offset, "unit": "unicode_codepoint", **details}


def _literal(text, offset):
    for i, char in enumerate(text, offset):
        if char in "{}":
            raise Refusal("invalid_slot", i)
        if char.isnumeric() or char in "%％‰‱":
            raise Refusal("unbound_number_or_id", i)
        if char == "\r" and text[i - offset + 1:i - offset + 2] != "\n":
            raise Refusal("control_character", i)
        if char not in "\t\n\r" and not char.isprintable():
            raise Refusal("control_character", i)
    if re.search(r"\b(?:PMID|VCV|ENST|ga4gh:VA)\b", text, re.I):
        raise Refusal("unbound_identifier", offset)


def _value(term, part, fmt, offset):
    if part in ("field", "record"):
        value = term[part]
    elif part == "entity":
        if "variation_id" in term:
            value = f'VCV{term["variation_id"]:09d}'
        elif "feature_id" in term:
            value = term["feature_id"]
        elif "vrs_id" in term:
            value = term["vrs_id"]
        else:
            raise Refusal("no_entity_id", offset)
    else:
        value = term[part]["actual"]
    if not fmt:
        return str(value)
    if type(value) not in (int, float):
        raise Refusal("format_requires_number", offset)
    rendered = format(value, ".2f" if fmt == "f2" else ".2e")
    if value != 0 and float(rendered) == 0:
        raise Refusal("rounding_to_zero", offset)
    if claims.OPS[term["op"]](float(rendered), term["value"]) != term[part]["pass"]:
        raise Refusal("rounding_changes_predicate", offset)
    return rendered


def _paper_index(snapshot):
    references = {}
    for path in snapshot.manifest["evidence"]:
        if not path.startswith(("paper/", "literature/")):
            continue
        record = json.loads(snapshot.read(path)[1])
        for i, row in enumerate(record.get("papers") or ()):
            if not row.get("pmid"):
                continue
            ident = pmid(row["pmid"])
            references.setdefault(ident, []).append((path, f"/papers/{i}", row))
    return references


def _cite_paper(ident, entries, reads, offset, claim=None):
    # Never select one convenient version from a disagreement between sources.
    if any(row.get("is_retracted") is True for _, _, row in entries):
        raise Refusal("retracted_paper", offset)
    if len(entries) != 1 or entries[0][2].get("is_retracted") is not False:
        raise Refusal("unknown_or_ambiguous_paper", offset)
    path, pointer, row = entries[0]
    accepted, receipt = reads.measure(path, pointer, claim or "PMID" + ident)
    if accepted != row:
        raise Refusal("paper_changed", offset)
    return receipt


def _page(rendered, bindings, rows, files, evaluation, notice=NOTICE):
    """Escape all prose and source values. This page never asserts signature validity."""
    summary = evaluation["summary"]
    body = ["""<!doctype html><html lang="en"><meta charset="utf-8">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Biomount | Evidence review</title>
<style>
body{margin:3rem auto;padding:0 5%;max-width:64rem;font:1rem/1.55 system-ui;color:#142a38}
small,summary{color:#12685c} summary{cursor:pointer;font-weight:600}
pre,code{overflow-wrap:anywhere;white-space:pre-wrap;font-size:.95em}
pre{padding:1rem;background:#edf4f4;border-left:4px solid #12685c}
.counts{display:flex;flex-wrap:wrap;gap:1rem 2rem;padding:.8rem 0;border-block:1px solid #d0dddc}
.counts b{font-size:1.5rem;color:#12685c} .counts b.warn{color:#90360a}
details{padding:.8rem 0;border-bottom:1px solid #d0dddc} b{font-weight:600}
</style><small>BIOMOUNT / OFFLINE REVIEW</small><h1>Evidence report</h1>""",
            f'<div class="counts"><span><b>{len(rows)}</b> rules cited</span>'
            f'<span><b>{summary["still_holds"]}</b> still hold</span>'
            f'<span><b class="warn">{summary["now_false"]}</b> now false</span>'
            f'<span><b>{summary["baseline_false"]}</b> false at baseline</span></div>',
            f"<p>{notice}</p><pre>{escape(rendered)}</pre><h2>Source checks</h2>"]
    seen = set()
    provenance = {s: json.loads(files[s + ".reads.json"])["reads"] for s in SIDES}
    for binding in bindings:
        key = binding.get("claim"), binding.get("paper")
        if key in seen:
            continue
        seen.add(key)
        if "paper" in binding:
            body.append(f'<p>PMID {binding["paper"]} · Neither archived record has a retraction flag set.</p>')
            continue
        row = rows[binding["claim"]]
        body.append(f'<details><summary>{escape(row["id"])} · {row["status"]}</summary>')
        for i, term in enumerate(row["premises"], 1):
            spec = {k: v for k, v in term.items() if k not in (*SIDES, "drift_item")}
            body.append(f'<p><b>{i}. {escape(term["field"])}</b></p><code>{escape(json.dumps(spec, sort_keys=True))}</code>')
            for side in SIDES:
                leaf = term[side]
                selection = provenance[side][leaf["receipt"]]["selection"]
                locator = {k: selection[k] for k in ("path", "pointer", "selector", "family_size") if k in selection}
                body.append(f'<p>{side.title()} · <b>{escape(str(leaf["actual"]))}</b> · '
                            f'{"met" if leaf["pass"] else "failed"}<br><code>{escape(json.dumps(locator, sort_keys=True))}'
                            f'<br>Receipt {leaf["receipt"]}</code></p>')
        body.append("</details>")
    for side in SIDES:
        body.append(f'<p>{side.title()} snapshot <code>{evaluation["snapshots"][side]}</code></p>')
    body.append(f'<p>Evaluation <code>{evaluation["evaluation_id"]}</code></p>'
                "<p>Use the CLI with the original snapshots to replay the evidence and check any signature.</p></html>")
    return "".join(body).encode()


def _anchored_slots(text, rules, assembly):
    """Only declarations separated by whitespace are valid in this dialect."""
    tokens = []
    pos = 0
    while pos < len(text):
        end = SEPARATOR.match(text, pos).end()
        whitespace = end - pos
        pos = end
        if pos == len(text):
            break
        token = ANCHOR.match(text, pos)
        if token is None:
            if text.startswith("{{", pos):
                raise Refusal("invalid_anchor", pos, expected="claim#premise:field:side")
            _literal(text[pos:].partition("{{")[0], pos)
            raise Refusal("free_prose", pos, repair="use_only_typed_slots")
        if tokens and not whitespace:
            raise Refusal("ambiguous_slot_boundary", pos)
        if len(tokens) >= 512:
            raise Refusal("too_many_slots", pos)
        name, number = token["claim"], int(token["index"])
        if name not in rules:
            raise Refusal("unknown_claim", pos)
        terms = rules[name]["all"]
        if number > len(terms):
            raise Refusal("unknown_premise", pos)
        term = terms[number - 1]
        if term["field"] != token["field"]:
            raise Refusal("field_mismatch", pos, expected=term["field"], premise=number)
        for condition in terms:
            path = condition["record"]
            if path.startswith("sha256:"):
                raise Refusal("masked_record", pos)
            if path.startswith("variant/") and path.split("/")[1] != assembly:
                raise Refusal("assembly_mismatch", pos, expected=assembly)
        tokens.append(token)
        pos = token.end()
    if not tokens:
        raise Refusal("no_slots")
    return tokens


def _evidence(batch, claim, keys, snapshot_id, offset):
    """Copy the precise verified locators, never promote uncited or partial observations."""
    evidence = []
    for key in keys:
        entry = batch["reads"].get(key)
        if (not entry or batch["snapshot_id"] != snapshot_id or key not in batch["citations"].get(claim, [])
                or not entry["delivered"]):
            raise Refusal("incomplete_citation", offset)
        desc = entry["selection"]
        if (desc["byte_range"] != [0, desc["selection_size"]] or
                (not desc.get("pointer") and not desc.get("selector"))):
            raise Refusal("incomplete_citation", offset)
        fields = ("path", "assembly", "pointer", "selector", "table", "table_sha256", "family_sha256",
                  "family_size", "row_sha256", "record_sha256", "payload_sha256", "selection_size")
        evidence.append({"snapshot_id": snapshot_id, "receipt": key,
                         **{k: desc[k] for k in fields if k in desc}})
    return evidence


def _check_frequency(term, snapshot, selection, offset):
    """A callable non-observation and an unknown site are both outside numeric AF."""
    data = json.loads(snapshot.read(selection["path"])[1])["population_frequency"]
    for key in ("reference_assembly", "reference_genome"):
        if data.get(key) and data[key] != snapshot.manifest["assembly"]:
            raise Refusal("assembly_mismatch", offset)
    stratum = term["stratum"]
    coverage = (data.get("coverage") or {}).get(stratum)
    if coverage != "observed" and not (stratum == "joint" and (coverage or "").startswith("reported_in_")):
        raise Refusal("frequency_unknown", offset, reason="no_measured_frequency")
    if reason := claims._frequency_guard(data, term):
        raise Refusal("frequency_unknown", offset, reason=reason)


class ReportCompiler:
    """Hold fixed inputs and issue proofs only for rules cited by the template."""

    def __init__(self, rules, *, baseline=None, current=None, workspace=None):
        if workspace is not None:
            if not isinstance(workspace, Workspace) or baseline is not None or current is not None:
                raise Refusal("expected_comparison_workspace")
            comparison = workspace.verify(replay=True)
            snapshots = workspace.snapshots
        else:
            if baseline is None or current is None:
                raise Refusal("expected_baseline_and_current")
            snapshots = {"baseline": Snapshot(baseline), "current": Snapshot(current)}
            if snapshots["baseline"].manifest["assembly"] != snapshots["current"].manifest["assembly"]:
                raise Refusal("assembly_mismatch")
            comparison = drift.compare(**snapshots)
        self.snapshots = snapshots
        if len({s.manifest["assembly"] for s in snapshots.values()}) != 1:
            raise Refusal("assembly_mismatch")
        raw = Path(rules).read_bytes()
        spec = (claim_dsl.compile_rules(raw.decode("utf-8-sig"), snapshots["baseline"].root)
                if Path(rules).suffix == ".claim" else claims.parse(raw))
        for snapshot in snapshots.values():
            project = json.loads(snapshot.read("project.json")[1])
            if (snapshot.contains_sample_data or project.get("privacy", "open") not in ("open", "offline")
                    or snapshot.manifest.get("execution", {}).get("mode") == "private"):
                raise Refusal("private_comparison")
        self.comparison = comparison
        self.rules = {rule["id"]: rule for rule in spec["claims"]}
        self.refs = {side: _paper_index(snap) for side, snap in snapshots.items()}

    def table(self):
        """Use a canonical layout when no user-authored interpretation is wanted."""
        lines = ["Source | Field | Baseline | Current | Rule status\n"]
        for name, rule in self.rules.items():
            prefix = "{{bio:" + name + ":"
            for i, term in enumerate(rule["all"], 1):
                source = "entity" if {"variation_id", "vrs_id", "feature_id"} & term.keys() else "record"
                slots = [prefix + str(i) + "." + part + "}}" for part in (source, "field", *SIDES)]
                lines.append(" | ".join(slots + [prefix + "status}}"]) + "\n")
        return "".join(lines)

    def anchored_table(self):
        """Full operator-selected scope, including both sides of every predicate."""
        return "".join("{{bio:" + name + "#" + str(i) + ":" + term["field"] + ":" + side + "}}\n"
                       for name, rule in self.rules.items() for i, term in enumerate(rule["all"], 1)
                       for side in SIDES)

    def _anchored(self, text, signer):
        assembly = self.snapshots["baseline"].manifest["assembly"]
        tokens = _anchored_slots(text, self.rules, assembly)
        selected = {token["claim"] for token in tokens}
        spec = {"format": claims.FORMAT, "claims": [rule for name, rule in self.rules.items() if name in selected]}
        try:
            _, files = claims.evaluate(self.snapshots, self.comparison, spec)
        except ValueError as exc:
            if str(exc) == "inconsistent BH adjustment in tested family":
                raise Refusal("inconsistent_bh_family", repair="recheck_frozen_family") from None
            raise
        evaluation = json.loads(files["claims.json"])
        if evaluation["redacted"] or evaluation["contains_sample_data"]:
            raise Refusal("private_comparison")
        rows = {row["id"]: row for row in evaluation["claims"]}
        batches = {s: json.loads(files[s + ".reads.json"]) for s in SIDES}
        papers = {s: claims._Reads(self.snapshots[s], False) for s in SIDES}
        bindings, lines = [], []
        for token in tokens:
            name, i, pos = token["claim"], int(token["index"]), token.start()
            row = rows[name]
            if row["status"] == "undetermined":
                gap = row["unresolved_premises"][0]
                unresolved = row["premises"][gap - 1]
                code = "frequency_unknown" if unresolved["field"] == claims.AF else "incomplete_citation"
                raise Refusal(code, pos, premise=gap, reason=unresolved["reason"])
            premise = row["premises"][i - 1]
            predicate = self.rules[name]["all"][i - 1]
            keys = {s: sorted(claims.receipt_keys(premise[s])) for s in SIDES}
            proof = {s: _evidence(batches[s], name, keys[s], snapshot.id, pos)
                     for s, snapshot in self.snapshots.items()}
            if predicate["field"] == claims.AF:
                for s, snapshot in self.snapshots.items():
                    _check_frequency(predicate, snapshot, proof[s][0], pos)
            subject = {"claim_id": name, "premise": i, "predicate": predicate, "assembly": assembly,
                       "status": row["status"]}
            if token["pmid"]:
                ident = token["pmid"]
                citations = {s: _cite_paper(ident, self.refs[s].get(ident, []), papers[s], pos, name) for s in SIDES}
                subject.update(paper=ident, rendered="PMID:" + ident)
                extra = {"paper_receipts": citations}
            else:
                side = token["part"]
                value = _value(premise, side, token["fmt"], pos)
                subject.update(side=side, rendered=value, passed=premise[side]["pass"])
                extra = {"actual": premise[side]["actual"], "format": token["fmt"] or "raw"}
            lines.append(json.dumps(subject, ensure_ascii=True, allow_nan=False, sort_keys=True))
            bindings.append({**subject, **extra, "claim": name, "field": predicate["field"], "slot": token[0],
                             "offset": pos, "receipts": keys, "evidence": proof,
                             "predicate_sha256": execution.digest(predicate)})
        for side, reads in papers.items():
            if reads.batch["reads"]:
                raw = reads.finish({name: set(keys) for name, keys in reads.batch["citations"].items()})
                files[side + ".papers.json"] = raw
                batch = json.loads(raw)
                for binding in bindings:
                    if "paper_receipts" in binding:
                        key = binding["paper_receipts"][side]
                        binding.setdefault("paper_evidence", {})[side] = _evidence(
                            batch, binding["claim"], [key], self.snapshots[side].id, binding["offset"])
        rendered = "\n".join(lines) + "\n"
        files.update({"template.txt": text.encode(), "report.txt": rendered.encode(),
                      "report.html": _page(rendered, bindings, rows, files, evaluation, ANCHORED_NOTICE)})
        info = {"format": V2, "scope": "machine_grounded_fields", "machine_grounded": True, "human_endorsed": False,
                "evaluation_id": evaluation["evaluation_id"], "snapshots": evaluation["snapshots"],
                "signer": signer, "bindings": bindings, "files": {name: digest(data) for name, data in files.items()}}
        info["report_id"] = execution.digest(info)
        files["proof.json"] = json_bytes(info)
        return info, files

    def render(self, text, *, signer=None, anchored=False):
        if not isinstance(text, str) or len(text.encode()) > LIMIT:
            raise Refusal("invalid_template_size")
        if anchored or ANCHOR.search(text):
            return self._anchored(text, signer)
        tokens = list(SLOT.finditer(text))
        if len(tokens) > 512:
            raise Refusal("too_many_slots", tokens[512].start())
        selected = {m["claim"] for m in tokens if m["claim"] in self.rules}
        if any(t["record"].startswith("sha256:") for name in selected for t in self.rules[name]["all"]):
            raise Refusal("masked_record")
        rows, files = {}, {}
        if selected:
            spec = {"format": claims.FORMAT, "claims": [r for name, r in self.rules.items() if name in selected]}
            summary, files = claims.evaluate(self.snapshots, self.comparison, spec)
            evaluation = json.loads(files["claims.json"])
            if evaluation["redacted"] or evaluation["contains_sample_data"]:
                raise Refusal("private_comparison")
            rows = {row["id"]: row for row in evaluation["claims"]}
        reads = {s: claims._Reads(self.snapshots[s], False) for s in SIDES}
        parts, bindings, end = [], [], 0
        for token in tokens:
            offset = token.start()
            _literal(text[end:offset], end)
            parts.append(text[end:offset])
            previous = unicodedata.normalize("NFKC", parts[-1].rstrip()[-1:])
            if (end == offset and bindings or
                    previous in {"+", "-", "−", "±"} or offset and text[offset - 1] in "._" or
                    offset and text[offset - 1].isascii() and text[offset - 1].isalnum() or
                    token.end() < len(text) and (text[token.end()] == "_" or
                    text[token.end()].isascii() and text[token.end()].isalnum())):
                raise Refusal("ambiguous_slot_boundary", offset)
            if token["pmid"]:
                ident = token["pmid"]
                citations = {s: _cite_paper(ident, self.refs[s].get(ident, []), reads[s], offset) for s in SIDES}
                value = "PMID:" + ident
                binding = {"paper": ident, "receipts": citations}
            else:
                row = rows.get(token["claim"])
                if not row:
                    raise Refusal("unknown_claim", offset)
                if row["status"] == "undetermined":
                    raise Refusal("incomplete_citation", offset)
                binding = {"claim": row["id"], "status": row["status"]}
                value = row["status"]
                if token["index"]:
                    index = int(token["index"]) - 1
                    if index >= len(row["premises"]):
                        raise Refusal("unknown_premise", offset)
                    term = row["premises"][index]
                    value = _value(term, token["part"], token["fmt"], offset)
                    binding.update(premise=index + 1, field=term["field"],
                                   receipts={s: sorted(claims.receipt_keys(term[s])) for s in SIDES})
            end = token.end()
            bindings.append({**binding, "slot": token[0], "offset": offset, "rendered": value})
            parts.append(value)
        _literal(text[end:], end)
        if not bindings:
            raise Refusal("no_slots")
        if not selected:
            raise Refusal("no_claim_slots")
        rendered = "".join(parts) + text[end:]
        files.update({"template.txt": text.encode(), "report.txt": rendered.encode()})
        for s in SIDES:
            if reads[s].batch["reads"]:
                files[s + ".papers.json"] = reads[s].finish(
                    {name: set(keys) for name, keys in reads[s].batch["citations"].items()})
        files["report.html"] = _page(rendered, bindings, rows, files, evaluation)
        info = {"format": "biomount.report.v1", "evaluation_id": summary["evaluation_id"],
                "snapshots": {s: snap.id for s, snap in self.snapshots.items()},
                "scope": "machine_grounded_slots_only", "signer": signer, "bindings": bindings,
                "files": {name: digest(data) for name, data in files.items()}}
        info["report_id"] = execution.digest(info)
        files["proof.json"] = json_bytes(info)
        return info, files

    @staticmethod
    def tool_schema():
        return {"name": "verify_report", "description": "Use anchored=true and {{bio:CLAIM#1:gnomad.af:current|sci2}} "
                "to require typed slots only. Legacy {{bio:CLAIM:1.current}} checks inserted fields only.",
                "inputSchema": {"type": "object", "properties": {"template": {"type": "string", "maxLength": LIMIT},
                                                                "anchored": {"type": "boolean"}},
                                "required": ["template"], "additionalProperties": False},
                "annotations": {"readOnlyHint": True, "openWorldHint": False}}

    def call(self, args):
        try:
            if (not isinstance(args, dict) or set(args) - {"template", "anchored"} or "template" not in args
                    or type(args.get("anchored", False)) is not bool):
                raise Refusal("expected_template_only")
            info, files = self.render(args["template"], anchored=args.get("anchored", False))
            result = {"report_id": info["report_id"], "evaluation_id": info["evaluation_id"],
                      "text": files["report.txt"].decode(), "scope": info["scope"],
                      "notice": ANCHORED_NOTICE if info["format"] == V2 else NOTICE}
            return {"content": [{"type": "text", "text": json.dumps(result)}], "structuredContent": result}
        except Refusal as exc:
            issue = exc.issue
        except (ValueError, OSError, KeyError, TypeError):
            issue = {"code": "evidence_unavailable"}
        return {"isError": True, "content": [{"type": "text", "text": json.dumps(issue)}]}


def _run(args):
    if bool(args.baseline) != bool(args.current):
        raise Refusal("expected_baseline_and_current")
    if ((args.identity is not None) != bool(args.key or args.allowed_signers) or
            args.key and not args.out or args.allowed_signers and not args.verify):
        raise Refusal("expected_signing_or_verification_credentials")
    if args.verify and args.allowed_signers:
        root = args.verify.resolve()
        if root in args.allowed_signers.resolve().parents:
            raise Refusal("trust_root_inside_report")
    if args.anchored and args.table:
        raise Refusal("conflicting_layouts")
    if not (args.table or args.template or args.verify or args.anchored):
        raise Refusal("template_or_table_required")
    compiler = ReportCompiler(args.rules, baseline=args.baseline, current=args.current,
                              workspace=Workspace(args.workspace) if args.workspace else None)
    if args.table:
        text = compiler.table()
    elif args.anchored and not args.template:
        text = compiler.anchored_table()
    else:
        path = args.template or safe_path(args.verify.resolve(), "template.txt")
        if not path.is_file():
            raise Refusal("expected_regular_template")
        with path.open("rb") as source:
            text = source.read(LIMIT + 1).decode("utf-8")
    info, files = compiler.render(text, signer=args.identity, anchored=args.anchored)
    if args.expect is not None and args.expect != info["report_id"]:
        raise Refusal("unexpected_report_id")
    if args.key:
        files["proof.sig"] = claim_signing.sign("report", files["proof.json"], args.identity, args.key)
    if args.allowed_signers:
        signature = safe_path(root, "proof.sig")
        if not signature.is_file():
            raise Refusal("expected_regular_signature")
        with signature.open("rb") as stream:
            files["proof.sig"] = stream.read(65537)
        claim_signing.verify("report", files["proof.json"], args.identity, args.allowed_signers, files["proof.sig"])
    claims.publish(files, args.out, args.verify)
    print(json.dumps({"report_id": info["report_id"], "slots": len(info["bindings"]), "scope": info["scope"],
                      "signature": "verified" if args.allowed_signers else "created" if args.key else "unsigned"}))
    return 0


def command(argv):
    parser = argparse.ArgumentParser(prog="bm verify report", allow_abbrev=False, description=__doc__)
    sources = parser.add_mutually_exclusive_group(required=True)
    sources.add_argument("--workspace", type=Path)
    sources.add_argument("--baseline", type=Path)
    parser.add_argument("--current", type=Path)
    parser.add_argument("--rules", type=Path, required=True, help="claim.v2 JSON or UTF-8 .claim source")
    parser.add_argument("--anchored", action="store_true", help="require typed fields only, defaulting to all predicates")
    layout = parser.add_mutually_exclusive_group()
    layout.add_argument("--template", type=Path, help="plain UTF-8 text with explicit claim slots")
    layout.add_argument("--table", action="store_true", help="require the fixed layout for all declared premises")
    targets = parser.add_mutually_exclusive_group(required=True)
    targets.add_argument("--out", type=Path, help="new private output directory")
    targets.add_argument("--verify", type=Path, help="recompute and compare every file")
    parser.add_argument("--expect", help="independently pinned report ID")
    parser.add_argument("--identity", help="artifact signer principal")
    keys = parser.add_mutually_exclusive_group()
    keys.add_argument("--key", type=Path, help="sign the proof on creation")
    keys.add_argument("--allowed-signers", type=Path, help="require a trusted OpenSSH signature during replay")
    args = parser.parse_args(argv)
    try:
        with policy.mount("offline"):
            return _run(args)
    except Refusal as exc:
        error = exc.issue
    except (OSError, ValueError, TypeError, KeyError, OverflowError, IndexError, AttributeError, RecursionError):
        error = {"code": "invalid_evidence_or_artifact"}
    print(json.dumps({"error": error}), file=sys.stderr)
    return 2
