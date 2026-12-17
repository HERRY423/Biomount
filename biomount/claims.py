"""Evaluate a closed set of typed research predicates on two verified, frozen snapshots."""

import argparse
from collections import Counter, defaultdict
from contextvars import ContextVar
import json
import math
import operator
from pathlib import Path
import re
import tempfile

from . import advisory_store, drift, execution, observations, policy, review, row_evidence
from .clinvar_variants import CLASSES
from .discovery import at
from .projects import GENE_KEY, json_bytes
from .readset import ReadSet, claim_id
from .recheck import _atomic, _safe_output
from .snapshots import Snapshot, digest, safe_path
from .workspace import SIDES, Workspace

FORMAT = "biomount.claim.v2"
FILES = ("claims.json", "baseline.reads.json", "current.reads.json", "review.tsv")
GRAPH_FILES = (*FILES[:-1], "dependencies.json")
STATUSES = ("still_holds", "now_false", "undetermined", "baseline_false")
OPS = {"==": operator.eq, "!=": operator.ne, ">": operator.gt, ">=": operator.ge,
       "<": operator.lt, "<=": operator.le, "in": lambda actual, expected: actual in expected}
CLASS = "clinvar.classification"
AF = "gnomad.af"
POPMAX = "gnomad.popmax"
TEMPLATES = {"PM2": "<", "BA1": ">=", "BS1": ">="}
UNAVAILABLE = {"criterion.PS4": "missing_case_control_evidence",
               "criterion.PP3": "missing_calibrated_predictor_evidence",
               POPMAX: "missing_population_maximum"}
RNA = "rna.differential"
RNA_COLUMNS = {RNA + ".q": "q_value", RNA + ".log2fc": "log2_fold_change",
               RNA + ".delta_log2_cpm": "delta_log2_cpm"}
RNA_PATH = re.compile(r"transcriptome/[a-z0-9][a-z0-9-]{0,95}/record\.json")
RECORD = re.compile(rf"(?:gene/{GENE_KEY}/record\.json|"
                    r"variant/GRCh3[78]/[A-Za-z0-9_.-]+/annotation\.json|sha256:[a-f0-9]{64})")
VALID = {
    CLASS: lambda x: isinstance(x, str) and x in (*CLASSES.values(), "conflicting"),
    "clinvar.review_status": lambda x: type(x) is int and 0 <= x <= 4,
    "clinvar.submitters": lambda x: type(x) is int and x >= 0,
    AF: lambda x: type(x) in (int, float) and 0 <= x <= 1,
    RNA + ".q": lambda x: type(x) in (int, float) and 0 <= x <= 1,
    RNA + ".log2fc": lambda x: (type(x) is float and math.isfinite(x)) or (type(x) is int and abs(x) <= 2**53),
}
VALID[RNA + ".delta_log2_cpm"] = VALID[RNA + ".log2fc"]
VALID[POPMAX] = VALID[AF]


def _unique(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("duplicate JSON key in claim rules")
    return obj


def parse_float(token):
    # A tiny nonzero threshold must not silently become an equality to zero.
    value = float(token)
    if not math.isfinite(value) or (value == 0 and re.search("[1-9]", token.lower().partition("e")[0])):
        raise ValueError("claim number outside the finite floating-point range")
    return value


def _validate(term):
    if not isinstance(term, dict) or not isinstance(term.get("field"), str):
        raise ValueError("expected a field comparison")
    field, op, path = term["field"], term.get("op"), term.get("record")
    if (not isinstance(path, str) or not (RNA_PATH if field in RNA_COLUMNS else RECORD).fullmatch(path)
            or {".", ".."}.intersection(path.split("/"))):
        raise ValueError("invalid record for claim predicate")
    if field in ("criterion.PS4", "criterion.PP3"):
        if set(term) != {"field", "record"}:
            raise ValueError("unsupported evidence type cannot be evaluated")
        return
    if field not in VALID or not isinstance(op, str) or op not in OPS or "value" not in term:
        raise ValueError("invalid field or operator")
    keys = {"field", "record", "op", "value"}
    if field in RNA_COLUMNS:
        keys.update(("engine", "feature_id", "cell_type"))
        if (term.get("engine") not in ("permutation", "DESeq2", "edgeR")
                or not all(isinstance(term.get(k), str) and term[k].isprintable() and 0 < len(term[k]) <= 200
                           for k in ("feature_id", "cell_type"))):
            raise ValueError("RNA requires an explicit engine, cell_type and feature_id")
    elif field in (AF, POPMAX):
        if field == AF:
            keys.add("stratum")
            if term.get("stratum") not in ("exome", "genome", "joint"):
                raise ValueError("gnomad.af requires an explicit comparable stratum")
        if "vrs_id" in term:
            keys.add("vrs_id")
            if not isinstance(term["vrs_id"], str) or not re.fullmatch(r"ga4gh:VA\.[A-Za-z0-9_-]{32}", term["vrs_id"]):
                raise ValueError("invalid VRS allele ID")
        if "template" in term:
            keys.update(("template", "dataset", "min_an"))
            if (field != AF or not isinstance(term["template"], str) or TEMPLATES.get(term["template"]) != op
                    or type(term.get("min_an")) is not int or term["min_an"] < 1
                    or not isinstance(term.get("dataset"), str)
                    or not re.fullmatch(r"gnomad_[a-z0-9_]+", term["dataset"])
                    or not VALID[AF](term["value"]) or not 0 < term["value"] < 1):
                raise ValueError("invalid frequency template, dataset, minimum AN or threshold")
    else:
        keys.add("variation_id")
        if type(term.get("variation_id")) is not int or term["variation_id"] <= 0:
            raise ValueError("ClinVar requires a positive integer variation_id")
        if field == CLASS and op not in ("==", "!=", "in"):
            raise ValueError("classification codes are unordered")
    if set(term) != keys:
        raise ValueError("invalid observation selector")
    targets = term["value"] if op == "in" else [term["value"]]
    if not isinstance(targets, list) or not targets or not all(VALID[field](x) for x in targets):
        raise ValueError("invalid comparison value or empty membership list")


def _invalid_number(_):
    raise ValueError("non-finite number in claim rules")


def _decode(raw):
    try:
        return json.loads(raw, object_pairs_hook=_unique, parse_float=parse_float, parse_constant=_invalid_number)
    except RecursionError as exc:
        raise ValueError("excessive rules nesting") from exc


def parse(raw):
    return _validated(_decode(raw))


def read_rules(raw):
    """Read either validated rule schema without losing graph operators."""
    from . import claim_v3
    spec = _decode(raw)
    if isinstance(spec, dict) and spec.get("format") == claim_v3.FORMAT:
        if len(raw) > claim_v3.MAX_BYTES:
            raise ValueError("claim graph exceeds 4 MiB")
        claim_v3._plan(spec)
        return spec
    return _validated(spec)


# Keep the operator's study pins through the CLI's independent evidence readers.
# A subsequent open must agree with the verified lock before it can emit a result.
study_pins = ContextVar("study_pins", default=None)


def public_snapshot(snapshot, *, legacy=False):
    # Early public fixtures predate the execution block. Only old replay paths
    # may use their project settings alone. Export and study locks require both.
    mode = snapshot.manifest.get("execution", {"mode": "offline"} if legacy else {})
    project = json.loads(snapshot.read("project.json")[1])
    return (not snapshot.contains_sample_data and isinstance(mode, dict)
            and mode.get("mode") in ("open", "offline")
            and project.get("privacy", "open") in ("open", "offline"))


class OversizedRules(ValueError):
    """The rule file exceeded the shared byte limit before parsing."""


def load_rules(path, baseline, *, legacy=False):
    """Compile text or import JSON to a graph. Preserve flat JSON for historical readers only."""
    from . import claim_v3

    path = Path(path)
    with path.open("rb") as stream:
        raw = stream.read(claim_v3.MAX_BYTES + 1)
    return decode_source(raw, path.suffix, baseline, legacy=legacy)


def decode_source(raw, suffix, baseline, *, legacy=False):
    from . import claim_v3
    if len(raw) > claim_v3.MAX_BYTES:
        raise OversizedRules("oversized rules")
    pins = study_pins.get()
    if pins and (suffix != ".claim" or digest(raw) != pins["source_sha256"]):
        raise ValueError("rule source changed after locking")
    if suffix == ".claim":
        from . import claim_dsl
        return claim_dsl.compile_rules(raw.decode("utf-8-sig"), baseline)
    spec = read_rules(raw)
    if not legacy and spec["format"] == FORMAT:
        return claim_v3._migrate(spec)
    return spec


def predicates(spec):
    """Ordered dependencies for presentation and invalidation only, never for inferring truth."""
    from . import claim_v3
    if spec["format"] == FORMAT:
        return {r["id"]: r["all"] for r in spec["claims"]}
    plan = claim_v3._plan(spec)
    result, count = {}, 0
    for r in spec["claims"]:
        leaves = claim_v3._closure(r["root"], plan)
        count += len(leaves)
        if count > 250000:
            raise ValueError("too many expanded claim premises")
        result[r["id"]] = [spec["nodes"][key] for key in leaves]
    return result


def _validated(spec):
    if (not isinstance(spec, dict) or set(spec) != {"format", "claims"} or spec["format"] != FORMAT
            or not isinstance(spec["claims"], list) or not spec["claims"]):
        raise ValueError(f"expected {FORMAT} with a nonempty claims array")
    ids = set()
    for claim in spec["claims"]:
        if (not isinstance(claim, dict) or set(claim) != {"id", "all"} or claim_id(claim["id"]) in ids
                or not isinstance(claim["all"], list) or not claim["all"]):
            raise ValueError("expected a unique claim id and a nonempty all array")
        ids.add(claim["id"])
        for term in claim["all"]:
            _validate(term)
    return spec


class _Reads(ReadSet):
    """One unpublished batch. Check every delivery and citation before publishing any results."""

    def __init__(self, snapshot, private):
        super().__init__(snapshot, None, private=private)
        self.batch = self.empty()

    def edit(self, change):
        # The in-memory batch has one consumer and is verified once at the end.
        change(self.batch)

    def measure(self, path, pointer, claim, **selection):
        values = []

        def accept(block):
            values.append(json.loads(block))
            return len(block)

        key = self.deliver(path, accept, pointer=pointer, **selection)
        if len(values) != 1:
            raise ValueError("claim requires one fully delivered field")
        cites = self.batch["citations"].setdefault(claim, [])
        if key not in cites:
            cites.append(key)
        return values[0], key

    def finish(self, required):
        # Retain partial reads as observations. A subset of the conjuncts cannot
        # satisfy an external verify-reads --require-claim gate.
        self.batch["citations"] = {k: sorted(v) for k, v in self.batch["citations"].items() if k in required}
        if any(set(self.batch["citations"].get(k, [])) != keys for k, keys in required.items()):
            raise ValueError("missing delivered premise for claim")
        raw = json_bytes(self.batch)
        self.verified(raw, require=required)
        return raw


def _compatible_rows(rows, vid, assembly):
    # Recheck resolves each row separately. A merge, new allele or different
    # placement cannot stand in for the originally declared VariationID.
    if any(r.get("variation_id") != vid or r.get("assembly") != assembly or r.get("source_rows") for r in rows):
        return False
    placement = ("chrom", "pos_vcf", "ref_vcf", "alt_vcf")
    a, b = rows
    anchored = a.get("allele_id") or a.get("vrs_id") or all(a.get(k) for k in placement)
    return bool(anchored) and all(a.get(k) == b.get(k) for k in ("allele_id", "vrs_id", *placement))


def _counted(record, stratum):
    counts = record["population_frequency"].get("combined" if stratum == "joint" else stratum) or {}
    ac, an = counts.get("ac"), counts.get("an")
    return type(ac) is type(an) is int and an > 0 and 0 <= ac <= an


def _frequency_guard(data, term):
    stratum = term["stratum"]
    counts = data["combined" if stratum == "joint" else stratum]
    if data.get("found") is False:
        return "inconsistent_frequency"
    if not VALID[AF](counts.get("af")) or not math.isclose(counts["af"], counts["ac"] / counts["an"], rel_tol=1e-6):
        return "inconsistent_frequency"
    if "template" not in term:
        return None
    if data.get("dataset") != term["dataset"]:
        return "dataset_mismatch"
    if counts["an"] < term["min_an"]:
        return "insufficient_allele_number"
    if counts.get("filters") != []:
        return "missing_or_failed_filters"
    return None


def receipt_keys(result):
    keys = {result["receipt"]}
    if "context_receipt" in result:
        keys.add(result["context_receipt"])
    return keys


class _Comparison:
    def __init__(self, snaps, report):
        self.private = report["contains_sample_data"] or not all(public_snapshot(s, legacy=True) for s in snaps.values())
        self.reads = {side: _Reads(snap, self.private) for side, snap in snaps.items()}
        self.baseline = snaps["baseline"]
        self.records = {}
        self.items = defaultdict(list)
        for number, item in enumerate(report["items"]):
            field = item["evidence"]
            if (field != RNA and field not in VALID) or not item["baseline_ref"] or not item["current_ref"]:
                continue
            ref = item["baseline_ref"]
            path, record = self.resolve("baseline", ref)
            if field in (AF, RNA):
                key = item.get("stratum")
            else:
                if not ref.get("pointer") or "source_sha256" in ref:
                    continue
                # Private comparisons redact variation_id, so resolve the frozen row locally.
                key = at(record, ref["pointer"])["variation_id"]
            self.items[path, field, key].append((number, item))

    def resolve(self, side, ref):
        snap = self.reads[side].snapshot
        path = snap.evidence_path(ref["record"])
        if not path or snap.files[path]["sha256"] != ref["sha256"]:
            raise ValueError("no unique verified evidence for claim comparison")
        if (side, path) not in self.records:
            self.records[side, path] = json.loads(snap.read(path)[1])
        return path, self.records[side, path]

    def _rna(self, term, claim, targets, proof):
        row = {key: term[key] for key in ("cell_type", "feature_id")}
        field = term["field"]
        column = RNA_COLUMNS[field]
        chosen = row_evidence.selector(RNA, row, column)
        selected = {}
        for side, (path, record) in targets.items():
            design = record.get("design") or {}
            engine = term["engine"]
            if design.get("engine", "permutation") != engine:
                return {**proof, "reason": "engine_mismatch"}
            if ((column == "log2_fold_change" and engine == "permutation")
                    or (column == "delta_log2_cpm" and engine != "permutation")):
                return {**proof, "reason": "unsupported_effect"}
            if engine != "permutation":
                runtime = design.get("runtime") or {}
                method = record["differential"]["groups"].get(row["cell_type"], {}).get("method")
                if (method != engine or not runtime.get("packages", {}).get(engine)
                        or not re.fullmatch(r"[0-9a-f]{64}", str(runtime.get("script_sha256")))):
                    return {**proof, "reason": "missing_engine_provenance"}
            try:
                result = row_evidence.resolve(self.reads[side].snapshot, path, record, chosen)
            except ValueError as exc:
                if str(exc) == "selected row missing from the table":
                    return {**proof, "reason": "missing_row"}
                raise
            if result["row"].get("status") != "tested" or not VALID[field](result["value"]):
                return {**proof, "reason": "untested_or_undefined"}
            selected[side] = result
        if selected["baseline"]["row"]["gene_id"] != selected["current"]["row"]["gene_id"]:
            return {**proof, "reason": "identity_changed"}
        for side, (path, _) in targets.items():
            table = path.rpartition("/")[0] + "/differential.tsv"
            value, receipt = self.reads[side].measure(table, None, claim, row=row, column=column)
            if value != selected[side]["value"]:
                raise ValueError("RNA measurement changed during delivery")
            proof[side] = {"actual": value, "receipt": receipt, "column": column,
                           "table_sha256": selected[side]["evidence"]["table_sha256"]}
        return proof

    def observation(self, term, claim):
        """Resolve and receipt both typed values. Raw private fields stay inside the evaluator."""
        field = term["field"]
        proof = {"baseline": None, "current": None}
        if field in UNAVAILABLE:
            return {**proof, "reason": UNAVAILABLE[field]}
        selector = term.get("variation_id", term.get("stratum"))
        path = self.baseline.evidence_path(term["record"])
        matches = self.items.get((path, RNA if field in RNA_COLUMNS else field, selector), ())
        if len(matches) != 1:
            return {**proof, "reason": "ambiguous_field" if matches else "missing_field"}
        number, item = matches[0]
        proof["drift_item"] = number
        if item["status"] == "NOT_COMPARABLE":
            return {**proof, "reason": "missing_field" if item.get("coverage") else "not_comparable"}
        targets = {side: self.resolve(side, item[side + "_ref"]) for side in SIDES}
        if field in RNA_COLUMNS:
            return self._rna(term, claim, targets, proof)
        if field == AF:
            if not all(_counted(targets[s][1], selector) for s in SIDES):
                return {**proof, "reason": "missing_or_invalid_counts"}
            if "vrs_id" in term:
                for _, record in targets.values():
                    rows = record.get("results", [])
                    if len(rows) != 1 or rows[0].get("vrs_id") != term["vrs_id"]:
                        return {**proof, "reason": "identity_changed"}
        else:
            refs = [item[s + "_ref"] for s in SIDES]
            if any("source_sha256" in r or not r.get("pointer") for r in refs):
                return {**proof, "reason": "indirect_field"}
            rows = [at(targets[s][1], r["pointer"]) for s, r in zip(SIDES, refs)]
            if not _compatible_rows(rows, selector, self.baseline.manifest["assembly"]):
                return {**proof, "reason": "identity_changed"}
            if rows[0].get("vcv") and rows[0]["vcv"] == rows[1].get("vcv") and item["from"] != item["to"]:
                return {**proof, "reason": "revision_conflict"}
        pointers = {side: observations.field_pointer(item, side, targets[side][1]) for side in SIDES}
        if not all(pointers.values()):
            return {**proof, "reason": "missing_field"}
        for side in SIDES:
            actual, receipt = self.reads[side].measure(targets[side][0], pointers[side], claim)
            if not VALID[field](actual):
                return {**proof, "reason": "invalid_value"}
            proof[side] = {"actual": actual, "pointer": pointers[side], "receipt": receipt}
            if field == AF:
                data, key = self.reads[side].measure(targets[side][0], "/population_frequency", claim)
                proof[side]["context_receipt"] = key
                reason = _frequency_guard(data, term)
                if reason:
                    return {"baseline": None, "current": None, "drift_item": number, "reason": reason}
        return proof

    def premise(self, term, claim):
        proof = {"field": term["field"], "op": term.get("op", "required"), **self.observation(term, claim)}
        if not self.private:
            proof.update(term)
        for side in SIDES:
            if proof[side] is not None:
                value = proof[side]["actual"]
                proof[side]["pass"] = OPS[term["op"]](value, term["value"])
                if self.private:
                    del proof[side]["actual"]
        return proof

    def evaluate(self, claim, ordinal):
        name = f"claim-{ordinal}" if self.private else claim["id"]
        premises = [self.premise(t, name) for t in claim["all"]]
        gaps = [i for i, p in enumerate(premises, 1) if p.get("reason")]
        # Conservative receipt gate even if another conjunct is already false.
        before, after = (None if gaps else all(p[side]["pass"] for p in premises) for side in SIDES)
        status = ("undetermined" if gaps else "baseline_false" if not before else
                  "still_holds" if after else "now_false")
        failed = [i for i, p in enumerate(premises, 1) if p["current"] and not p["current"]["pass"]]
        # Keep a single copy of every value and receipt. Children are RFC 6901
        # references into this file, including unresolved and baseline-false terms.
        tree = {"operator": "all", "children": [
            {"ref": f"/claims/{ordinal - 1}/premises/{i - 1}",
             "result": ("unresolved" if p.get("reason") else "baseline_false" if not p["baseline"]["pass"]
                        else "counterexample" if not p["current"]["pass"] else "satisfied")}
            for i, p in enumerate(premises, 1)]}
        return {"id": name, "status": status, "baseline": before, "current": after,
                "failed_premises": failed, "unresolved_premises": gaps, "premises": premises, "proof_tree": tree}


def _review_rows(rows):
    for claim in rows:
        if claim["status"] == "still_holds":
            continue
        for i, term in enumerate(claim["premises"], 1):
            a, b = (term[s] or {} for s in SIDES)
            if a.get("pass") and b.get("pass"):
                continue
            yield {"claim": claim["id"], "status": claim["status"], "premise": i, "field": term["field"],
                   "reason": term.get("reason", "premise_false" if a.get("pass") else "baseline_false"),
                   "before": a.get("actual"), "after": b.get("actual"), "op": term["op"],
                   "expected": term.get("value"), "drift_item": term.get("drift_item")}


def evaluate(snaps, report, spec):
    """Called only with a verified snapshot comparison or a replayed workspace."""
    from . import claim_v3
    if spec["format"] == claim_v3.FORMAT:
        return claim_v3.evaluate(snaps, report, spec)
    comparison = _Comparison(snaps, report)
    rows = [comparison.evaluate(c, i) for i, c in enumerate(spec["claims"], 1)]
    files, receipts = {}, {}
    for side, reads in comparison.reads.items():
        required = {r["id"]: {k for p in r["premises"] for k in receipt_keys(p[side])} for r in rows
                    if r["status"] != "undetermined"}
        data = reads.finish(required)
        files[f"{side}.reads.json"] = data
        receipts[side] = digest(data)
    fields = ["claim", "status", "premise", "field", "before", "after", "op", "expected", "reason", "drift_item"]
    files["review.tsv"] = review._tsv(fields, _review_rows(rows))
    counts = Counter(row["status"] for row in rows)
    result = {
        "format": "biomount.claim-evaluation.v1", "rules_sha256": execution.digest(spec),
        "software_sha256": execution.claim_kernel().software_sha256, "semantics": execution.CLAIM_SEMANTICS,
        "snapshots": {side: snap.id for side, snap in snaps.items()}, "drift_id": report["drift_id"],
        "contains_sample_data": report["contains_sample_data"], "redacted": comparison.private,
        "read_sets_sha256": receipts, "review_sha256": digest(files["review.tsv"]),
        "summary": {s: counts[s] for s in STATUSES}, "claims": rows,
    }
    result["evaluation_id"] = execution.digest(result)
    files["claims.json"] = json_bytes(result)
    return {k: result[k] for k in ("evaluation_id", "rules_sha256", "summary")}, files


def options(parser):
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--baseline", type=Path, help="verified baseline snapshot")
    source.add_argument("--workspace", type=Path, help="replay a frozen comparison or impact event workspace")
    parser.add_argument("--current", type=Path, help="current snapshot, required with --baseline")
    parser.add_argument("--rules", type=Path, required=True, help="UTF-8 .claim source or previously compiled JSON")
    target = parser.add_mutually_exclusive_group(required=True)
    target.add_argument("--out", type=Path, help="new private directory for proofs and read sets")
    target.add_argument("--verify", type=Path, help="replay and compare all files of a previous evaluation")
    parser.add_argument("--expect", help="independently pinned evaluation ID")
    parser.add_argument("--fail-on", choices=("any", *STATUSES[1:]), help="exit 1 on the selected result")


def publish(files, out, verify):
    """Replay every byte or stage a new local artifact without replacing an existing study."""
    if verify:
        root = verify.resolve()
        if {p.name for p in root.iterdir()} != set(files):
            raise ValueError("unexpected proof file set")
        for name, data in files.items():
            path = safe_path(root, name)
            if not path.is_file() or path.stat().st_size != len(data) or path.read_bytes() != data:
                raise ValueError("proof files or read receipts differ from replay")
    else:
        dest = out.resolve()
        _safe_output(dest)
        if out.is_symlink() or dest.exists() or advisory_store._root() in (dest, *dest.parents):
            raise ValueError("choose a new private output directory outside the public feed store")
        dest.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
            folder = Path(tmp) / "evaluation"
            folder.mkdir(mode=0o700)
            for filename, data in files.items():
                _atomic(folder / filename, data)
            folder.rename(dest)


def run(*, baseline, current, workspace, rules, out, verify, expect, fail_on, require_v3=False, graph=True):
    if bool(current) != bool(baseline):
        raise ValueError("use --baseline with --current, or --workspace alone")
    with policy.mount("offline"):
        from . import claim_v3
        if workspace:
            view = Workspace(workspace)
            report = view.verify(replay=True)
            snaps = view.snapshots
        else:
            snaps = {"baseline": Snapshot(baseline), "current": Snapshot(current)}
            report = drift.compare(**snaps)
        spec = load_rules(rules, snaps["baseline"].root, legacy=require_v3 or not graph)
        if require_v3 and spec["format"] != claim_v3.FORMAT:
            raise ValueError("expected a claim graph")
        result, files = evaluate(snaps, report, spec)
        if expect is not None and result["evaluation_id"] != expect:
            raise ValueError("claim evaluation differs from expected digest")
        publish(files, out, verify)
    print(json.dumps(result, indent=2))
    counts = result["summary"]
    return int(any(counts[k] for k in STATUSES[1:]) if fail_on == "any" else bool(counts.get(fail_on)))


def command(argv, *, prog="biomount audit claims"):
    from .claim_operations import HELP
    parser = argparse.ArgumentParser(
        prog=prog,
        allow_abbrev=False,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description="""Test a rule against frozen evidence and save the proof.

  bm claim --workspace DIR --rules review.claim --out proof
  bm claim --workspace DIR --rules review.claim --verify proof

Save a line like this in review.claim to check a review threshold.
  claim below_two: clinvar.review_stars(VCV000598618, gene=BRAF) < 2.""",
        epilog=HELP,
    )
    # The short claim route imports old JSON as a graph. Historical callers
    # keep the original flat proof layout for pinned replays and registrations.
    parser.add_argument("--graph", action="store_true", help=argparse.SUPPRESS)
    options(parser)
    return run(**vars(parser.parse_args(argv)))
