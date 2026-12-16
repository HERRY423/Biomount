"""Blind the algorithm's answers and compare two independent sets of research labels."""

import argparse
from collections import Counter
import csv
import io
import json
from math import sqrt
from pathlib import Path
import re
import tempfile

from .. import advisory_store, claim_v3, claims, drift, policy, review_signing
from ..execution import digest
from ..projects import json_bytes
from ..readset import claim_id
from ..recheck import _safe_output
from ..snapshots import Snapshot, digest as sha256

HEADER = ("panel_id", "claim", "reviewer", "decision")
FORMAT = "biomount.review-panel.v1"
OBSERVATION = {"actual", "pointer", "receipt", "column", "table_sha256", "context_receipt"}


def panel(baseline, current, rules):
    spec = claims.read_rules(rules.read_bytes())
    snaps = {"baseline": Snapshot(baseline), "current": Snapshot(current)}
    result, files = claims.evaluate(snaps, drift.compare(**snaps), spec)
    proof = json.loads(files["claims.json"])
    if proof["contains_sample_data"] or proof["redacted"]:
        raise ValueError("blinded export requires non-private, non-sample evidence")
    # Use original predicates, never the evaluator's pass flags, computed labels or failure reasons.
    rows = []
    graph = spec["format"] == claim_v3.FORMAT
    evaluated = claim_v3.presentation(proof) if graph else proof["claims"]
    for rule, row in zip(spec["claims"], evaluated):
        observations = []
        for term in row["premises"]:
            observations.append({
                side: {k: v for k, v in term[side].items() if k in OBSERVATION}
                if term[side] else None for side in ("baseline", "current")
            })
        rows.append({"claim": rule, "observations": observations})
    value = {"format": FORMAT, "snapshots": proof["snapshots"], "rules_sha256": result["rules_sha256"],
             "cases": rows}
    if graph:
        value["nodes"] = spec["nodes"]
    return {**value, "panel_id": digest(value)}, proof


def _blank(ident, ids):
    buf = io.StringIO()
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows((ident, key, "", "") for key in ids)
    return buf.getvalue().encode()


def _read(path, ident, expected, *, subset=False):
    raw = path.read_bytes()
    reader = csv.reader(io.StringIO(raw.decode("utf-8-sig"), newline=""), delimiter="\t", strict=True)
    try:
        if tuple(next(reader, [])) != HEADER:
            raise ValueError("unexpected review header")
        answers, authors = {}, set()
        for line in reader:
            if len(line) != 4:
                raise ValueError("expected four review columns")
            pid, key, author, decision = line
            if pid != ident or key in answers or decision not in claims.STATUSES:
                raise ValueError("wrong panel, repeated case or missing/invalid decision")
            authors.add(claim_id(author).casefold())
            answers[key] = decision
    except csv.Error as exc:
        raise ValueError("invalid review form") from exc
    if len(authors) != 1 or not answers.keys() <= set(expected) or (not subset and len(answers) != len(expected)):
        raise ValueError("one reviewer must label precisely the requested cases")
    return authors.pop(), answers, sha256(raw)


def _review_cases(raw):
    # Confirm that the signer's copy is a blinded panel. Scoring independently
    # rebuilds it from verified snapshots, including the evidence observations.
    value = json.loads(raw)
    if (not isinstance(value, dict) or value.get("format") != FORMAT or raw != json_bytes(value)
            or set(value) - {"nodes"} != {"format", "snapshots", "rules_sha256", "cases", "panel_id"}
            or not isinstance(value["snapshots"], dict) or set(value["snapshots"]) != {"baseline", "current"}
            or not all(isinstance(v, str) and re.fullmatch("[0-9a-f]{64}", v) for v in value["snapshots"].values())
            or not isinstance(value["cases"], list)
            or not all(isinstance(c, dict) and set(c) == {"claim", "observations"} for c in value["cases"])):
        raise ValueError("expected the original cases.json from adjudicate prepare")
    ident = value.pop("panel_id")
    source = {"format": claims.FORMAT, "claims": [c["claim"] for c in value["cases"]]}
    if "nodes" in value:
        source.update(format=claim_v3.FORMAT, nodes=value["nodes"])
    spec = claims.read_rules(json_bytes(source))
    predicates = claims.predicates(spec)
    if digest(value) != ident or digest(spec) != value["rules_sha256"]:
        raise ValueError("invalid review panel digest or rules")
    for case in value["cases"]:
        rows = case["observations"]
        if not isinstance(rows, list) or len(rows) != len(predicates[case["claim"]["id"]]):
            raise ValueError("expected one observation pair per premise")
        for pair in rows:
            if (not isinstance(pair, dict) or pair.keys() != value["snapshots"].keys()
                    or any(v is not None and (not isinstance(v, dict) or not {"actual", "receipt"} <= v.keys() <= OBSERVATION)
                           for v in pair.values())):
                raise ValueError("expected only blinded evidence in the review panel")
    return ident, [c["id"] for c in spec["claims"]]


def _sign(args):
    ident, ids = _review_cases(args.panel.read_bytes())
    # The arbitrator receives just the disputed subset. Its exact membership is
    # established independently from the other signed forms during scoring.
    author, _, checksum = _read(args.form, ident, ids, subset=args.role == "arbitration")
    return review_signing.sign(ident, args.role, author, checksum, args.identity, args.key, args.out)


def _kappa(left, right):
    """Unweighted Cohen's kappa for the four nominal decisions, aligned by case ID."""
    n = len(left)
    a, b = Counter(left.values()), Counter(right.values())
    chance = sum(a[k] * b[k] for k in claims.STATUSES)
    matches = sum(left[k] == right[k] for k in left)
    return (n * matches - chance) / (n * n - chance) if chance < n * n else None


def _interval(correct, n):
    # Wilson score interval. Treat the cases as independent for this descriptive interval.
    z = 1.959963984540054
    rate = correct / n
    mean = rate + z * z / (2 * n)
    width = z * sqrt((rate * (1 - rate) + z * z / (4 * n)) / n)
    return [max(0.0, (mean - width) / (1 + z * z / n)), min(1.0, (mean + width) / (1 + z * z / n))]


def _score(proof, reference):
    matrix = {s: dict.fromkeys(claims.STATUSES, 0) for s in claims.STATUSES}
    mismatches = []
    for row in proof["claims"]:
        key, predicted = row["id"], row["status"]
        label = reference[key]
        matrix[label][predicted] += 1
        if label != predicted:
            mismatches.append({"claim": key, "reference": label, "predicted": predicted})
    n = len(reference)
    correct = n - len(mismatches)
    detected = matrix["now_false"]["now_false"]
    actual = sum(matrix["now_false"].values())
    flagged = sum(v["now_false"] for v in matrix.values())
    return {
        "evaluation_id": proof["evaluation_id"], "correct": correct, "agreement": correct / n,
        "cohens_kappa": _kappa(reference, {r["id"]: r["status"] for r in proof["claims"]}),
        "wilson_95": _interval(correct, n), "reference_by_prediction": matrix, "mismatches": mismatches,
        "counterexample_recall": detected / actual if actual else None,
        "counterexample_precision": detected / flagged if flagged else None,
        "unresolved_predictions": sum(v["undetermined"] for v in matrix.values()),
    }


def score(panel_id, proof, first, second, arbitration=None, *, strict=False, allowed_signers=None,
          identities=None, signatures=None):
    ids = [row["id"] for row in proof["claims"]]
    a, one, h1 = _read(first, panel_id, ids)
    b, two, h2 = _read(second, panel_id, ids)
    if a == b:
        raise ValueError("provide separate reviewer identifiers")
    conflicts = [k for k in ids if one[k] != two[k]]
    forms = {"first": (a, h1), "second": (b, h2)}
    report = {"format": "biomount.adjudication.v1", "panel_id": panel_id, "cases": len(ids),
              "reviewer_agreement": (len(ids) - len(conflicts)) / len(ids), "disagreements": len(conflicts),
              "reviewer_cohens_kappa": _kappa(one, two),
              "reviewer_wilson_95": _interval(len(ids) - len(conflicts), len(ids)),
              "forms_sha256": [h1, h2], "reviewer_identity_verified": False}
    if arbitration:
        if not conflicts:
            raise ValueError("no cases need arbitration")
        c, decisions, h3 = _read(arbitration, panel_id, conflicts)
        if c in (a, b):
            raise ValueError("arbitration requires a separate reviewer identifier")
        forms["arbitration"] = (c, h3)
        one.update(decisions)
        report["forms_sha256"].append(h3)
    report.update(review_signing.authenticate(panel_id, forms, strict, allowed_signers, identities, signatures))
    if conflicts and not arbitration:
        # Keep predictions blind until ALL disputes are settled.
        return {**report, "scored": False}, {"arbitrate.tsv": _blank(panel_id, conflicts)}
    return {**report, "scored": True, **_score(proof, one)}, {}


def _publish(out, files):
    dest = out.resolve()
    _safe_output(dest)
    if out.is_symlink() or dest.exists() or dest.is_relative_to(advisory_store._root()):
        raise ValueError("choose a new review directory outside the public store")
    dest.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        stage = Path(tmp) / "review"
        stage.mkdir(mode=0o700)
        for name, raw in files.items():
            (stage / name).write_bytes(raw)
        stage.rename(dest)


def command(argv):
    parser = argparse.ArgumentParser(prog="bm exp adjudicate", allow_abbrev=False, description=__doc__)
    sub = parser.add_subparsers(dest="verb", required=True)
    prepare = sub.add_parser("prepare", allow_abbrev=False, help="write cases and two unlabelled forms")
    sign = sub.add_parser("sign", allow_abbrev=False, help="sign a completed form for one panel and role")
    sign.add_argument("--role", choices=review_signing.ROLES, required=True)
    sign.add_argument("--identity", required=True, help="expected OpenSSH principal")
    for key in ("panel", "form", "key", "out"):
        sign.add_argument("--" + key, type=Path, required=True)
    check = sub.add_parser("score", allow_abbrev=False, help="score all cases after resolving disagreements")
    for op in (prepare, check):
        for key in ("baseline", "current", "rules", "out"):
            op.add_argument("--" + key, type=Path, required=True)
    check.add_argument("--first", type=Path, required=True)
    check.add_argument("--second", type=Path, required=True)
    check.add_argument("--arbitration", type=Path)
    check.add_argument("--min-agreement", type=float, default=0.95)
    check.add_argument("--strict", action="store_true", help="require distinct trusted review keys")
    check.add_argument("--allowed-signers", type=Path)
    for role in review_signing.ROLES:
        check.add_argument("--" + role + "-identity")
        check.add_argument("--" + role + "-signature", type=Path)
    args = parser.parse_args(argv)
    with policy.mount("offline"):
        if args.verb == "sign":
            print(json.dumps(_sign(args), indent=2))
            return 0
        value, proof = panel(args.baseline, args.current, args.rules)
        ident = value["panel_id"]
        if args.verb == "prepare":
            form = _blank(ident, [case["claim"]["id"] for case in value["cases"]])
            _publish(args.out, {"cases.json": json_bytes(value), "first.tsv": form, "second.tsv": form})
            result = {"panel_id": ident, "cases": len(value["cases"]), "scored": False}
            code = 0
        else:
            if not 0 <= args.min_agreement <= 1:
                raise ValueError("agreement must be between zero and one")

            def supplied(option):
                return {role: value for role in review_signing.ROLES
                        if (value := getattr(args, role + "_" + option)) is not None}

            result, files = score(ident, proof, args.first, args.second, args.arbitration,
                                  strict=args.strict, allowed_signers=args.allowed_signers,
                                  identities=supplied("identity"), signatures=supplied("signature"))
            result["min_agreement"] = args.min_agreement
            code = int(not result["scored"] or result["agreement"] < args.min_agreement)
            _publish(args.out, {**files, "score.json": json_bytes(result)})
    print(json.dumps(result, indent=2))
    return code
