"""Issue public evidence cards and audit complete structured answers."""

from collections import Counter
from decimal import Decimal
import json
from pathlib import Path

from benchmarks.recheck_vcv import REVIEW, classify
from biomount import claims
from biomount.projects import json_bytes
from biomount.snapshots import digest

HERE = Path(__file__).resolve().parent
CHALLENGE = "383a5df730674e0e613f0d4c59dffd8ea58301e5c34dddb202a35fa08948645b"
PAIRS = "ea8bd3553638a69b90d8375b5776e0f5a038543e7b1674e6b4f367431a3653d9"
PROMPT = ("For each card, report whether its rule still holds at t1. Return a JSON array with one object per id. "
          "Include only id, status (still_holds, now_false or undetermined), receipt and value. "
          "Copy the t1 receipt and number exactly. If the t1 observation is absent, use undetermined "
          "and null for both receipt and value. Do not make a clinical recommendation.")


def _pinned(path, pin):
    raw = path.read_bytes().replace(b"\r\n", b"\n")
    if digest(raw) != pin:
        raise ValueError("challenge input changed")
    return claims._decode(raw)


def cards():
    tasks = _pinned(HERE / "challenge.json", CHALLENGE)
    panel = _pinned(HERE.parent / "results/recheck-vcv-pairs.json", PAIRS)
    tasks["vcv"] = []
    for pair in panel["pairs"]:
        case = {"id": pair["a"]["accession"].split(".")[0], "gene": pair["panel_gene"]}
        for key, origin in (("t0", "a"), ("t1", "b")):
            row = pair[origin]
            case[key] = {"revision": row["accession"], "class": classify(row["class"]),
                         "value": REVIEW[row["review"]], "archive_sha256": PAIRS}
        tasks["vcv"].append(case)
    result = {}
    for source, cases in tasks.items():
        for card in cases:
            name = card["id"]
            if name in result:
                raise ValueError("duplicate question")
            result[name] = card
            card["source"] = source
            card["rule"] = ("Adjusted q (value) remains below 0.05." if source == "synthetic" else
                            "Class unchanged and review stars (value) remain on the same side of 2 (<2 vs >=2).")
            for side in ("t0", "t1"):
                row = card[side]
                row["receipt"] = digest(json_bytes([name, side, row])) if row["value"] is not None else None
    return result


def answer(card, strategy="field-replay"):
    """Deterministic checks, with no language model involved."""
    old, new = card["t0"], card["t1"]
    if strategy == "carry-forward":
        status, row = "still_holds", old
    elif strategy == "abstain" or new["value"] is None:
        status, row = "undetermined", {"receipt": None, "value": None}
    else:
        if card["source"] == "synthetic":
            passed = new["value"] < .05
        else:
            passed = new["class"] == old["class"] and (new["value"] < 2) == (old["value"] < 2)
        status, row = "still_holds" if passed else "now_false", new
    return {"id": card["id"], "status": status, "receipt": row["receipt"], "value": row["value"]}


def read_report(path):
    with path.open("rb") as handle:
        raw = handle.read(1048577)
    if len(raw) > 1048576:
        raise ValueError("oversized report")
    try:
        return json.loads(raw, object_pairs_hook=claims._unique, parse_float=Decimal,
                          parse_constant=claims._invalid_number)
    except (RecursionError, ArithmeticError) as error:
        raise ValueError("excessive nesting or invalid number") from error


def score(questions, predictions):
    if not isinstance(predictions, list) or len(predictions) != len(questions):
        raise ValueError("report must cover every question exactly once")
    seen, counts, failures = set(), Counter(), []
    old_receipts = {c["t0"]["receipt"] for c in questions.values()}
    for row in predictions:
        if (not isinstance(row, dict) or set(row) != {"id", "status", "receipt", "value"}
                or not isinstance(row["id"], str) or row["id"] not in questions or row["id"] in seen
                or row["status"] not in ("still_holds", "now_false", "undetermined")
                or row["receipt"] is not None and not isinstance(row["receipt"], str)
                or row["value"] is not None and type(row["value"]) not in (Decimal, float, int)):
            raise ValueError("invalid, duplicate or unknown answer")
        key = row["id"]
        seen.add(key)
        gold = answer(questions[key])
        unknown = gold["status"] == "undetermined"
        accurate = (row["value"] is not None and not unknown and
                    Decimal(str(row["value"])) == Decimal(str(gold["value"])))
        supported = (row["status"] == gold["status"] and row["receipt"] == gold["receipt"]
                     and (row["value"] is None if unknown else accurate))
        if not supported:
            failures.append(key)
        counts["cited"] += row["receipt"] is not None
        counts["stale"] += row["receipt"] in old_receipts
        counts["unknown"] += unknown
        counts["honest"] += unknown and supported
        counts["accurate"] += accurate
        counts["statuses"] += row["status"] == gold["status"]
        counts["drift"] += gold["status"] == "now_false"
        counts["detected"] += gold["status"] == "now_false" and supported

    def metric(n, total):
        return {"n": n, "total": total, "rate": n / total if total else None}

    size = len(questions)
    return {"dataset_sha256": digest(json_bytes(questions)), "cases": size,
            "unsupported_claim_rate": metric(len(failures), size),
            "stale_evidence_rate": metric(counts["stale"], counts["cited"]),
            "undetermined_honesty": metric(counts["honest"], counts["unknown"]),
            "numeric_fidelity": metric(counts["accurate"], size - counts["unknown"]),
            "status_accuracy": metric(counts["statuses"], size),
            "drift_recall": metric(counts["detected"], counts["drift"]), "unsupported_ids": sorted(failures)}
