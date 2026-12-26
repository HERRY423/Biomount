"""Revisit 12 counts in the original and replacement tables printed in PMC9187703.

The statements are synthetic. The two table selections are explicit author-side
decisions for this pinned example. No claim or proposed edit is auto-approved.
See tests/upstream/PMC-JATS-LICENSE.md for attribution.
"""

import argparse
import hashlib
import json
from pathlib import Path

from biomount import report_review as review

ARTICLE = Path(__file__).resolve().parents[2] / "tests/upstream/PMC9187703.xml"
PIN = "a5bd1e2082aae6ad32a56e89d42dbc16c68054f5d4668d92bd19c683d7d88ad8"
LABELS = ["BMI", "M_VALUE", "GLUCOSE", "FFA", "HMW", "CSA"]
OLD = [[17, 27, 231, 11, 61, 13], [43, 189, 98, 38, 31, 9]]


def table(number, before, after):
    return {
        "table": after,
        "baseline_table": before,
        "confirmed": True,
        "key": {"role": "id", "labels": {str(i): f"T{number}_{name}" for i, name in enumerate(LABELS, 2)}},
        "scope": {},
        "fields": {
            "gene_count": {
                "row": 1,
                "label": "Number of genes",
                "type": "count",
                "unit": "genes",
                "operators": ["=="],
            }
        },
    }


def run(article, out):
    if hashlib.sha256(article.read_bytes()).hexdigest() != PIN:
        raise ValueError("expected the unchanged PMC9187703 test article")
    out.mkdir(mode=0o700)
    report = out / "paper.md"
    statements = [
        f"id:T{i}_{label} gene_count == {value}."
        for i, counts in enumerate(OLD, 2)
        for label, value in zip(LABELS, counts)
    ]
    report.write_bytes(("\n\n".join(statements) + "\n").encode())
    prep, draft, revised = (out / name for name in ("preview", "draft", "revised"))
    # The same article contains both versions. Table IDs and chronological order
    # come from reading the notice, never from which counts satisfy the report.
    _, preview_pin = review.preview(report, [article], baseline=[article], out=prep)
    mapping = json.loads((prep / "mapping.json").read_bytes())
    mapping["sources"]["s1"] = table(2, "Taba", "Tabb")
    mapping["additional"] = [{"source": "s1", "mapping": table(3, "Tabc", "Tabd")}]
    (out / "selected.json").write_bytes((json.dumps(mapping, sort_keys=True, indent=2) + "\n").encode())
    result, draft_pin = review.import_review(prep, expect=preview_pin, out=draft, mapping=mapping)
    changed = [s["id"] for s in result["statements"] if s["verification"] == "falsified"]
    if len(changed) != 11 or sum(r["changed"] for r in result["checks"]) != 11:
        raise ValueError("unexpected result for the pinned example")
    edited, new_pin = review.update(draft, expect=draft_pin, apply=changed, out=revised)
    if review.verify(revised, expect=new_pin, parent=draft) != edited:
        raise ValueError("cannot replay the revised draft")
    if edited["summary"]["verification"] != {"supported": 12} or any(s["admissible"] for s in edited["statements"]):
        raise ValueError("expected 12 supported statements still awaiting review")
    return {"preview": preview_pin, "draft": draft_pin, "revised": new_pin}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--article", type=Path, default=ARTICLE)
    args = parser.parse_args()
    print(json.dumps(run(args.article, args.out), indent=2))
