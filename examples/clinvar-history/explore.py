"""Generate a single offline page for a verified summary history."""

import argparse
from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def render(root):
    report = json.loads((root / "report.json").read_bytes())
    for name in ("observations.tsv", "changes.tsv", "coverage.tsv"):
        if hashlib.sha256((root / name).read_bytes()).hexdigest() != report["files"][name]:
            raise ValueError("unverified history table")

    def rows(name):
        with (root / name).open(encoding="utf-8", newline="") as stream:
            yield from csv.DictReader(stream, delimiter="\t")

    dates = [[r[k] for k in ("month", "released", "known_utc", "url", "archive_sha256")] for r in rows("coverage.tsv")]
    events = {(r["key"], r["after"]): r["change"] for r in rows("changes.tsv")}
    keys = defaultdict(list)
    for r in rows("observations.tsv"):
        key = r["key"]
        if [r["month"], r["released"]] != dates[len(keys[key])][:2]:
            raise ValueError("inconsistent release order")
        keys[key].append([r[k] for k in ("status", "gene", "variation_id", "classification", "review_stars", "review_status",
                                         "submitters")] + [events.get((key, r["released"]))])
    if len(keys) != report["alleles"] or any(len(v) != report["months"] for v in keys.values()):
        raise ValueError("incomplete observations")
    content = json.dumps({"dates": dates, "samples": keys}, ensure_ascii=False, separators=(",", ":"))
    return (HERE / "explore.html").read_text(encoding="utf-8").replace("HISTORY_PAYLOAD", content.replace("<", "\\u003c"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--history", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    options = parser.parse_args()
    with options.out.open("x", encoding="utf-8") as stream:
        stream.write(render(options.history))
