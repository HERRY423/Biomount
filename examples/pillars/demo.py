"""Replay four product paths offline using public records and explicit synthetic controls."""

import argparse
from collections import Counter
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def check(condition, message):
    if not condition:
        raise ValueError(message)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--work", type=Path, required=True, help="new private local directory")
    parser.add_argument("--public-case", type=Path, help="optional previous examples/public-drift/claims.py output")
    args = parser.parse_args()
    root = args.work.resolve()
    root.mkdir(parents=True, mode=0o700)
    env = dict(os.environ, BIOMOUNT_MODE="offline", BIOMOUNT_DATA_DIR=str(root / "data"),
               BIOMOUNT_CACHE_DIR=str(root / "cache"))

    def run(*argv):
        data = subprocess.check_output([sys.executable, *argv], cwd=ROOT, env=env)
        return json.loads(data)

    def bm(*argv):
        return run("-m", "biomount.brief_cli", "--mode", "offline", *argv)

    case = args.public_case.resolve() if args.public_case else root / "public"
    if not args.public_case:
        run(ROOT / "examples/public-drift/claims.py", "--work", case)
    baseline, = (case / "frozen").glob("[0-9a-f]" * 64)
    current, = (case / "drift/snapshots").glob("[0-9a-f]" * 64)
    sources = ["--baseline", baseline, "--current", current]
    old_rules = case / "rules.json"
    controls = run("-m", "benchmarks.report_adversarial", "--public-case", case)
    (root / "controls.json").write_text(json.dumps(controls, indent=2) + "\n", encoding="utf-8")
    check(controls["study"] == "deterministic_controls" and controls["human_review"] is False,
          "expected deterministic report controls")
    check((controls["accepted"], controls["refused"]) == (4, 17), "control counts differ")
    report = root / "anchored"
    compiler = ["report", "verify", *sources, "--anchored", "--rules", old_rules]
    bm(*compiler, "--out", report)
    report_id = json.loads((report / "proof.json").read_bytes())["report_id"]
    bm(*compiler, "--verify", report, "--expect", report_id)
    views = [bm("report", "build", report, "--out", root / "fields.html", "--expect", report_id,
                *sources, "--rules", old_rules, "--table")]

    migrated = root / "migrated.json"
    bm("claim", "v3", "migrate", old_rules, "--out", migrated)
    cmd = ["claim", *sources, "--rules", migrated]
    parity = bm(*cmd, "--out", root / "migrated")
    bm(*cmd, "--verify", root / "migrated", "--expect", parity["evaluation_id"])
    def rows(directory):
        return {r["id"]: r for r in json.loads((directory / "claims.json").read_bytes())["claims"]}
    prior, now = rows(case / "evaluation"), rows(root / "migrated")
    check(len(now) == 50 and now.keys() == prior.keys() and all(
        row["status"] == prior[name]["status"] and row["logical"] == {
            s: prior[name][s] for s in ("baseline", "current")} for name, row in now.items()), "migration mismatch")

    graph = root / "graph"
    rule = HERE / "rules.json"
    outcome = bm("claim", *sources, "--rules", rule, "--out", graph)
    checks = rows(graph)
    check(len(outcome["summary"]) == 4 and set(outcome["summary"].values()) == {1}, "incorrect review states")
    check(checks["evidence-gap"]["logical"]["current"] is True and
          not checks["evidence-gap"]["machine_grounded"], "incomplete evidence promoted")
    views.append(bm("report", "build", graph, "--out", root / "graph.html", "--expect", outcome["evaluation_id"],
                    *sources, "--rules", rule))
    receipt = json.loads((graph / "claims.json").read_bytes())
    dep = graph / "dependencies.json"
    saved = bm("claim", "index", "build", "--dependencies", dep, "--dependencies-sha256",
               receipt["files_sha256"]["dependencies.json"], "--out", root / "graph.idx")
    affected = bm("claim", "index", "query", "--dependencies", dep, "--index", root / "graph.idx",
                  "--expect", saved["index_sha256"], "--changed", "gene/BRAF/record.json")
    check(set(affected["claim_ids"]) == set(checks) and affected["candidates_only"], "missing dependency")

    audit = bm("watch", "--demo", "--out", root / "watch")
    views.append(bm("report", "build", root / "watch", "--out", root / "watch.html", "--expect", audit["audit_id"]))
    check((audit["summary"]["matches"], audit["summary"]["uncovered"]) == (3, 4), "incorrect coverage")
    samples = ROOT / "examples/domain-evidence"
    pins = [bm("exp", "domain", "build", samples / (r + ".tsv"), root / (r + ".db"))["index_sha256"]
            for r in ("before", "after")]
    axes = {}
    for field in ("germline", "somatic_impact", "oncogenicity"):
        result = bm("exp", "domain", "compare", root / "before.db", root / "after.db", "--expect", pins[0],
                    "--expect-after", pins[1], "--provider", "clinvar", "--key", "VCV000000001", "--field", field)
        check(result["before"]["synthetic"] and result["after"]["synthetic"], "expected synthetic control")
        axes[field] = result["status"]
    check(axes == {"germline": "unchanged", "somatic_impact": "changed", "oncogenicity": "changed"},
          "incorrect comparison")
    summary = {"format": "biomount.pillars-demo.v1", "public_panel": controls["public_panel"],
               "v2_v3_agree": len(now), "statuses": dict(Counter(r["status"] for r in now.values())),
               "graph": outcome, "watch": audit["summary"], "index_candidates": len(affected["claim_ids"]),
               "synthetic_axes": axes, "study": controls["study"], "human_review": controls["human_review"],
               "views": views}
    data = json.dumps(summary, indent=2) + "\n"
    (root / "summary.json").write_text(data, encoding="utf-8")
    print(data, end="")


if __name__ == "__main__":
    main()
