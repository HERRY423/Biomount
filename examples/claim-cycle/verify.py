"""Recheck a completed local demo at its observation date using the original engine."""

import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

from demo import HERE, IDENTITY, REVIEW_ID, ROOT, read, require, sha


def verify(root, tmp):
    env = {k: v for k, v in os.environ.items() if not k.startswith("BIOMOUNT_")}
    env.update(BIOMOUNT_MODE="offline", BIOMOUNT_DATA_DIR=str(tmp / "data"),
               BIOMOUNT_CACHE_DIR=str(tmp / "cache"), BIOMOUNT_EGRESS_LEDGER=str(tmp / "ledger"))

    def cli(*args):
        route = "claim" if args[0] == "compile" or str(args[0]).startswith("--") else "exp"
        cmd = [sys.executable, "-m", "biomount.brief_cli", "--mode", "offline", route, *map(str, args)]
        return json.loads(subprocess.check_output(cmd, cwd=ROOT, env=env))

    summary = read(root / "summary.json")
    trust = ["--identity", IDENTITY, "--allowed-signers", root / "demo-signers"]
    checks = {}

    def evaluate(case, directory, baseline, current, rules):
        want = summary["G1"][case]
        ids = read(directory / "claims.json")["snapshots"]
        require(all(re.fullmatch("[a-f0-9]{64}", v) for v in ids.values()), "invalid snapshot ID")
        args = ["--baseline", baseline / ids["baseline"], "--current", current / ids["current"], "--rules", rules]
        checked = cli(*args, "--verify", directory, "--expect", want["evaluation_id"])
        require(checked["summary"] == want["summary"], "evaluation counts differ")
        checks[case] = checked["summary"]
        return args

    panel = root / "panel"
    vcv = evaluate("historical", panel / "graph", panel / "frozen", panel / "drift/snapshots", root / "compiled.json")
    snaps = root / "rna/snapshots"
    rna = evaluate("synthetic_rna", root / "rna-evaluation", snaps, snaps, root / "rna.json")
    for source, rules, out in ((root / "panel.claim", root / "compiled.json", tmp / "compiled.json"),
                               (HERE / "rna.claim", root / "rna.json", tmp / "rna.json")):
        cli("compile", "--input", source, "--out", out)
        require(read(out) == read(rules), "compiled rules differ")
    cli(*vcv[:-1], panel / "rules.json", "--verify", panel / "graph",
        "--expect", summary["G1"]["historical"]["evaluation_id"])
    blind = cli("adjudicate", "prepare", *vcv[:-1], panel / "rules.json", "--out", tmp / "blind")
    require(blind == summary["G1"]["historical"]["panel"] and
            sha(tmp / "blind/cases.json") == sha(root / "blind/cases.json"), "review panel differs")
    for name, args, prefix in (("vcv", vcv, []), ("rna", rna, []),
                               ("rna_tables", ["--input", ROOT / "examples/rna/cells.json"], ["rna"])):
        item = summary["G2"][name]
        check = cli("cache", *prefix, "use", *args, "--public", "--oci-layout", root / "oci", *trust,
                    "--expect", item["receipt_id"], "--replay", "--out", tmp / name)
        require(check["action_key"] == item["action_key"] and check["replayed"], "unverified cache action")
    checks["cache_replays"] = 3
    history = summary["G3"]
    checks["timeline"] = cli("timeline", "verify", "--store", root / "archive", "--view", root / "as-of",
                             "--receipt", root / "delivery.json", "--expect", history["head"],
                             "--expect-view", history["view_id"], "--expect-receipt", history["receipt_id"])["versions"]
    f = root / "followup"
    risk = cli("fragility", "--history", f / "history", "--rules", f / "rules.json", "--dependencies", f / "dag.json",
               "--synthetic", "--verify", f / "review", "--expect", summary["G4_synthetic"]["analysis_id"])
    require(risk["validation"] == summary["G4_synthetic"]["validation"], "validation counts differ")
    checks["synthetic_months"] = risk["versions"]
    badges = summary["G5"]
    figure = ["--figure", "transcriptome/cells-demo/differential.svg", "--dependencies", HERE / "rna-figure.json"]
    for i, (name, args) in enumerate((("vcv-badge", [*vcv, "--claim", REVIEW_ID]),
                                     ("figure-badge", [*rna, "--claim", "alpha_demo", *figure]))):
        item = badges[i]
        check = cli("badge", "verify", root / name, *trust, *args, "--expect", item["badge_id"], "--as-of", item["observed"])
        require(check == item, "badge differs")
    cli("badge", "subscribe", root / "vcv-badge", root / "figure-badge", *trust,
        "--subject", badges[0]["subject_id"], "--subject", badges[1]["subject_id"],
        "--as-of", badges[0]["observed"], "--out", tmp / "index")
    require(sha(tmp / "index/index.json") == sha(root / "subscription/index.json"), "index differs")
    checks["badges_as_of"] = badges[0]["observed"]
    table = root / "synthetic-supplement.tsv"
    control = ["--current", rna[3], "--result", "transcriptome/bulk-demo/differential.tsv",
               "--supplement", table, "--doi", "10.0000/biomount.synthetic.example", "--gene", "f01",
               "--expect-table", sha(table)]
    for i, (name, args) in enumerate((("historical-draft", [*vcv, "--claim", REVIEW_ID]), ("synthetic-draft", control))):
        item = summary["G6_drafts"][i]
        check = cli("contribute", "verify", root / name, "--public", *args, *trust, "--expect", item["draft_id"])
        require(check == item and check["state"] == "draft", "draft differs")
    return {**checks, "drafts": 2}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    root = parser.parse_args().work.resolve()
    with tempfile.TemporaryDirectory() as folder:
        print(json.dumps(verify(root, Path(folder)), indent=2))
