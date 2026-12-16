"""Synthetic release chain. No real database records, specimens or Internet access."""

import argparse
import csv
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys

SOURCE = Path(__file__).resolve().parent
URL = "https://example.invalid/biomount/synthetic/"
STUDY = "transcriptome/cells-demo/"
TERM = "R-HSA-90000002"


def save(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def inputs(root):
    root.mkdir(mode=0o700)
    for p in SOURCE.iterdir():
        if p.suffix in (".tsv", ".gmt", ".gtf", ".json"):
            shutil.copyfile(p, root / p.name)
    spec = json.loads((root / "cells.json").read_bytes())
    spec.pop("gene_sets")
    del spec["files"]["gmt"]
    spec["mapping"]["name"] = "synthetic Ensembl"
    spec["pathway_recipe"] = {"mode": "track", "releases": {"reactome": "a", "ensembl-map": "a"},
                              "evidence": {"reactome": ["TAS"]}, "reactome_levels": "all"}
    spec["gsea"] = {"min_size": 2, "max_size": 10, "permutations": 999, "seed": 17}
    save(root / "study.json", spec)
    project = json.loads((root / "project.json").read_bytes())
    project["transcriptomes"] = [spec["id"]]
    save(root / "project.json", project)
    genes = {f"g{i:02d}": (f"P900{i:02d}", f"ENSG{90000000000+i}") for i in range(1, 13)}
    genes["other"] = ("P90099", "ENSG90000000099")
    for file in ("map.tsv", "background.tsv"):
        path = root / file
        rows = [line.split("\t") for line in path.read_text().splitlines()]
        for row in rows[1:]:
            row[-1] = genes[row[-1]][1]
        path.write_text("".join("\t".join(r) + "\n" for r in rows))
    (root / "ensembl.tsv").write_text("accession\tgene_id\tassembly\n" + "".join(
        f"{acc}\t{gene}\tGRCh38\n" for acc, gene in genes.values()))
    for tag, file in (("a", "baseline.gmt"), ("b", "current.gmt")):
        lines = []
        for i, line in enumerate((root / file).read_text().splitlines(), 1):
            name, _, *members = line.split("\t")
            term = f"R-HSA-9000000{i}"
            lines.extend(f"{genes[g][0]}\t{term}\t{URL}{term}\t{name}\tTAS\tHomo sapiens\n" for g in members)
        (root / f"reactome-{tag}.tsv").write_text("".join(lines))
    path = root / "cells-counts.tsv"
    rows = [line.split("\t") for line in path.read_text().splitlines()]
    for i in range(1, 9):
        for j, barcode in enumerate(rows[0]):
            if barcode.endswith("c") and barcode[1:3] >= "06":
                rows[i][j] = str(2*i)
    rows[1][2] = "180"
    path.write_text("".join("\t".join(r) + "\n" for r in rows))
    return spec


def dependencies():
    from biomount.config import msg

    record = STUDY + "record.json"
    dep = {"field": "rna.gsea", "record": record, "row": {"cell_type": "Alpha", "pathway": TERM}}
    return {"format": "biomount.dependencies.v1", "steps": [
        *({"id": group.lower(), "depends": [{"record": record, "field": "rna.differential", "cell_type": group}]}
          for group in ("Alpha", "Beta")),
        {"id": "beta-pathways", "depends": [{"record": record, "field": "rna.gsea", "cell_type": "Beta"}]},
        {"id": "all-pathways", "depends": [{"record": record, "field": "rna.gsea"}]},
        {"id": "raw-p", "depends": [{**dep, "column": "p_value"}]},
        {"id": "figure", "outputs": ["figure-2a.svg"], "illustrates": ["figure-2a", "exploratory"],
         "depends": [{**dep, "column": "q_value"}]},
        {"id": "primary", "claims": ["figure-2a"],
         "claim_text": {"figure-2a": msg("In Figure 2A, {} in Alpha meets the prespecified cutoff of q ≤ 0.01.", TERM)},
         "depends": [{"claim": "figure-2a", "field": "rna.gsea",
                      "predicate": {"op": "le", "column": "q_value", "value": 0.01}}]},
        {"id": "secondary", "claims": ["exploratory"],
         "claim_text": {"exploratory": msg("{} in Alpha meets the exploratory cutoff of q ≤ 0.05.", TERM)},
         "depends": [{**dep, "predicate": {"op": "le", "column": "q_value", "value": 0.05}}]},
    ]}


def gap(root):
    path = root / "cells-counts.tsv"
    rows = [line.split("\t") for line in path.read_text().splitlines()]
    for j, barcode in enumerate(rows[0]):
        if barcode.endswith("c") and barcode[1:3] >= "06":
            for data in rows[1:]:
                data[j] = "0"
    path.write_text("".join("\t".join(r) + "\n" for r in rows))


def figure(path, original, current=None):
    """A numerical figure and a threshold decision have separate dependencies."""
    entries = [("Release a", original, "#11756f")]
    if current is not None:
        entries.append(("Candidate b", current, "#a44821"))
    rows = []
    for i, (label, q, color) in enumerate(entries):
        y, x = 144 + 53 * i, 172 + 24000 * q
        rows.append(f'<text x="28" y="{y+5}">{label}</text>'
                    f'<path d="M172 {y} H652" stroke="#c7d4d8" stroke-width="2"/>'
                    f'<path d="M172 {y} H{x}" stroke="{color}" stroke-width="7"/>'
                    f'<circle cx="{x}" cy="{y}" r="7" fill="{color}"/>'
                    f'<text x="752" y="{y+5}" text-anchor="end" font-weight="bold" fill="{color}">{q:.5f}</text>')
    path.write_text(
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 780 281" role="img">'
        '<title>Figure 2A. Synthetic adjusted GSEA probabilities in Alpha</title>'
        '<rect width="780" height="281" fill="#f6faf9"/><g font-family="sans-serif" fill="#153e43" font-size="16">'
        '<text x="28" y="35" font-size="14" letter-spacing="2">2A   /   SYNTHETIC DATA   /   GSEA</text>'
        f'<text x="28" y="71" font-size="23" font-weight="bold">Alpha  ·  {TERM}</text>'
        '<text x="751" y="71" text-anchor="end">BH-adjusted q</text>'
        + "".join(rows) +
        '<path d="M412 116 V218" stroke="#436271" stroke-width="2" stroke-dasharray="4 5"/>'
        '<text x="412" y="106" text-anchor="middle">Primary cutoff 0.01</text>'
        '<text x="172" y="239" text-anchor="middle">0</text>'
        '<text x="652" y="239" text-anchor="middle">0.02</text>'
        '<text x="28" y="265" font-size="13" fill="#506973">Lower values meet more stringent cutoffs. '
        'The exploratory cutoff of 0.05 lies beyond the displayed range.</text></g></svg>\n', encoding="utf-8")


def handoff(work, event, cli, baseline_q):
    """Materialize one candidate figure alongside the registered original, then verify them offline."""
    path = Path(event["directory"])
    plan = json.loads((path / "plan.json").read_bytes())
    dest = work / "first-update"
    steps = dest / "steps"
    steps.mkdir(parents=True, mode=0o700)
    common = ["--workspace", path / "workspace", "--plan", path / "plan.json"]
    for group in plan["execution_groups"]:
        for name in group:
            cli("workflow", "extract", *common, "--step", name, "--parents-dir", steps, "--out", steps / (name + ".json"))
    observation, = json.loads((steps / "figure.json").read_bytes())["observations"]
    decision, = json.loads((steps / "primary.json").read_bytes())["observations"]
    assert observation["selector"]["row"] == {"cell_type": "Alpha", "pathway": TERM}
    assert decision["passed"] is False and baseline_q <= 0.01 < observation["value"] <= 0.05
    figure(dest / "figure-2a.svg", baseline_q, observation["value"])
    log = dest / "render.json"
    save(log, {"plan_id": plan["plan_id"], "output": "figure-2a.svg", "cell_type": "Alpha",
               "term": TERM, "baseline_q": baseline_q, "candidate_q": observation["value"]})
    run = dest / "receipt"
    receipt = cli("workflow", "capture", *common, "--steps-dir", steps, "--engine", "python",
                  "--engine-version", platform.python_version(), "--program", __file__, "--log", log,
                  "--artifacts-root", dest, "--artifact", "figure=figure-2a.svg", "--out", run)
    assert receipt == cli("workflow", "verify-run", "--workspace", path / "workspace", "--program", __file__,
                          "--log", log, "--run", run, "--expect", receipt["id"])
    bundle = cli("impact", "export", "--name", "release", "--include-artifacts", "--run", run, "--out", work / "handoff")
    verified = cli("impact", "verify", "--bundle", work / "handoff", "--expect", bundle["bundle_id"])
    assert len(verified["events"]) == 6 and verified["runs"] == {receipt["id"]: event["impact_id"]}
    save(work / "handoff.json", bundle)
    return bundle


def prepare(work):
    work.mkdir(mode=0o700, parents=True, exist_ok=False)
    root = work / "inputs"
    inputs(root)
    save(root / "dependencies.json", dependencies())
    env = {k: v for k, v in os.environ.items() if not k.startswith("BIOMOUNT_")}
    env.update(BIOMOUNT_MODE="offline", BIOMOUNT_LANG=os.environ.get("BIOMOUNT_LANG", "en"),
               BIOMOUNT_DATA_DIR=str(work / "data"),
               BIOMOUNT_CACHE_DIR=str(work / "cache"), BIOMOUNT_EGRESS_LEDGER=str(work / "ledger"))

    def cli(*args):
        raw = subprocess.check_output([sys.executable, "-m", "biomount", *map(str, args)], env=env)
        return json.loads(raw) if raw else None

    def source(name, tag, file):
        return cli("data", "install", name, "--release", tag, "--input", root / file,
                   "--source-url", URL + name, "--complete-release")

    source("ensembl-map", "a", "ensembl.tsv")
    source("reactome", "a", "reactome-a.tsv")
    study = ["--input", root / "study.json", "--source-url", URL + "rna"]
    cli("data", "import-rna", "--release", "a", *study)
    base = cli("freeze", "--project", root / "project.json", "--store", work / "store")["directory"]
    evidence = ["--snapshot", base, "--read-set", work / "reads.json", STUDY + "gsea.tsv",
                "--row", json.dumps({"cell_type": "Alpha", "pathway": TERM}), "--column", "q_value"]
    q = cli("evidence", "read", *evidence)
    for claim in ("figure-2a", "exploratory"):
        cli("evidence", "cite", *evidence, "--claim", claim)
    subprocess.run([sys.executable, "-m", "biomount", "evidence", "verify-reads", "--snapshot", base,
                    "--read-set", work / "reads.json", "--require-claims-from", root / "dependencies.json"],
                   env=env, stdout=subprocess.DEVNULL, check=True)
    figure(root / "figure-2a.svg", q)
    cli("impact", "register", "--name", "release", "--snapshot", base, "--artifacts-root", root,
        "--read-set", work / "reads.json", "--dependencies", root / "dependencies.json")
    source("reactome", "b", "reactome-b.tsv")
    cli("data", "refresh-rna", "--from", "a", "--release", "b", "--source-url", URL + "rna")
    cli("data", "use", "rna-studies", "a")
    cli("data", "use", "reactome", "a")
    # Leave the original input bytes intact so the registered analysis can also be rebuilt from scratch.
    altered = work / "coverage-gap"
    shutil.copytree(root, altered)
    gap(altered)
    reuse = cli("data", "import-rna", "--release", "gap", "--input", altered / "study.json",
                "--source-url", URL + "rna", "--reuse", "a")["reuse"]
    cli("data", "use", "rna-studies", "a")
    result = cli("impact", "verify", "--name", "release")
    events = result["events"]
    assert [e["tracking"]["cells-demo"] for e in events] == ["candidate", "accepted", "candidate"] + ["accepted"] * 3

    def steps(event):
        rows = csv.DictReader((Path(event["directory"]) / "steps.tsv").read_text().splitlines(), delimiter="\t")
        return {r["step"]: r["action"] for r in rows}

    affected = {"figure", "primary", "beta-pathways", "all-pathways"}
    for event in events[:3]:
        assert {name for name, action in steps(event).items() if action == "rerun"} == affected
        assert event["affected_outputs"] == event["affected_claims"] == 1
    assert steps(events[4]) == {name: "review" if name in {"beta", "beta-pathways", "all-pathways"} else "reuse"
                                for name in steps(events[0])}
    assert reuse["reused_groups"] == {"differential": 1, "gsea": 1}
    assert events[3]["actions"] == events[5]["actions"] == {"reuse": 8}
    result["handoff"] = handoff(work, events[0], cli, q)
    save(work / "events.json", result)
    return result


if __name__ == "__main__":
    sys.path.insert(0, str(SOURCE.parents[1]))
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    print(json.dumps(prepare(parser.parse_args().work.resolve()), indent=2))
