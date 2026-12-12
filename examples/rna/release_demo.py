"""Synthetic release chain. No real database records, specimens or Internet access."""

import argparse
import csv
import json
import os
from pathlib import Path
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
    record = STUDY + "record.json"
    dep = {"field": "rna.gsea", "record": record, "row": {"cell_type": "Alpha", "pathway": TERM}}
    return {"format": "biomount.dependencies.v1", "steps": [
        *({"id": group.lower(), "depends": [{"record": record, "field": "rna.differential", "cell_type": group}]}
          for group in ("Alpha", "Beta")),
        {"id": "beta-pathways", "depends": [{"record": record, "field": "rna.gsea", "cell_type": "Beta"}]},
        {"id": "all-pathways", "depends": [{"record": record, "field": "rna.gsea"}]},
        {"id": "raw-p", "depends": [{**dep, "column": "p_value"}]},
        {"id": "figure", "outputs": ["figure-2a.svg"], "depends": [{**dep, "column": "q_value"}]},
        {"id": "primary", "claims": ["figure-2a"],
         "claim_text": {"figure-2a": f"图 2A 中 Alpha 的 {TERM} 满足预定的 q ≤ 0.01。"},
         "depends": [{"claim": "figure-2a", "field": "rna.gsea",
                      "predicate": {"op": "le", "column": "q_value", "value": 0.01}}]},
        {"id": "secondary", "claims": ["exploratory"],
         "claim_text": {"exploratory": f"Alpha 的 {TERM} 满足探索性阈值 q ≤ 0.05。"},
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


def prepare(work):
    work.mkdir(mode=0o700, parents=True, exist_ok=False)
    root = work / "inputs"
    inputs(root)
    save(root / "dependencies.json", dependencies())
    env = {k: v for k, v in os.environ.items() if not k.startswith("BIOMOUNT_")}
    env.update(BIOMOUNT_MODE="offline", BIOMOUNT_DATA_DIR=str(work / "data"),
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
    cli("evidence", "cite", *evidence, "--claim", "figure-2a")
    (root / "figure-2a.svg").write_text(
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 500 90">'
        '<rect width="500" height="90" fill="#f6fbfa"/><g fill="#133b41" font-family="sans-serif">'
        '<text x="20" y="30">2A · Alpha · synthetic GSEA</text>'
        f'<text x="20" y="64">{TERM}    q = {q:.5f}</text></g></svg>', encoding="utf-8")
    cli("impact", "register", "--name", "release", "--snapshot", base, "--artifacts-root", root,
        "--read-set", work / "reads.json", "--dependencies", root / "dependencies.json")
    source("reactome", "b", "reactome-b.tsv")
    cli("data", "refresh-rna", "--from", "a", "--release", "b", "--source-url", URL + "rna")
    cli("data", "use", "rna-studies", "a")
    cli("data", "use", "reactome", "a")
    gap(root)
    reuse = cli("data", "import-rna", "--release", "gap", *study, "--reuse", "a")["reuse"]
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
    save(work / "events.json", result)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    print(json.dumps(prepare(parser.parse_args().work.resolve()), indent=2))
