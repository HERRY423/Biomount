"""Build a deliberately synthetic offline panel. The generated measurements have no clinical meaning."""

import argparse
from pathlib import Path
import sys

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from biomount import claims, fragility, local, policy, snapshots, temporal, workflow
from biomount.config import CONFIG
from biomount.projects import Project, json_bytes


def release(root, month, *, private=False, omit=()):
    tag = f"synthetic-{month}"
    path = root / (tag + ".tsv")
    with path.open("w") as out:
        out.write("#AlleleID\tVariationID\tGeneSymbol\tAssembly\tChromosome\tPositionVCF\tReferenceAlleleVCF\t"
                  "AlternateAlleleVCF\tClinicalSignificance\tReviewStatus\tNumberSubmitters\tLastEvaluated\n")
        for i in range(1, 25):
            if i in omit:
                continue
            group = i <= 12
            width = 1 if group else 3
            changed = (i - 1 - width * (month - 1)) % 12 < width
            label = "Uncertain significance" if changed else "Likely pathogenic"
            review = "reviewed by expert panel" if group else "criteria provided, single submitter"
            out.write(f"{900000 + i}\t{i}\tHBB\tGRCh38\t11\t{5227000 + i}\tT\tA\t{label}\t{review}\t"
                      f"{6 if group else 1}\t-\n")
    local._install("clinvar-variants", tag, path, local.URLS["clinvar-variants"], None, False)
    project = Project.parse({"format": "biomount.project.v1", "assembly": "GRCh38", "name": "synthetic",
                             "genes": ["HBB"], "sample_derived": ["genes"] if private else []})
    return snapshots.freeze(root / "snapshots", project=project)["directory"]


def panel(root):
    rules, steps = [], []
    for i in range(1, 25):
        term = dict(record="gene/HBB/record.json", variation_id=i, field=claims.CLASS, op="in", value=["P", "LP"])
        name = f"synthetic-{i}"
        rules.append({"id": name, "all": [term]})
        steps.append(dict(id=f"task-{i}", depends=[{"claim": name, "field": claims.CLASS}],
                          outputs=[f"analysis/{i}.tsv"]))
    for branch in ("left", "right"):
        steps.append(dict(id=branch, after=["task-1"], outputs=[f"{branch}.tsv"]))
    steps.append(dict(id="combined", after=["left", "right"], outputs=["summary.tsv"]))
    (root / "rules.json").write_bytes(json_bytes(dict(format=claims.FORMAT, claims=rules)))
    (root / "dag.json").write_bytes(json_bytes(dict(format=workflow.DEPENDENCIES, steps=steps)))
    return ["--history", str(root / "history"), "--rules", str(root / "rules.json"),
            "--dependencies", str(root / "dag.json"), "--synthetic"]


def add(root, month, **kwargs):
    return temporal.ingest(root / "history", "snapshot", release(root, month, **kwargs),
                           f"2025-{month:02d}-01", until=f"2025-{month + 1:02d}-01")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True, help="new local directory")
    root = parser.parse_args().work.resolve()
    root.mkdir(mode=0o700, parents=True)
    CONFIG.data_dir = root / "data"
    CONFIG.cache_dir = root / "cache"
    CONFIG.ledger_path = str(root / "ledger")
    CONFIG.l0_snapshot = CONFIG.hgnc_tsv = CONFIG.clinvar_index = None
    with policy.mount("offline"):
        args = panel(root)
        for month in range(1, 7):
            add(root, month)
        return fragility.command([*args, "--out", str(root / "review")])


if __name__ == "__main__":
    raise SystemExit(main())
