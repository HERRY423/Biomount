"""Offline, deterministic adversarial comparisons of selective and fresh RNA imports."""

import argparse
from collections import Counter
import json
from pathlib import Path
import shutil

from biomount import local, policy
from biomount.config import CONFIG
from biomount.local import rna
from biomount.projects import json_bytes
from biomount.snapshots import digest

SOURCE = Path(__file__).resolve().parent
URL = "https://example.invalid/synthetic/selective-check"
CASES = ("same", "reverse-cells", "reverse-features", "reverse-gmt", "alpha-counts", "beta-counts",
         "alpha-transfer", "alpha-symbol", "mapping", "gmt", "drop-term", "add-term", "new-library",
         "background", "selection", "gmt-and-counts", "rare-coverage", "donor-merge", "paired", "swapped-arms",
         "low-depth", "changed-seed", "changed-null", "interaction-flip", "new-pair", "sensitivity-threshold",
         "annotation-release", "pipeline", "reference", "confounding")


def _initial(root):
    spec = json.loads((SOURCE / "cells.json").read_bytes())
    spec.update(sensitivity={"leave_one_donor_out": True, "max_q": 0.05},
                interactions={"pairs": [{"id": "a-b", "left": "Alpha", "right": "Beta"}], "gsea": True},
                gsea={"min_size": 2, "max_size": 9, "permutations": 99, "seed": 9})
    root.mkdir(mode=0o700)
    for file in [*spec["files"].values(), "current.gmt"]:
        shutil.copyfile(SOURCE / file, root / file)
    return spec


def _change(name, spec, root):
    def rows(key):
        return [r.split("\t") for r in (root / spec["files"][key]).read_text().splitlines()]

    def write(key, data):
        (root / spec["files"][key]).write_text("".join("\t".join(r) + "\n" for r in data))

    if name.startswith("reverse-"):
        key = {"reverse-cells": "cells", "reverse-features": "counts", "reverse-gmt": "gmt"}[name]
        data = rows(key)
        write(key, data[::-1] if key == "gmt" else [data[0], *reversed(data[1:])])
    elif name.endswith("counts"):
        data = rows("counts")
        data[1][data[0].index("s01c" if name == "beta-counts" else "s01a")] = "141"
        write("counts", data)
        if name == "gmt-and-counts":
            spec["files"]["gmt"] = "current.gmt"
    elif name == "alpha-transfer":
        # Redistribute inside a library. Only the cell QC view should change.
        data = rows("counts")
        data[1][2:4] = ["4", "8"]
        write("counts", data)
    elif name == "alpha-symbol":
        data = rows("counts")
        data[1][1] = "RENAMED"
        write("counts", data)
    elif name == "mapping":
        data = rows("id_map")
        data[1][1], data[5][1] = data[5][1], data[1][1]
        write("id_map", data)
    elif name == "gmt":
        spec["files"]["gmt"] = "current.gmt"
    elif name == "drop-term":
        write("gmt", rows("gmt")[1:])
    elif name == "add-term":
        write("gmt", [*rows("gmt"), ["extra", "synthetic", "g01", "g04", "g10"]])
    elif name == "new-library":
        spec["gene_sets"]["release"] = "2"
    elif name == "background":
        write("background", rows("background")[:-2])
    elif name == "selection":
        spec["selection"]["max_q"] = 0.001
    elif name == "rare-coverage":
        spec["qc"]["min_cells"] = 2
    elif name == "donor-merge":
        data = rows("samples")
        data[2][1] = data[1][1]
        write("samples", data)
    elif name == "paired":
        data = rows("samples")
        for i in range(1, 6):
            data[i+5][1] = data[i][1]
        write("samples", data)
        spec["contrast"]["paired"] = True
    elif name == "swapped-arms":
        spec["contrast"].update(numerator="A", denominator="B")
    elif name == "low-depth":
        spec["contrast"]["min_total"] = 120
    elif name == "changed-seed":
        spec["gsea"]["seed"] = 77
    elif name == "changed-null":
        spec["gsea"]["permutations"] = 800
    elif name == "interaction-flip":
        spec["interactions"]["pairs"][0].update(left="Beta", right="Alpha")
    elif name == "new-pair":
        data = rows("cells")
        for row in data[1:]:
            if row[0].endswith("b"):
                row[2] = "Gamma"
        write("cells", data)
        spec["interactions"]["pairs"].append({"id": "b-c", "left": "Beta", "right": "Gamma"})
    elif name == "sensitivity-threshold":
        spec["sensitivity"]["max_q"] = 0.1
    elif name == "annotation-release":
        spec["cell_vocabulary"]["release"] = "2"
    elif name == "pipeline":
        spec["pipeline_version"] = "synthetic-counts-v2"
    elif name == "reference":
        spec["reference"]["release"] = "2"
    elif name == "confounding":
        data = rows("samples")
        write("samples", [data[0] + ["batch"], *[r + [r[2]] for r in data[1:]]])
    elif name != "same":
        raise ValueError(name)


def run(work):
    work.mkdir(mode=0o700, parents=True)
    CONFIG.data_dir, CONFIG.cache_dir, CONFIG.ledger_path = work / "data", work / "cache", str(work / "ledger")
    baseline = work / "baseline"
    (work / "inputs").mkdir(mode=0o700)
    spec = _initial(baseline)
    descriptor = baseline / "study.json"
    descriptor.write_bytes(json_bytes(spec))
    reports = {}
    groups, raw, fits, untested, attempted = Counter(), Counter(), Counter(), Counter(), Counter()
    with policy.mount("offline"):
        rna.install([descriptor], "base", URL)
        for name in CASES:
            root = work / "inputs" / name
            spec = _initial(root)
            _change(name, spec, root)
            full = rna.project(spec, root)
            descriptor = root / "study.json"
            descriptor.write_bytes(json_bytes(spec))
            receipt = rna.install([descriptor], name, URL, reuse="base")["reuse"]
            ds = local.load("rna-studies", name)
            local.verify(ds, rebuild=False)
            with local.pin_releases({"rna-studies": name}):
                record, tables = rna.study(spec["id"], spec["reference"]["assembly"])
                actual = {**record, "_tables": dict(tables)}
            groups.update(receipt["reused_groups"])
            raw.update(receipt["unadjusted_rows"])
            fits.update(receipt.get("reused_sensitivity_fits", {}))
            views = full["_tables"].keys() | actual["_tables"].keys()
            reports[name] = {**receipt, "tables": len(views),
                             "different_tables": sorted(k for k in views if full["_tables"].get(k) != actual["_tables"].get(k)),
                             "fresh_sha256": digest(json_bytes(full)), "selective_sha256": digest(json_bytes(actual)),
                             "untestable_groups": {k: sum(not g["tested"] for g in full[k]["groups"].values())
                                                   for k in ("differential", "sensitivity", "interactions", "enrichment",
                                                             "gsea", "interaction_gsea")}}
            untested.update(reports[name]["untestable_groups"])
            attempted.update({k: len(full[k]["groups"]) for k in reports[name]["untestable_groups"]})
    failed = [k for k, v in reports.items() if v["fresh_sha256"] != v["selective_sha256"]]
    result = {"format": "biomount.reuse-check.v1", "synthetic": True, "cases": len(reports),
              "tables": sum(r["tables"] for r in reports.values()), "reused_groups": dict(groups),
              "unadjusted_rows": dict(raw), "reused_sensitivity_fits": dict(fits),
              "untestable_groups": dict(untested), "total_groups": dict(attempted),
              "mismatched_imports": failed, "results": reports}
    (work / "results.json").write_bytes(json_bytes(result))
    if failed:
        raise ValueError(f"fresh and selective imports disagree in {failed}")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    result = run(parser.parse_args().work.resolve())
    print(json.dumps({k: v for k, v in result.items() if k != "results"}, indent=2))
