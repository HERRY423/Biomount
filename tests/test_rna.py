"""Post-count RNA workflows, stable analysis contexts, privacy and statistical invariants."""

import csv
import gzip
import json
import math
from pathlib import Path
import shutil
import xml.etree.ElementTree as ET

import pytest

from biomount import local, policy, rna_analysis, rna_stats, server, snapshots, workflow, workspace
from biomount.config import CONFIG
from biomount.local import rna
from biomount.projects import Project, json_bytes
from biomount.readset import ReadSet
from biomount.snapshots import Snapshot, digest

EXAMPLE = Path(__file__).resolve().parents[1] / "examples/rna"
PROJECT = Project.load(EXAMPLE / "project.json")
URL = "https://example.org/synthetic-rna"
ROOT = "transcriptome/cells-demo/"
RECORD = ROOT + "record.json"


@pytest.fixture
def inputs(tmp_path, monkeypatch):
    for k in ("l0_snapshot", "hgnc_tsv", "clinvar_index"):
        monkeypatch.setattr(CONFIG, k, None)
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "ledger"))
    with policy.mount("offline"):
        yield shutil.copytree(EXAMPLE, tmp_path / "inputs")


def install(inputs, tag="v1", cells="cells"):
    return rna.install([inputs / "bulk.json", inputs / (cells + ".json")], tag, URL)


def freeze(inputs, tag="v1", cells="cells", project=PROJECT, **opts):
    install(inputs, tag, cells)
    result = snapshots.freeze(inputs.parent / "store", project=project, use={rna.DATASET: tag}, **opts)
    snap = Snapshot(result["directory"])
    assert snap.verify() == snap.id
    return snap


def compare(inputs, a, b):
    dest = inputs.parent / (a.id[:8] + "-" + b.id[:8])
    view = workspace.Workspace(dest, workspace.build(a.root, b.root, dest))
    report = view.verify(replay=True)
    plan = workflow.plan(view, json.loads((inputs / "dependencies.json").read_bytes()))
    return view, report, {k: v["action"] for k, v in plan["steps"].items()}


def call(name, study="cells-demo", project=PROJECT, **kwargs):
    reply = server.call_tool(name, {"study": study, **kwargs}, None, project=project)
    assert not reply.get("isError"), reply
    return reply["structuredContent"]


def patch(inputs, filename, before, after):
    path = inputs / filename
    raw = path.read_text()
    assert before in raw
    path.write_text(raw.replace(before, after))


def test_contracts_pin_and_project_selection(inputs):
    validator = pytest.importorskip("jsonschema").Draft202012Validator
    cache = {}
    old = freeze(inputs, record_cache=cache)
    assert freeze(inputs, record_cache=cache).id == old.id
    local.verify(local.load(rna.DATASET, "v1"))
    install(inputs, "v2", "cells-current")
    with local.pin_releases({rna.DATASET: "v1"}):
        assert call("pathway_enrichment", pathway="module-one", direction="up", cell_type="Alpha")["results"][0]["hits"] == 4
    assert call("pathway_enrichment", pathway="module-one", direction="up", cell_type="Alpha")["results"][0]["hits"] == 3
    install(inputs, "v1")
    for filename in rna_analysis.VIEWS:
        uri = PROJECT.prefix + ROOT + filename
        response = server.handle("resources/read", {"uri": uri}, [None], project=PROJECT)["contents"][0]
        assert response["text"].encode() == old.read(ROOT + filename)[1]
    page = server.handle("tools/list", {}, [None], project=PROJECT)
    tools = {t["name"]: t for t in page["tools"] if "study" in t["inputSchema"]["properties"]}
    assert set(tools) == {"rna_qc", "rna_expression", "rna_differential", "scrna_cells", "scrna_composition", "pathway_enrichment"}
    ready = local.readiness(PROJECT)["tools"]
    subset = Project.parse({**PROJECT.spec(), "transcriptomes": ["bulk-demo"]})
    for name, schema in tools.items():
        assert ready[name][0] == ("PARTIAL" if name.startswith("scrna_") else "LOCAL")
        assert schema["annotations"] == {"readOnlyHint": True, "openWorldHint": False,
                                         "destructiveHint": False, "idempotentHint": True}
        check = validator(schema["outputSchema"])
        opts = [{"view": "compact"}, {}] + ([{"format": "tsv"}] if name != "rna_qc" else [])
        for kwargs in opts:
            response = call(name, with_provenance=True, **kwargs)
            check.validate(response)
            assert response["provenance"]["data_versions"]["datasets"][rna.DATASET]["release"] == "v1"
        err = server.call_tool(name, {"study": "cells-demo"}, None, project=subset)
        assert err["_meta"]["biomount/status"] == "local_miss"
    for params in ({"limit": False}, {"gene": []}, {"offset": -1}, {"limit": 1001}, {"build": "GRCh37"}, {"path": "x"}):
        err = server.call_tool("rna_expression", {"study": "cells-demo", **params}, None, project=PROJECT)
        assert err["isError"] and "invalid input" in err["content"][0]["text"]
    assert not Path(CONFIG.ledger_path).exists()


def test_cell_and_bulk_counts_missing_and_zero_are_distinct(inputs):
    install(inputs)
    qc = call("rna_qc")
    assert qc["qc"]["status_counts"] == {"ok": 29, "high_mt": 1}
    bad, = call("scrna_cells", barcode="bad01")["results"]
    assert bad["status"] == "high_mt" and bad["mt_fraction"] == 100/111
    one = call("scrna_composition", donor_id="d01", limit=1)
    assert one["next_offset"] == 1 and one["total_matches"] == 2
    assert one["results"][0]["cell_fraction"] == 2/3
    assert call("scrna_composition", donor_id="d01", offset=1)["results"][0]["cell_fraction"] == 1/3
    alpha, beta = call("rna_expression", gene="SYN01", donor_id="d10")["results"]
    assert alpha["raw_count"] == 80 and alpha["cpm"] == 1e6 * 80 / alpha["total_counts"]
    assert beta["status"] == "absent" and beta["raw_count"] is beta["cpm"] is None
    bulk, = call("rna_expression", "bulk-demo", gene="f01", donor_id="d01")["results"]
    assert bulk["raw_count"] == 60
    patch(inputs, "cells-counts.tsv", "f01\tSYN01\t6\t6", "f01\tSYN01\t0\t0")
    install(inputs, "zero")
    real, = call("rna_expression", gene="f01", donor_id="d01", cell_type="Alpha")["results"]
    assert real["raw_count"] == real["cpm"] == 0 and real["status"] == "ok"
    assert server.call_tool("scrna_cells", {"study": "bulk-demo"}, None)["_meta"]["biomount/status"] == "local_miss"


def test_exact_test_and_enrichment_families(inputs):
    install(inputs)
    for study, group in (("bulk-demo", "bulk"), ("cells-demo", "Alpha")):
        tested, = call("rna_differential", study, gene="f01", cell_type=group)["results"]
        assert tested["n_denominator"] == tested["n_numerator"] == 5
        assert tested["p_value"] == 2 / math.comb(10, 5)
        assert tested["q_value"] == pytest.approx(2/252 * 12/8)
        assert tested["delta_log2_cpm"] > 1 and tested["se"] > 0
        hits = call("pathway_enrichment", study, cell_type=group)
        assert len(hits["results"]) == 8
        rows = {(r["pathway"], r["direction"]): r for r in hits["results"]}
        full = rows["module-one", "up"]
        assert full["p_value"] == 1 / math.comb(12, 4)
        assert full["q_value"] == pytest.approx(3 / math.comb(12, 4))
        assert full["hit_ids"] == "g01;g02;g03;g04"
        assert rows["stable", "down"]["q_value"] == 1
        assert rows["unmeasured", "down"]["q_value"] is None
    all_rows = call("rna_expression", limit=1000)["results"]
    assert len(all_rows) == 240
    for start in (0, 3, 17, 20, 223, 252):
        assert call("rna_expression", offset=start, limit=29)["results"] == all_rows[start:start+29]
    beta = call("rna_differential", cell_type="Beta")
    assert all(r["se"] == 0 and r["q_value"] == 1 for r in beta["results"])


def test_technical_libraries_multiple_batches_and_too_few_donors(inputs):
    patch(inputs, "samples.tsv", "s02\td02", "s02\td01")
    install(inputs)
    unit, = call("rna_expression", donor_id="d01", cell_type="Alpha", gene="f01")["results"]
    assert unit["retained_units"] == 4 and unit["raw_count"] == 26
    assert call("rna_differential", gene="f01")["results"][0]["n_denominator"] == 4
    patch(inputs, "cells.json", '"min_cells": 1', '"min_cells": 3')
    install(inputs, "coverage")
    rows = call("rna_differential")["results"]
    assert all(r["status"] == "insufficient_donors" and r["p_value"] is r["q_value"] is None for r in rows)
    assert all(r["status"] == "no_background" for r in call("pathway_enrichment")["results"])
    path = inputs / "samples.tsv"
    lines = path.read_text().splitlines()
    path.write_text(lines[0] + "\tbatch\n" + "".join(line + "\t" + line[-1] + "\n" for line in lines[1:]))
    install(inputs, "batches")
    assert all(r["status"] == "multiple_batches" and r["p_value"] is None for r in call("rna_differential", "bulk-demo")["results"])


def test_paired_design_and_incomplete_pairs(inputs):
    for i in range(1, 6):
        patch(inputs, "samples.tsv", f"d{i+5:02}", f"d{i:02}")
    install(inputs)
    assert all(r["status"] == "repeated_donor" and r["p_value"] is None for r in call("rna_differential")["results"])
    patch(inputs, "cells.json", '"paired": false', '"paired": true')
    install(inputs, "paired")
    alpha, beta = call("rna_differential", gene="f01")["results"]
    assert alpha["p_value"] == 2/32 and alpha["n_numerator"] == 5
    assert beta["n_numerator"] == beta["n_denominator"] == 4
    assert call("rna_qc")["differential"]["groups"]["Beta"]["incomplete_pairs"] == 1
    assert "0.0625" in rna.study("cells-demo", "GRCh38")[1]["summary.md"]


def test_sampled_permutations_and_hypergeometric_support():
    for n, paired in ((9, False), (14, True)):
        labels, exact = rna_stats._labels(n, n, paired)
        assert not exact and len(labels) == 4095 and labels == rna_stats._labels(n, n, paired)[0]
        assert all(len(set(v)) == n for v in labels)
        if paired:
            assert all(len({j % n for j in v}) == n for v in labels)
        assert rna_stats._permutation([0] * n + [1] * n, n, labels, exact) >= 1/4096
    for population in range(1, 10):
        for members in range(population+1):
            for draws in range(population+1):
                for hits in range(min(draws, members)+1):
                    probability = sum(math.comb(members, k) * math.comb(population-members, draws-k)
                                      for k in range(hits, min(draws, members)+1)) / math.comb(population, draws)
                    assert rna_stats.upper_tail(population, members, draws, hits) == probability


def test_same_name_new_members_and_explicit_background(inputs):
    a = freeze(inputs)
    b = freeze(inputs, "new", "cells-current")
    view, report, actions = compare(inputs, a, b)
    assert {k for k, v in actions.items() if v != "reuse"} == {"cell-pathways", "pathway-plot"}
    assert actions["cell-pathways"] == actions["pathway-plot"] == "rerun"
    assert {i["evidence"] for i in report["items"] if i["material"]} == {"rna.gene_sets", "rna.enrichment"}
    assert a.read(ROOT + "differential.tsv") == b.read(ROOT + "differential.tsv")
    assert a.read(ROOT + "enrichment.svg") != b.read(ROOT + "enrichment.svg")
    for snapshot in (a, b):
        for chart in ("qc", "differential", "enrichment"):
            ET.fromstring(snapshot.read(ROOT + chart + ".svg")[1])

    def alpha(snapshot):
        lines = snapshot.read(ROOT + "enrichment.tsv")[1].decode().splitlines()
        return {(r["pathway"], r["direction"]): r for r in csv.DictReader(lines, delimiter="\t") if r["cell_type"] == "Alpha"}

    old, new = alpha(a), alpha(b)
    for key, q in ((("module-one", "up"), 0.2), (("module-two", "down"), 6/495)):
        assert float(old[key]["q_value"]) == pytest.approx(3/495)
        assert float(new[key]["q_value"]) == pytest.approx(q)
    assert old["module-two", "down"]["p_value"] == new["module-two", "down"]["p_value"]
    detail = view.read("review/by-entity/transcriptome-synthetic-cells-01.md")[1].decode()
    assert "3/4 · q=0.2" in detail and "enrichment.tsv" in detail
    reads = ReadSet(a, inputs.parent / "reads.json")
    pointer = "/gene_sets/members_sha256"
    reads.deliver(RECORD, len, pointer=pointer)
    reads.cite(RECORD, pointer, "modules")
    deps = {"format": workflow.DEPENDENCIES, "steps": [{"id": "sets", "depends": [{"claim": "modules", "field": "rna.gene_sets"}]}]}
    selected = workflow.plan(view, deps, reads.path)
    assert workflow.extract(view, selected, "sets")["observations"][0]["value"] == call("rna_qc")["gene_sets"]["members_sha256"]
    deps["steps"][0]["depends"][0]["field"] = "rna.expression"
    with pytest.raises(ValueError, match="RNA pointer"):
        workflow.plan(view, deps, reads.path)
    patch(inputs, "background.tsv", "g12\n", "")
    c = freeze(inputs, "subset", "cells-current")
    assert call("pathway_enrichment")["results"][0]["universe_size"] == 11
    assert "rna.background" in {i["evidence"] for i in compare(inputs, b, c)[1]["items"] if i["material"]}


def test_repacking_identity_context_and_privacy(inputs):
    a = freeze(inputs)
    raw = (inputs / "cells-counts.tsv").read_text().splitlines()
    packed = "\n".join([raw[0], *reversed(raw[1:])]) + "\n"
    (inputs / "packed.gz").write_bytes(gzip.compress(packed.encode()))
    patch(inputs, "cells.json", "cells-counts.tsv", "packed.gz")
    b = freeze(inputs, "packed")
    _, report, actions = compare(inputs, a, b)
    assert report["evidence_equal"] and not report["archive_equal"] and set(actions.values()) == {"reuse"}
    patch(inputs, "genes.gtf", "gene_name", "new_name")
    c = freeze(inputs, "gtf")
    assert compare(inputs, b, c)[2]["cell-differential"] == "review"
    private = PROJECT.spec()
    del private["sample_derived"]
    private = Project.parse(private)
    assert private.sample_derived == ("transcriptomes",)
    patch(inputs, "samples.tsv", "d01", "donor-sensitive-test")
    x = freeze(inputs, "private", project=private)
    assert call("scrna_cells", project=private, view="compact")["contains_sample_data"]
    y = freeze(inputs, "private-new", "cells-current", project=private)
    view, report, _ = compare(inputs, x, y)
    raw = str(report) + "".join(view.read(p)[1].decode() for p in view.views if p.startswith("review/"))
    assert all(k not in raw for k in ("donor-sensitive-test", "Alpha", "cells-demo", "module-one", "SYN01"))
    clean = freeze(inputs, "clean", project=private, redact_sample=True)
    assert not any(p.startswith("transcriptome/") for p in clean.files)


def test_tampered_table_cannot_be_resealed(inputs):
    snap = freeze(inputs)
    path = ROOT + "enrichment.tsv"
    table = snap.root / path
    table.write_bytes(table.read_bytes().replace(b"module-one", b"module-six"))
    manifest = snap.manifest.copy()
    del manifest["snapshot_id"]
    manifest["files"][path]["sha256"] = digest(table.read_bytes())
    (snap.root / "manifest.json").write_bytes(json_bytes({**manifest, "snapshot_id": digest(json_bytes(manifest))}))
    with pytest.raises(ValueError, match="transcriptome table"):
        Snapshot(snap.root.rename(snap.root.parent / "modified")).verify()


@pytest.mark.parametrize("file, old, new", [
    ("cells-counts.tsv", "f01\tSYN01\t6", "f01\tSYN01\t-1"),
    ("cells-counts.tsv", "f01\tSYN01\t6", "f01\tSYN01\t1.5"),
    ("cells-counts.tsv", "f02\t", "f01\t"), ("cells.tsv", "s01a", "s02a"),
    ("cells.tsv", "s02b", "unlisted"), ("samples.tsv", "s02\t", "s01\t"),
    ("map.tsv", "g02", "g01"), ("map.tsv", "f01", "missing"),
    ("background.tsv", "g02", "other"), ("baseline.gmt", "module-two", "module-one"),
    ("cells.json", '"paired": false', '"paired": 1'), ("cells.json", '"min_donors": 3', '"min_donors": 1'),
    ("cells.json", '"min_cells": 1', '"min_cells": true'), ("cells.json", "cells-counts.tsv", "../outside.tsv"),
    ("cells.json", '"denominator": "A"', '"denominator": "B"'), ("cells.json", '0.2', '1.1'),
    ("cells-counts.tsv", "MT-SYN", "OTHER"), ("cells.json", '"cell_vocabulary"', '"unknown"'),
    ("genes.gtf", "gene_id", "not_a_gene"),
])
def test_fail_closed_inputs(inputs, file, old, new):
    patch(inputs, file, old, new)
    with pytest.raises(ValueError):
        install(inputs)
    assert not local.active_versions()


def test_qc_only_ambiguous_symbols_and_escaped_chart(inputs):
    patch(inputs, "baseline.gmt", "module-one", "<script>test&")
    patch(inputs, "bulk-counts.tsv", "SYN01", "SYN02")
    spec = json.loads((inputs / "bulk.json").read_bytes())
    for k in ("selection", "contrast", "gene_sets"):
        del spec[k]
    for k in ("gmt", "background"):
        del spec["files"][k]
    (inputs / "bulk.json").write_bytes(json_bytes(spec))
    install(inputs)
    assert call("rna_qc", "bulk-demo")["design"] is None
    for tool, args in (("rna_expression", {"gene": "SYN02"}), ("rna_differential", {}), ("pathway_enrichment", {})):
        err = server.call_tool(tool, {"study": "bulk-demo", **args}, None)
        assert err["_meta"]["biomount/status"] == "local_miss"
    svg = rna.study("cells-demo", "GRCh38")[1]["enrichment.svg"]
    ET.fromstring(svg)
    assert "<script>" not in svg and "&lt;script&gt;" in svg


def sparse_inputs(inputs):
    spec = json.loads((inputs / "cells.json").read_text())
    rows = [r.split("\t") for r in (inputs / spec["files"].pop("counts")).read_text().splitlines()]
    barcodes = rows[0][2:]
    features = [(f, s, "Gene Expression") for f, s, *_ in rows[1:]] + [("f01", "antibody", "Antibody Capture")]
    entries = [(i, j, int(row[j + 2])) for j in range(len(barcodes)) for i, row in enumerate(rows[1:])]
    entries.append((12, 29, 9999))
    return spec, features, barcodes, entries


def test_mex_reencoding_adt_and_duplicate_coordinates(inputs):
    old = freeze(inputs)
    spec, features, barcodes, entries = sparse_inputs(inputs)
    spec["files"].update(features="features.tsv", barcodes="barcodes.tsv", matrix="matrix.mtx")
    (inputs / "features.tsv").write_text("".join("\t".join(r) + "\n" for r in features))
    (inputs / "barcodes.tsv").write_text("".join(b + "\n" for b in barcodes))
    (inputs / "matrix.mtx").write_text("%%MatrixMarket matrix coordinate integer general\n13 30 361\n" +
                                       "".join(f"{i+1} {j+1} {v}\n" for i, j, v in reversed(entries)))
    (inputs / "cells.json").write_bytes(json_bytes(spec))
    mex = freeze(inputs, "mex")
    assert old.compare_content(mex)["evidence_equal"]
    patch(inputs, "matrix.mtx", "13 30 9999", "1 1 0")
    with pytest.raises(ValueError, match="duplicate expression"):
        install(inputs, "bad-coordinate")


def test_hdf5_same_results(inputs):
    h5py = pytest.importorskip("h5py")
    spec, features, barcodes, entries = sparse_inputs(inputs)
    old = freeze(inputs)
    spec["files"]["matrix_h5"] = "counts.h5"
    (inputs / "cells.json").write_bytes(json_bytes(spec))
    with h5py.File(inputs / "counts.h5", "w") as handle:
        m = handle.create_group("matrix")
        m["shape"] = [len(features), len(barcodes)]
        m["barcodes"] = barcodes
        m["indices"] = [i for i, _, _ in entries]
        m["indptr"] = [sum(j < k for _, j, _ in entries) for k in range(len(barcodes)+1)]
        m["data"] = [v for _, _, v in entries]
        for i, k in enumerate(("id", "name", "feature_type")):
            m["features/" + k] = [r[i] for r in features]
    new = freeze(inputs, "hdf5")
    assert old.compare_content(new)["evidence_equal"]
    assert all(old.read(ROOT + name) == new.read(ROOT + name) for name in rna_analysis.VIEWS)


def test_incompatible_design_missing_and_stable_study_identity(inputs):
    a = freeze(inputs)
    patch(inputs, "cells.json", '"min_donors": 3', '"min_donors": 8')
    b = freeze(inputs, "lost")
    _, report, steps = compare(inputs, a, b)
    assert report["summary"]["coverage"]["lost"] >= 2 and steps["cell-differential"] == "review"
    patch(inputs, "cells.json", '"accession": "cells-01"', '"accession": "other-study"')
    c = freeze(inputs, "other")
    assert compare(inputs, b, c)[2]["cell-differential"] == "review"
    rna.install([inputs / "bulk.json"], "missing", URL)
    result = snapshots.freeze(inputs.parent / "store", project=PROJECT, allow_local_miss=True)
    missing = Snapshot(result["directory"])
    assert missing.verify() == missing.id and ROOT + "counts.tsv" not in missing.files
    assert compare(inputs, a, missing)[2]["cell-coverage"] == "review"
