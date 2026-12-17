"""End-to-end Visium GEX tests with a hand-checkable example and sparse re-encodings."""

import csv
import gzip
import json
from pathlib import Path
import shutil

import pytest

from biomount import policy, server, snapshots, workflow, workspace
from biomount.__main__ import main
from biomount.config import CONFIG
from biomount.fetch import LocalMiss
from biomount.local import spatial
from biomount.projects import Project, json_bytes
from biomount.readset import ReadSet
from biomount.snapshots import Snapshot, digest

EXAMPLE = Path(__file__).resolve().parents[1] / "examples/spatial-expression"
URL = "https://example.org/visium"
SECTION = "demo-section"
ROOT = f"spatial/{SECTION}/"
RECORD = ROOT + "record.json"
STUDY = Project.load(EXAMPLE / "project.json")


@pytest.fixture
def inputs(tmp_path, monkeypatch):
    for k in ("l0_snapshot", "hgnc_tsv", "clinvar_index"):
        monkeypatch.setattr(CONFIG, k, None)
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "ledger"))
    with policy.mount("offline"):
        yield shutil.copytree(EXAMPLE, tmp_path / "inputs")


def freeze(path, tag, project=STUDY, **kwargs):
    spatial.install([path / "section.json"], tag, URL)
    receipt = snapshots.freeze(path.parent / "store", project=project, use={spatial.DATASET: tag}, **kwargs)
    return Snapshot(receipt["directory"])


def call(name, **args):
    result = server.call_tool("spatial_" + name, {"section": SECTION, **args}, 3, project=STUDY)
    assert not result.get("isError"), result
    return result["structuredContent"]


def update(path, **opts):
    spec = json.loads((path / "section.json").read_bytes())
    spec.update(opts)
    (path / "section.json").write_bytes(json_bytes(spec))
    return spec


def change(path, name, old, new):
    target = path / name
    raw = target.read_text()
    assert old in raw
    target.write_text(raw.replace(old, new))


def test_visium_queries_contracts_and_boundaries(inputs, capsys):
    validator = pytest.importorskip("jsonschema").Draft202012Validator
    freeze(inputs, "v1")
    page = server.handle("tools/list", {}, [None], project=STUDY)
    second = server.handle("tools/list", {"cursor": page["nextCursor"]}, [None], project=STUDY)
    assert sorted(t["name"] for t in page["tools"] + second["tools"]) == sorted(server.TOOLS)
    with pytest.raises(server.RpcError):
        server.handle("tools/list", {"cursor": "unexpected"}, [None], project=STUDY)
    params = {"qc": {}, "spots": {"gene": "MBP"}, "neighbors": {"barcode": "C"},
              "expression": {"group": "region"}, "autocorrelation": {"gene": "g1"}}
    assert {t["name"] for t in page["tools"] if t["name"].startswith("spatial_")} == {"spatial_" + k for k in params}
    for name, args in params.items():
        schema = server.TOOLS["spatial_" + name].schema()
        assert schema["annotations"] == {"readOnlyHint": True, "openWorldHint": False,
                                         "destructiveHint": False, "idempotentHint": True}
        check = validator(schema["outputSchema"])
        for view in ("compact", "full"):
            result = call(name, view=view, with_provenance=True, **args)
            check.validate(result)
            assert result["provenance"]["data_versions"]["datasets"][spatial.DATASET]["release"] == "v1"
        if "format" in schema["inputSchema"]["properties"]:
            check.validate(call(name, format="tsv", **args))
    for args in ({"limit": True}, {"tissue": "both"}, {"bbox": "2,0,1,0"}, {"region": []},
                 {"limit": 1001}, {"offset": -1}, {"path": "/anything"}, {"build": "GRCh37"}):
        result = server.call_tool("spatial_spots", {"section": SECTION, **args}, 2, project=STUDY)
        assert result["isError"] and "invalid input" in result["content"][0]["text"]
    project = Project.parse({**STUDY.spec(), "spatial": ["other"]})
    for name, args in params.items():
        result = server.call_tool("spatial_" + name, {"section": SECTION, **args}, 2, project=project)
        assert result["_meta"]["biomount/status"] == "local_miss"
    assert main(["call", "--project", str(inputs / "project.json"), "spatial_expression",
                 "--section", SECTION, "--gene", "g1", "--region", "west", "--format", "tsv"]) == 0
    assert next(csv.DictReader(capsys.readouterr().out.splitlines(), delimiter="\t"))["gene_umi"] == "16"


def test_coverage_zero_missing_and_neighbor_geometry(inputs):
    freeze(inputs, "v1")
    qc = call("qc")["expression"]
    assert (qc["gex_features"], qc["mt_features"], qc["matrix_spots"]) == (4, 1, 7)
    assert qc["tissue_qc"] == {"spots": 7, "measured": 6, "missing": 1, "zero_depth": 1, "positive_depth": 5,
                               "total_umi": 50, "median_umi": 10, "median_detected_genes": 3}
    rows = {s["barcode"]: s for s in call("spots", gene="MBP")["results"]}
    assert (rows["A"]["x"], rows["A"]["y"], rows["A"]["gene_umi"], rows["A"]["cp10k"]) == (100, 50, 8, 8000)
    assert rows["A"]["mt_fraction"] == .1 and rows["C"]["gene_umi"] == rows["C"]["cp10k"] == 0
    assert rows["E"]["umi"] == rows["E"]["gene_umi"] == 0 and rows["E"]["cp10k"] is None
    assert rows["F"]["umi"] is rows["F"]["gene_umi"] is rows["F"]["cp10k"] is None
    assert "G" not in rows and call("spots", tissue="out")["results"][0]["barcode"] == "G"
    assert [r["barcode"] for r in call("spots", region="east", bbox="300,50,400,50")["results"]] == ["C", "D"]
    first = call("spots", limit=3)
    assert first["next_offset"] == 3 and first["total_matches"] == 7
    assert call("spots", offset=3)["results"][0]["barcode"] == "D"
    near = call("neighbors", barcode="C", gene="MBP")["results"]
    assert {s["barcode"] for s in near} == {"B", "D", "F"}
    assert near[0]["distance_px"] == 100 and near[0]["feature_id"] == "g1"
    assert {s["barcode"] for s in call("neighbors", barcode="C", tissue="all")["results"]} == {"B", "D", "F", "G"}
    for args in ({"gene":"ACTB"}, {"region":"none"}, {"barcode":"unknown"}):
        error = server.call_tool("spatial_spots", {"section": SECTION, **args}, None)
        assert error["_meta"]["biomount/status"] == "local_miss"


def test_expression_and_moran_denominators(inputs):
    freeze(inputs, "v1")
    gene, = call("expression", gene="MBP")["results"]
    assert gene["detection_fraction"] == .4 and gene["gene_umi"] == 16 and gene["pooled_cp10k"] == 3200
    regions = {r["region_id"]: r for r in call("expression", group="region", gene="g1")["results"]}
    assert set(regions) == {"east", "west", None}
    assert regions["west"]["pooled_cp10k"] == 8000 and regions["east"]["missing"] == 1
    # The connected positive-depth graph is A—B—C—D. H is isolated. Centered values are +,+,-,-.
    m = call("autocorrelation", gene="MBP")
    assert (m["n"], m["edges"], m["isolates"]) == (4, 3, 1)
    assert m["moran_i"] == pytest.approx(1/3)
    assert call("autocorrelation", gene="g3")["status"] == "constant"
    assert call("autocorrelation", gene="g3", region="west")["status"] == "too_few_spots"
    assert call("autocorrelation", gene="g3")["moran_i"] is None
    change(inputs, "positions.csv", "B,1,", "B,0,")
    change(inputs, "positions.csv", "D,1,", "D,0,")
    change(inputs, "regions.tsv", "B\twest\n", "")
    change(inputs, "regions.tsv", "D\teast\n", "")
    freeze(inputs, "isolated")
    assert call("autocorrelation", gene="MBP")["status"] == "no_edges"


def test_regions_with_unannotated_tissue_and_complete_key_grid(inputs, tmp_path):
    from biomount import row_evidence
    snapshot = freeze(inputs, "regional")
    record = json.loads(snapshot.read(RECORD)[1])
    key = {"region_id": "west", "feature_id": "g1"}
    choice = row_evidence.selector("spatial.regional_expression", key, "pooled_cp10k")
    assert row_evidence.resolve(snapshot, RECORD, record, choice)["value"] == 8000
    table = ROOT + "expression.tsv"
    reads = ReadSet(snapshot, tmp_path / "region-reads.json")
    for region, label in [("west", "reported"), ("", "unannotated")]:
        args = dict(row={**key, "region_id": region}, column="gene_umi")
        reads.deliver(table, len, **args)
        reads.cite(table, None, label, **args)
    assert set(reads.verified()["citations"]) == {"reported", "unannotated"}
    raw = b"".join(snapshot.read(table)[1].splitlines(keepends=True)[:-1])
    (snapshot.root / table).write_bytes(raw)
    snapshot.files[table].update(sha256=digest(raw), size=len(raw))
    record["tables_sha256"]["expression.tsv"] = digest(raw)
    with pytest.raises(ValueError, match="incomplete scientific"):
        row_evidence.resolve(snapshot, RECORD, record, choice)


def compare(a, b, tmp_path):
    folder = tmp_path / (a.id[:8] + "-" + b.id[:8])
    view = workspace.Workspace(folder, workspace.build(a.root, b.root, folder))
    report = view.verify(replay=True)
    plan = workflow.plan(view, json.loads((EXAMPLE / "dependencies.json").read_bytes()))
    return view, report, {k: v["action"] for k, v in plan["steps"].items()}


def test_reorder_gain_loss_and_equal_totals(inputs, tmp_path):
    cache = {}
    a = freeze(inputs, "v1", record_cache=cache)
    assert freeze(inputs, "v1", record_cache=cache).id == a.id
    for name in ("summary.md", "spots.tsv", "genes.tsv", "expression.tsv", "regions.tsv", "map.html"):
        uri = STUDY.prefix + ROOT + name
        payload = server.handle("resources/read", {"uri": uri}, [None], project=STUDY)["contents"][0]
        assert payload["text"].encode() == a.read(ROOT + name)[1]
    p = inputs / "baseline.mtx"
    lines = p.read_text().splitlines()
    matrix = "\n".join([*lines[:3], *reversed(lines[3:])]) + "\n"
    (inputs / "packed.gz").write_bytes(gzip.compress(matrix.encode()))
    change(inputs, "section.json", "baseline.mtx", "packed.gz")
    b = freeze(inputs, "repacked")
    _, report, plan = compare(a, b, tmp_path)
    assert report["evidence_equal"] and not report["archive_equal"] and set(plan.values()) == {"reuse"}
    change(inputs, "section.json", "packed.gz", "current.mtx")
    c = freeze(inputs, "v2")
    view, report, plan = compare(a, c, tmp_path)
    assert not report["evidence_equal"] and plan == {"geometry": "reuse", "gene-stats": "rerun", "region-stats": "rerun"}
    assert call("autocorrelation", gene="MBP")["moran_i"] == -1
    pointer = "/gene_stats/g1/moran_i"
    reads = ReadSet(a, tmp_path / "reads.json")
    reads.deliver(RECORD, len, pointer=pointer)
    reads.cite(RECORD, pointer, "mbp")
    deps = {"format":workflow.DEPENDENCIES, "steps":[
        {"id":"mbp", "depends":[{"claim":"mbp", "field":"spatial.expression"}]}]}
    selected = workflow.plan(view, deps, reads.path)
    result = workflow.extract(view, selected, "mbp")["observations"][0]
    assert result["pointer"] == pointer and result["value"] == -1
    queue = list(csv.DictReader(view.read("review/queue.tsv")[1].decode().splitlines(), delimiter="\t"))
    assert {r["evidence"] for r in queue} == {"spatial.expression", "spatial.regional_expression"}
    assert all(r["baseline_scope"] == r["current_scope"] == "field" for r in queue)
    assert "summary.md" in view.read(queue[0]["detail"])[1].decode()
    assert "Moran’s I" in view.read("review/README.md")[1].decode()
    assert "map.html" in view.read(queue[0]["detail"])[1].decode()
    undefined = {"format": workflow.DEPENDENCIES, "steps": [
        {"id": "mt", "depends": [{"record": RECORD, "field": "spatial.expression", "pointer": "/gene_stats/g3/moran_i"}]}]}
    assert workflow.plan(view, undefined)["steps"]["mt"]["action"] == "review"
    spec = update(inputs)
    spec.pop("expression_genes")
    for name in ("matrix", "barcodes", "features"):
        del spec["files"][name]
    (inputs / "section.json").write_bytes(json_bytes(spec))
    d = freeze(inputs, "geometry-only")
    _, report, plan = compare(c, d, tmp_path)
    assert report["summary"]["coverage"]["lost"] == 2 and plan["gene-stats"] == "review"
    assert compare(d, c, tmp_path)[1]["summary"]["coverage"]["gained"] == 2
    assert not call("qc").get("expression") and call("spots")["count"] == 7
    assert server.call_tool("spatial_expression", {"section": SECTION}, None)["_meta"]["biomount/status"] == "local_miss"


def test_annotation_context_and_privacy(inputs, tmp_path):
    a = freeze(inputs, "v1")
    change(inputs, "regions.tsv", "B\twest\nC\teast", "B\teast\nC\twest")
    b = freeze(inputs, "regions-swapped")
    assert compare(a, b, tmp_path)[2] == {"geometry":"reuse", "gene-stats":"reuse", "region-stats":"rerun"}
    update(inputs, region_vocabulary={"name":"demo", "release":"2"})
    c = freeze(inputs, "new-vocab")
    assert compare(b, c, tmp_path)[2]["region-stats"] == "review"
    update(inputs, expression_genes=["MBP"])
    d = freeze(inputs, "panel")
    assert compare(c, d, tmp_path)[2]["gene-stats"] == "review"
    update(inputs, frame="other")
    assert set(compare(d, freeze(inputs, "frame"), tmp_path)[2].values()) == {"review"}
    private = Project.parse({**STUDY.spec(), "sample_derived":["spatial"]})
    e = freeze(inputs, "private", private)
    for extra in ({"view": "compact"}, {"format": "tsv", "with_provenance": True}, {}):
        args = {"section": SECTION, **extra}
        assert server.call_tool("spatial_spots", args, None, project=private)["structuredContent"]["contains_sample_data"]
    change(inputs, "section.json", "baseline.mtx", "current.mtx")
    f = freeze(inputs, "private-new", private)
    view, report, _ = compare(e, f, tmp_path)
    raw = str(report) + "".join(view.read(p)[1].decode() for p in view.views if p.startswith("review/"))
    assert all(k not in raw for k in ("MBP", "demo-section", "west", "g1", "SNAP25"))
    redacted = freeze(inputs, "redacted", private, redact_sample=True)
    redacted.verify()
    assert not any(p.startswith("spatial/") for p in redacted.files)


def test_resealed_table_rejected(inputs):
    snap = freeze(inputs, "v1")
    path = ROOT + "spots.tsv"
    table = snap.root / path
    table.write_bytes(table.read_bytes().replace(b"100\t50", b"101\t50"))
    manifest = snap.manifest.copy()
    del manifest["snapshot_id"]
    manifest["files"][path]["sha256"] = digest(table.read_bytes())
    (snap.root / "manifest.json").write_bytes(json_bytes({**manifest, "snapshot_id": digest(json_bytes(manifest))}))
    moved = snap.root.rename(snap.root.parent / "modified")
    with pytest.raises(ValueError, match="spatial table"):
        Snapshot(moved).verify()


@pytest.mark.parametrize("name,old,new", [
    ("positions.csv", "B,1,0,2", "B,1,0,1"),
    ("features.tsv", "g2", "g1"), ("features.tsv", "SNAP25", "MBP"),
    ("barcodes.tsv", "C\n", "B\n"), ("barcodes.tsv", "C\n", "alien\n"),
    ("baseline.mtx", "5 7 ", "6 7 "), ("baseline.mtx", "2 1 8", "2 1 -1"),
    ("baseline.mtx", "2 1 8", "6 1 8"), ("baseline.mtx", "2 1 8", "2 0 8"),
    ("baseline.mtx", "2 1 8", "2 1 1.5"), ("baseline.mtx", "2 1 8", "3 1 8"),
    ("baseline.mtx", "2 1 8\n", ""), ("baseline.mtx", "integer", "real"),
    ("section.json", '"MBP"', '"unknown"'), ("section.json", '"MT-CO1"', '"g1"'),
    ("section.json", '"barcodes"', '"matrix_h5"')])
def test_invalid_expression_inputs(inputs, name, old, new):
    change(inputs, name, old, new)
    with pytest.raises(ValueError):
        spatial.install([inputs / "section.json"], "invalid", URL)
    assert not (CONFIG.data_dir / "manifest.json").exists()


def test_reordered_features_and_spot_coverage(inputs, tmp_path):
    a = freeze(inputs, "v1")
    change(inputs, "barcodes.tsv", "D\nC\nB\nA", "A\nB\nC\nD")
    change(inputs, "features.tsv", "g1\tMBP\tGene Expression\ng2\tSNAP25", "g2\tSNAP25\tGene Expression\ng1\tMBP")
    data = (inputs / "baseline.mtx").read_text().splitlines()
    converted = data[:3]
    for line in data[3:]:
        i, j, n = map(int, line.split())
        converted.append(f"{3-i if i < 3 else i} {5-j if j <= 4 else j} {n}")
    (inputs / "baseline.mtx").write_text("\n".join(converted) + "\n")
    b = freeze(inputs, "reordered")
    assert a.compare_content(b)["evidence_equal"]
    assert a.read(ROOT + "spots.tsv") == b.read(ROOT + "spots.tsv")
    change(inputs, "barcodes.tsv", "E\n", "")
    data = converted[:2] + [converted[2].replace("5 7 ", "5 6 ")] + [r.replace(" 7 ", " 6 ") for r in converted[3:]]
    (inputs / "baseline.mtx").write_text("\n".join(data) + "\n")
    c = freeze(inputs, "partial")
    _, report, plan = compare(a, c, tmp_path)
    assert plan["gene-stats"] == "review" and report["summary"]["coverage"]["lost"] == 2


def test_map_embeds_provider_text_as_data(inputs):
    marker = "</script><b>test</b>"
    change(inputs, "regions.tsv", "west", marker)
    snap = freeze(inputs, "map")
    page = snap.read(ROOT + "map.html")[1].decode()
    assert marker not in page and page.count("</script>") == 2
    data = json.loads(page.split('type="application/json">')[1].partition("</script>")[0])
    assert data["spots"][0][6] == marker and data["table"] == digest(snap.read(ROOT + "spots.tsv")[1])


def test_hdf5_and_mex_equivalence(inputs):
    h5py = pytest.importorskip("h5py")
    a = freeze(inputs, "mex")
    spec = update(inputs)
    files = spec["files"]
    features = list(csv.reader((inputs / files.pop("features")).read_text().splitlines(), delimiter="\t"))
    barcodes = (inputs / files.pop("barcodes")).read_text().splitlines()
    entries = (inputs / files.pop("matrix")).read_text().splitlines()[3:]
    coords = [list(map(int, s.split())) for s in entries]
    path = inputs / "matrix.h5"
    with h5py.File(path, "w") as f:
        m = f.create_group("matrix")
        m["shape"] = [len(features), len(barcodes)]
        m["barcodes"] = barcodes
        m["indices"] = [i-1 for i, j, n in coords]
        m["indptr"] = [sum(j <= col for i, j, n in coords) for col in range(len(barcodes) + 1)]
        m["data"] = [float(n) for i, j, n in coords]
        for k, name in enumerate(["id", "name", "feature_type"]):
            m["features/" + name] = [row[k] for row in features]
        m["features/genome"] = ["GRCh38"] * len(features)
    update(inputs, files={**files, "matrix_h5":"matrix.h5"})
    b = freeze(inputs, "h5")
    assert a.compare_content(b)["evidence_equal"]
    for name in ("spots.tsv", "genes.tsv", "regions.tsv", "expression.tsv"):
        assert a.read(ROOT + name) == b.read(ROOT + name)
    for key, invalid, error in [("data", .25, "integer"), ("features/genome", "mm10", "assembly"),
                                ("indptr", 1, "column pointers")]:
        with h5py.File(path, "r+") as f:
            col = f["matrix"][key]
            old = col[0]
            col[0] = invalid
        with pytest.raises(ValueError, match=error):
            spatial.install([inputs / "section.json"], "bad", URL)
        with h5py.File(path, "r+") as f:
            f["matrix"][key][0] = old


AFFINE = [[0.3, 0, 0.25], [0, -0.5, 12.125], [0, 0, 1]]
REGISTERED = {"target": "atlas", "units": "micrometer", "version": "v1", "affine": AFFINE}


def test_versioned_registration_query_citation_and_selective_replay(inputs, tmp_path):
    uri = STUDY.prefix + ROOT + "coordinates.tsv"
    freeze(inputs, "native")
    assert not STUDY.has_resource(uri)
    assert not any(r["uri"] == uri for r in STUDY.list_resources())
    with pytest.raises(LocalMiss, match="No registered coordinate frame"):
        from biomount.spatial_tools import query
        query(server.TOOLS["spatial_spots"], {"section": SECTION, "coordinates": "registered"})
    update(inputs, registration=REGISTERED, versions={"tissue_mask": "m1", "regions": "r1"})
    v1 = freeze(inputs, "registered")
    assert STUDY.has_resource(uri) and any(r["uri"] == uri for r in STUDY.list_resources())
    coord = ROOT + "coordinates.tsv"
    assert v1.read(coord)[1] == server.handle("resources/read", {"uri": uri}, [None], project=STUDY)["contents"][0]["text"].encode()
    assert v1.read(coord)[1].splitlines()[1] == b"A\t100\t50\t30.25\t-12.875"
    a = call("spots", coordinates="registered", bbox="30.24,-13,31,-12", gene="MBP")
    assert (a["count"], a["units"], a["frame"], a["registration_version"]) == (1, "micrometer", "atlas", "v1")
    assert a["results"][0]["x"] == 30.25 and a["results"][0]["gene_umi"] == 8
    b = call("neighbors", barcode="A", coordinates="registered")["results"][0]
    assert b["distance"] == 30 and "distance_px" not in b
    assert call("qc")["expression"]["moran_graph"]["edges"] == 3
    assert call("qc")["neighborhood"]["vertices"] == 8
    for bbox in ("0,nan,100,30", "0,1,inf,10"):
        assert server.call_tool("spatial_spots", {"section": SECTION, "bbox": bbox}, None)["isError"]
    reads = ReadSet(v1, tmp_path / "coords.json")
    reads.deliver(coord, len, row={"barcode": "A"}, column="registered_x")
    reads.cite(coord, None, "position", row={"barcode": "A"}, column="registered_x")
    deps = {"format": workflow.DEPENDENCIES, "steps": [
        {"id": "position", "depends": [{"claim": "position", "field": "spatial.registration"}]},
        {"id": "labels", "depends": [{"record": RECORD, "field": "spatial.region_version"}]},
        {"id": "grid", "depends": [{"record": RECORD, "field": "spatial.neighborhood"}]}]}
    changed = {**REGISTERED, "version": "v2", "affine": [[0.3, 0, 0.5], *AFFINE[1:]]}
    update(inputs, registration=changed)
    v2 = freeze(inputs, "moved")
    view, report, actions = compare(v1, v2, tmp_path)
    assert set(actions.values()) == {"reuse"}
    assert {i["evidence"] for i in report["items"] if i["material"]} == {"spatial.registration"}
    plan = workflow.plan(view, deps, reads.path)
    assert {k: v["action"] for k, v in plan["steps"].items()} == {"position": "rerun", "labels": "reuse", "grid": "reuse"}
    assert workflow.extract(view, plan, "position")["observations"][0]["value"] == 30.5
    update(inputs, registration={**changed, "units": "millimeter"})
    v3 = freeze(inputs, "units")
    view, _, actions = compare(v1, v3, tmp_path)
    assert set(actions.values()) == {"reuse"}
    assert workflow.plan(view, deps, reads.path)["steps"]["position"]["action"] == "review"
    update(inputs, registration=REGISTERED, versions={"regions": "r2", "tissue_mask": "m1"})
    change(inputs, "regions.tsv", "B\twest", "B\teast")
    v4 = freeze(inputs, "new-regions")
    view, _, actions = compare(v1, v4, tmp_path)
    assert actions == {"geometry": "reuse", "gene-stats": "reuse", "region-stats": "rerun"}
    plan = workflow.plan(view, deps, reads.path)
    assert plan["steps"]["position"]["action"] == "reuse" and plan["steps"]["labels"]["action"] == "rerun"


@pytest.mark.parametrize("change", [
    {"affine": [[1, 2, 0], [2, 4, 2], [0, 0, 1]]}, {"affine": [[1, 0, 1], [0, 1, 2], [0, 2, 1]]},
    {"affine": [[True, 0, 1], [0, 1, 2], [0, 0, 1]]}, {"affine": [[1, 0, float("nan")], [0, 1, 0], [0, 0, 1]]},
    {"target": "fixture-fullres"}, {"units": "unknown"}, {"version": ""}])
def test_invalid_registration_is_rejected(inputs, change):
    spec = update(inputs)
    with pytest.raises(ValueError):
        spatial.project({**spec, "registration": {**REGISTERED, **change}}, inputs)
    with pytest.raises(ValueError, match="image file"):
        spatial.project({**spec, "versions": {"image": "unverified"}}, inputs)
