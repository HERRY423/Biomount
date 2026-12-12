import copy
import gzip
import json
import shutil
from concurrent.futures import ThreadPoolExecutor

import pytest

from biomount import drift, policy, server, snapshots, workspace, workflow
from biomount.__main__ import main
from biomount.config import CONFIG
from biomount.local import spatial
from biomount.projects import Project, json_bytes
from biomount.readset import ReadSet, model_citations, selection
from biomount.snapshots import Snapshot, digest

PATH = "spatial/cortex/record.json"
URL = "https://example.org/spatial/series"
ROWS = ["α,1,0,0,15,3", "B,0,1,1,25,9", "C,1,2,0,35,4"]
SPEC = {"format": spatial.FORMAT, "id": "cortex", "section_identity": {"namespace": "fixture", "accession": "slide-7"},
        "assembly": "GRCh38", "reference": {"assembly": "GRCh38", "name": "ref", "release": "1.0"},
        "frame": "image-A", "pipeline_version": "test-1", "files": {"positions": "positions.csv", "scalefactors": "scale.json"}}


def inputs(root, rows=ROWS, **changes):
    root.mkdir(exist_ok=True)
    (root / "positions.csv").write_text("\n".join(rows) + "\n", encoding="utf-8")
    (root / "scale.json").write_text('{"spot_diameter_fullres":2, "tissue_hires_scalef":0.5, "tissue_lowres_scalef":0.1}')
    spec = {**copy.deepcopy(SPEC), **changes}
    desc = root / "section.json"
    desc.write_bytes(json_bytes(spec))
    return desc


@pytest.fixture
def panel(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "catalog")
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "ledger"))
    monkeypatch.setattr(CONFIG, "l0_snapshot", None)
    monkeypatch.setattr(CONFIG, "hgnc_tsv", None)
    monkeypatch.setattr(CONFIG, "clinvar_index", None)
    def create(tag, rows=ROWS, *, sample=False, redact=False, data=None, **changes):
        desc = inputs(tmp_path / tag, rows, **changes)
        for name, text in (data or {}).items():
            (desc.parent / name).write_text(text)
        spatial.install([desc], tag, URL)
        spec = Project.parse({"format": "biomount.project.v1", "name": "cortex-study", "assembly": "GRCh38",
                              "spatial": [changes.get("id", "cortex")], "sample_derived": ["spatial"] if sample else []})
        receipt = snapshots.freeze(tmp_path / "store", project=spec, use={spatial.DATASET: tag}, redact_sample=redact)
        return Snapshot(receipt["directory"])

    with policy.mount("offline"):
        yield create


def status(a, b):
    return {i["evidence"]: i["status"] for i in drift.compare(a, b)["items"]}


def test_spatial_scientific_identity_and_pins(panel, tmp_path):
    a = panel("base")
    b = panel("repack", [",".join(spatial.COLUMNS), *reversed(ROWS)])
    assert a.compare_content(b)["evidence_equal"] and a.id != b.id
    assert set(status(a, b).values()) == {"VERSION_ONLY"}
    obj = json.loads(a.read(PATH)[1])
    assert (obj["total_spots"], obj["tissue_spots"], obj["pixel_bounds_xy"]) == (3, 2, [[3, 9], [15, 35]])
    assert a.manifest["release_lock"]["datasets"][spatial.DATASET]["release"] == "base"
    assert a.verify() == a.id and main(["data", "verify", spatial.DATASET]) == 0
    assert main(["recheck", str(a.root), "--against", "current", "--use", spatial.DATASET + "=repack",
                 "--out", str(tmp_path / "monitor")]) == 0
    assert json.loads((tmp_path / "monitor/drift.json").read_bytes())["evidence_equal"]
    swapped = panel("swapped", [ROWS[0], ROWS[1].replace(",0,", ",1,", 1), ROWS[2].replace(",1,", ",0,", 1)])
    statuses = status(a, swapped)
    assert statuses["spatial.tissue_mask"] == "CHANGED" and statuses["spatial.tissue_spots"] == "VERSION_ONLY"
    assert statuses["spatial.geometry"] == "VERSION_ONLY"


def test_reference_frames_physical_sections_and_release_coverage(panel):
    a = panel("a")
    b = panel("b", frame="image-B")
    assert status(a, b)["spatial.frame"] == "IDENTITY_CHANGED" and status(a, b)["spatial.geometry"] == "NOT_COMPARABLE"
    other = panel("other", section_identity={"namespace": "another-collection", "accession": "slide-7"})
    assert status(a, other) == {"entity.match": "NOT_COMPARABLE"}
    rename = panel("alias", id="renamed-section")
    assert status(a, rename)["spatial.geometry"] == "VERSION_ONLY" and a.compare_content(rename)["evidence_equal"]
    r = panel("new-ref", reference={**SPEC["reference"], "release": "2"})
    assert status(a, r)["spatial.reference"] == "IDENTITY_CHANGED" and status(a, r)["spatial.tissue_spots"] == "NOT_COMPARABLE"
    unknown = panel("unknown", reference={**SPEC["reference"], "release": None})
    assert status(unknown, unknown)["spatial.reference"] == "NOT_COMPARABLE"
    asset = panel("asset", files={**SPEC["files"], "reference_fasta": "ref.fa"}, data={"ref.fa": ">test\nACGT\n"})
    assert status(a, asset)["spatial.reference"] == "NOT_COMPARABLE"


def test_region_vocabularies_and_sample_derived_views(panel, tmp_path):
    extras = {"files": {**SPEC["files"], "regions": "regions.tsv"},
              "data": {"regions.tsv": "barcode\tregion_id\nα\tprivate-region\n"},
              "region_vocabulary": {"name": "fixture-atlas", "release": "1"}}
    a = panel("old", sample=True, **extras)
    b = panel("new", sample=True, **{**extras, "region_vocabulary": {"name": "fixture-atlas", "release": "2"}})
    report = drift.compare(a, b)
    st = {r["evidence"]: r["status"] for r in report["items"]}
    assert st["spatial.region_vocabulary"] == "IDENTITY_CHANGED" and st["spatial.regions"] == "NOT_COMPARABLE"
    raw = json.dumps(report)
    for marker in ("private-region", "fixture-atlas", "cortex", "slide-7", "image-A"):
        assert marker not in raw
    redacted = panel("redacted", sample=True, redact=True, **extras)
    assert redacted.verify() == redacted.id and redacted.identifiers()["evidence_digest"] is None
    assert "private-region" not in str(redacted.manifest) and not any("cortex" in p for p in redacted.files)


@pytest.mark.parametrize("rows", [[], [ROWS[0], ROWS[0]], [ROWS[0], "Z,1,0,0,15,3"], ["A,2,1,1,1,1"], ["A,1,0,0,-15,3"]])
def test_invalid_visium_rows(tmp_path, rows):
    desc = inputs(tmp_path, rows)
    with pytest.raises(ValueError):
        spatial.project(json.loads(desc.read_bytes()), tmp_path)


def test_assets_and_gzip(tmp_path):
    desc = inputs(tmp_path)
    spec = json.loads(desc.read_bytes())
    original = spatial.project(spec, tmp_path)
    with gzip.open(tmp_path / "input.gz", "wb") as stream:
        stream.write((tmp_path / "positions.csv").read_bytes())
    spec["files"]["positions"] = "input.gz"
    repack = spatial.project(spec, tmp_path)
    assert original["geometry_sha256"] == repack["geometry_sha256"] and original["input_sha256"] != repack["input_sha256"]
    spec["files"]["positions"] = "../other.csv"
    with pytest.raises(ValueError, match="outside"):
        spatial.project(spec, tmp_path)


def test_mounted_portable_workspace_and_tamper(panel, tmp_path, monkeypatch, capsys):
    a, b = panel("a"), panel("b", [ROWS[0], "B,1,1,1,25,9", ROWS[2]])
    folder = tmp_path / "workspace"
    ident = workspace.build(a.root, b.root, folder)
    assert workspace.build(a.root, b.root, folder) == ident
    with pytest.raises(ValueError):
        workspace.build(b.root, a.root, folder)
    with pytest.raises(ValueError, match="immutable"):
        workspace.build(a.root, b.root, a.root / "oops")
    shutil.rmtree(tmp_path / "store")
    folder.rename(tmp_path / "moved")
    view = workspace.Workspace(tmp_path / "moved", ident)
    assert view.verify(replay=True)["summary"]["material"] == 2
    monkeypatch.setenv("BIOMOUNT_PROJECT", str(tmp_path / "no-project"))
    assert main(["read", "--workspace", str(view.root), "snapshots/baseline/" + PATH]) == 0
    assert json.loads(capsys.readouterr().out)["tissue_spots"] == 2
    assert server.handle("tools/list", {}, [None], snapshot=view)["tools"] == []
    for name in ("snapshots/baseline/" + PATH, "snapshots/current/" + PATH, "diff/changed.tsv", "workspace.json"):
        uri = view.prefix + name
        assert server.handle("resources/read", {"uri": uri}, [None], snapshot=view)["contents"][0]["text"].encode() == view.read(name)[1]
    assert main(["mount", str(tmp_path / "mnt"), "--workspace", str(view.root), "--with-biomcp"]) != 0
    (view.root / "diff/changed.tsv").write_text("edited")
    with pytest.raises(ValueError, match="digest"):
        view.verify()


def test_delivery_failure_unicode_ranges_and_concurrency(panel, tmp_path):
    snap = panel("read")
    reads = ReadSet(snap, tmp_path / "reads.json")
    _, raw = selection(snap, PATH, "/frame/id")
    def broken(_):
        raise BrokenPipeError()
    with pytest.raises(BrokenPipeError):
        reads.deliver(PATH, broken, pointer="/frame/id")
    assert next(iter(reads.load()["reads"].values()))["delivered"] == 0
    reads.deliver(PATH, len, pointer="/frame/id", start=0, end=2)
    with pytest.raises(ValueError, match="complete"):
        reads.cite(PATH, "/frame/id", "frame")
    reads.deliver(PATH, len, pointer="/frame/id", start=2, end=len(raw))
    reads.cite(PATH, "/frame/id", "frame")
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(lambda _: reads.deliver(PATH, len, pointer="/tissue_spots"), range(6)))
    value = reads.verified()
    assert len(value["citations"]["frame"]) == 2
    assert next(e for e in value["reads"].values() if e["selection"]["pointer"] == "/tissue_spots")["delivered"] == 6
    assert reads.path.stat().st_mode & 0o077 == 0
    with pytest.raises(ValueError, match="immutable"):
        ReadSet(snap, snap.root / "reads").deliver(PATH, len)
    value["reads"][next(iter(value["reads"]))]["selection"]["record_sha256"] = "0" * 64
    with pytest.raises(ValueError):
        reads.validate(value)


def test_model_receipts_do_not_credit_partial_or_unacknowledged_evidence(panel, tmp_path):
    snap = panel("model", frame="图像")
    raw = snap.read(PATH)[1]
    data, sha = raw.decode(), digest(raw)
    n = data.index("图")
    rows = [{"turn": i, "path": PATH, "sha256": sha, "length": len(data), "start": a, "end": b,
             "text_sha256": digest(data[a:b].encode())} for i, (a, b) in enumerate(((0, n+1), (n+1, len(data))))]
    receipt = {"format": "biomount.model-read-set.v1", "offset_unit": "unicode_codepoint", "snapshot_id": snap.id,
               "fetched": [{"turn": i, "operation": "read", "path": PATH, "sha256": sha, "bytes": len(raw)} for i in range(2)],
               "delivered": rows, "cited": [{"path": PATH, "field": "frame", "supported": True, "delivered_sha256": sha}]}
    assert "frame" in model_citations(snap, receipt)["citations"]
    path = tmp_path / "model.json"
    path.write_bytes(json_bytes(receipt))
    check = ["evidence", "verify-reads", "--snapshot", str(snap.root), "--read-set", str(path), "--require-claim", "frame"]
    assert main(check) == 0
    assert main(check + ["--require-claim", "other"]) != 0
    path.write_bytes(json_bytes({**receipt, "cited": [*receipt["cited"], {"field": "frame", "path": PATH, "supported": False}]}))
    assert main(check) != 0
    with pytest.raises(ValueError):
        model_citations(snap, {**receipt, "delivered": rows[:1]})
    with pytest.raises(ValueError):
        model_citations(snap, {**receipt, "fetched": []})


def test_selective_reanalysis_and_parent_binding(panel, tmp_path):
    a, b = panel("old"), panel("new", [ROWS[0], "B,1,1,1,25,9", ROWS[2]])
    folder = tmp_path / "w"
    workspace.build(a.root, b.root, folder)
    view = workspace.Workspace(folder)
    reads = ReadSet(a, tmp_path / "reads.json")
    reads.deliver(PATH, len, pointer="/tissue_spots")
    reads.cite(PATH, "/tissue_spots", "count")
    spec = {"format": workflow.DEPENDENCIES, "steps": [
        {"id": "mask", "depends": [{"claim": "count", "field": "spatial.tissue_spots"}]},
        {"id": "report", "after": ["mask"]},
        {"id": "frame", "depends": [{"entity": {"section_id": "cortex"}, "field": "spatial.frame"}]},
        {"id": "unknown", "depends": [{"record": PATH, "field": "spatial.regions"}]},
        {"id": "manual", "after": ["unknown", "mask"]}]}
    value = workflow.plan(view, spec, reads.path)
    assert {k: v["action"] for k, v in value["steps"].items()} == {
        "mask": "rerun", "report": "rerun", "frame": "reuse", "unknown": "review", "manual": "review"}
    assert value["execution_groups"] == [["mask", "report"]]
    reads.deliver(PATH, len, pointer="/scale")
    assert workflow.plan(view, spec, reads.path)["plan_id"] == value["plan_id"]
    with pytest.raises(ValueError):
        workflow.extract(view, value, "frame")
    with pytest.raises(ValueError):
        workflow.extract(view, value, "report")
    observed = workflow.extract(view, value, "mask")
    assert observed["observations"][0]["value"] == 3
    (tmp_path / "mask.json").write_bytes(json_bytes(observed))
    assert workflow.extract(view, value, "report", tmp_path)["parent_results_sha256"]["mask"] == digest(json_bytes(observed))
    observed["observations"][0]["value"] = 99
    (tmp_path / "mask.json").write_bytes(json_bytes(observed))
    with pytest.raises(ValueError, match="parent result"):
        workflow.extract(view, value, "report", tmp_path)
    spec["steps"][0]["after"] = ["report"]
    with pytest.raises(ValueError, match="cycle"):
        workflow.plan(view, spec, reads.path)


def test_replay_detects_resealed_derived_view(panel, tmp_path):
    a = panel("base")
    root = tmp_path / "view"
    workspace.build(a.root, a.root, root)
    path = "diff/not_comparable.tsv"
    raw = b"altered\n"
    (root / path).write_bytes(raw)
    manifest = json.loads((root / "workspace.json").read_bytes())
    old = manifest.pop("workspace_id")
    manifest["files"][path].update(sha256=digest(raw), size=len(raw))
    (root / "workspace.json").write_bytes(json_bytes({**manifest, "workspace_id": digest(json_bytes(manifest))}))
    with pytest.raises(ValueError, match="identity"):
        workspace.Workspace(root, old)
    with pytest.raises(ValueError, match="comparison"):
        workspace.Workspace(root).verify(replay=True)


def test_pointer_follows_stable_rows():
    a = {"records": [{"variation_id": 1, "value": 2}, {"variation_id": 2, "value": 2}]}
    with pytest.raises(ValueError, match="array offset"):
        workflow.pointer_pair(a, {"records": list(reversed(a["records"]))}, "/records/0/value")
    changed = copy.deepcopy(a)
    changed["records"][0]["value"] = 3
    assert workflow.pointer_pair(a, changed, "/records/0/value") == (2, 3)


def test_lost_coverage_stays_distinct_from_unknown_context(panel, tmp_path):
    a = panel("regions", files={**SPEC["files"], "regions": "region.tsv"}, data={"region.tsv": "barcode\tregion_id\nα\tlayer1\n"},
              region_vocabulary={"name": "atlas", "release": "1"})
    b = panel("without-regions", frame="B")
    folder = tmp_path / "view"
    workspace.build(a.root, b.root, folder)
    view = workspace.Workspace(folder)
    missing = view.read("diff/coverage_lost.tsv")[1].decode()
    assert "spatial.region_vocabulary" in missing and "spatial.regions" in missing and "spatial.geometry" not in missing
    assert "spatial.geometry" in view.read("diff/not_comparable.tsv")[1].decode()


def test_empty_region_assignments_require_review(panel):
    opts = {"region_vocabulary": {"name": "atlas", "release": "1"}, "files": {**SPEC["files"], "regions": "regions.tsv"}}
    a = panel("annotated", **opts, data={"regions.tsv": "barcode\tregion_id\nα\tROI1\n"})
    b = panel("empty", **opts, data={"regions.tsv": "barcode\tregion_id\n"})
    item = next(r for r in drift.compare(a, b)["items"] if r["evidence"] == "spatial.regions")
    assert item["coverage_lost"] and item["status"] == "NOT_COMPARABLE"
    assert status(b, b)["spatial.regions"] == "NOT_COMPARABLE"


def test_workspace_mixed_sensitivity_keeps_public_side_read_set_protected(panel, tmp_path, capsys):
    a = panel("original")
    b = panel("modified", [ROWS[0], "B,1,1,1,25,9", ROWS[2]], sample=True)
    folder = tmp_path / "mixed"
    workspace.build(a.root, b.root, folder)
    view = workspace.Workspace(folder)
    report = view.verify(replay=True)
    assert report["contains_sample_data"]
    contents = "".join(view.read(path)[1].decode() for path in view.views if path.startswith("review/"))
    assert all(s not in contents for s in ("cortex", "slide-7", "image-A", "original", "modified"))
    assert "2 → 3" not in contents
    i = next(i for i, item in enumerate(report["items"]) if item["evidence"] == "spatial.tissue_spots")
    output = tmp_path / "private-reads.json"
    opts = ["--workspace", str(folder), "--side", "baseline", "--read-set", str(output), "--item", str(i)]
    assert main(["evidence", "read", *opts]) == 0
    assert json.loads(capsys.readouterr().out) == 2
    assert main(["evidence", "cite", *opts, "--claim", "n"]) == 0
    assert json.loads(output.read_bytes())["contains_sample_data"] is True
    assert "cortex" not in output.read_text()
    spec = {"format": workflow.DEPENDENCIES, "steps": [
        {"id": "mask", "depends": [{"claim": "n", "field": "spatial.tissue_spots"}]}]}
    plan = workflow.plan(view, spec, output)
    assert plan["steps"]["mask"]["action"] == "rerun"
    result = workflow.extract(view, plan, "mask")
    assert result["contains_sample_data"] and result["observations"][0]["value"] == "recorded"


def test_claim_gate_requires_each_declared_citation(panel, tmp_path):
    snap = panel("gate")
    reads = ReadSet(snap, tmp_path / "gate.json")
    reads.deliver(PATH, len, pointer="/frame/id")
    deps = tmp_path / "dependencies.json"
    spec = {"format": workflow.DEPENDENCIES, "steps": [{"id": "report", "claims": ["figure"],
                                                        "depends": [{"claim": "frame", "field": "spatial.frame"}]}]}
    deps.write_bytes(json_bytes(spec))
    verify = ["evidence", "verify-reads", "--snapshot", str(snap.root), "--read-set", str(reads.path)]
    assert main(verify) == 0  # Integrity alone still works for an exploratory read.
    assert main(verify + ["--require-claim", "frame"]) != 0
    reads.cite(PATH, "/frame/id", "frame")
    assert main(verify + ["--require-claim", "frame"]) == 0
    assert main(verify + ["--require-claims-from", str(deps)]) != 0
    reads.cite(PATH, "/frame/id", "figure")
    assert main(verify + ["--require-claims-from", str(deps)]) == 0
    spec["steps"][0].update(claims=[], depends=[{"record": PATH, "field": "spatial.frame"}])
    deps.write_bytes(json_bytes(spec))
    assert main(verify + ["--require-claims-from", str(deps)]) != 0
