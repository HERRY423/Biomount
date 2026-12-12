"""Run with the spatialdata extra. Build the actual Zarr, then exercise the standard offline CLI."""

import json
from pathlib import Path
import runpy
import shutil

import pytest

from biomount import drift, policy, snapshots
from biomount.__main__ import main
from biomount.config import CONFIG
from biomount.local import spatial
from biomount.projects import Project

pytest.importorskip("spatialdata")
EXAMPLE = Path(__file__).resolve().parents[1] / "examples/spatial-expression/spatialdata_demo.py"
URL = "https://example.org/visium"
BASE = "spatial/demo-section/"


@pytest.fixture(scope="module")
def original(tmp_path_factory):
    path = tmp_path_factory.mktemp("synthetic") / "inputs"
    runpy.run_path(str(EXAMPLE))["build"](path)
    return path


@pytest.fixture
def store(tmp_path, original, monkeypatch):
    path = shutil.copytree(original, tmp_path / "input")
    for k in ("l0_snapshot", "hgnc_tsv", "clinvar_index"):
        monkeypatch.setattr(CONFIG, k, None)
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "registry")
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "ledger"))
    with policy.mount("offline"):
        yield path, json.loads((path / "spatialdata.json").read_bytes())


def test_real_store_and_equivalent_classic_visium(store, tmp_path, capsys):
    path, spec = store
    project = Project.load(path / "project.json")

    def freeze(name):
        assert main(["data", "import-spatial", "--input", str(path / (name + ".json")),
                     "--release", name, "--source-url", URL]) == 0
        capsys.readouterr()
        snap = snapshots.Snapshot(snapshots.freeze(tmp_path / "store", project=project)["directory"])
        snap.verify()
        return snap
    first, second = freeze("classic"), freeze("spatialdata")
    record = json.loads(second.read(BASE + "record.json")[1])
    assert record["input_adapter"]["storage"] == "csr_matrix" and len(record["input_sha256"]["spatialdata"]) == 64
    assert record["expression"]["moran_graph"]["edges"] == 3 and record["gene_stats"]["g1"]["gene_umi"] == 16
    assert record["expression"]["tissue_qc"]["missing"] == record["expression"]["tissue_qc"]["zero_depth"] == 1
    assert first.id != second.id and first.compare_content(second)["scientific_content_equal"]
    assert len(record["tables_sha256"]) == 7
    for name in record["tables_sha256"]:
        assert first.read(BASE + name) == second.read(BASE + name)
    assert not any(item["material"] for item in drift.compare(first, second)["items"])
    assert first.read(BASE + "coordinates.tsv")[1].splitlines()[1] == b"A\t100\t50\t30.25\t-12.875"
    # Analysis is independent of store paths and the optional SDK after import.
    shutil.rmtree(path / "section.zarr")
    assert main(["call", "--project", str(path / "project.json"), "spatial_spots", "--section", "demo-section",
                 "--coordinates", "registered", "--barcode", "A", "--gene", "MBP"]) == 0
    assert "30.25" in capsys.readouterr().out
    second.verify()


@pytest.mark.parametrize("kind", ["wrong-layer", "bad-frame", "bad-link", "duplicate", "disagree", "nonzero", "missing-layer"])
def test_refuse_wrong_count_frame_or_link(store, kind):
    import zarr
    path, spec = store
    table = zarr.open_group(path / "section.zarr", mode="r+", use_consolidated=False)["tables/rna"]
    if kind == "wrong-layer":
        spec["spatialdata"]["counts_layer"] = "X"
    elif kind == "bad-frame":
        spec["registration"]["target"] = "missing"
    elif kind == "bad-link":
        spec["spatialdata"]["shapes"] = "other"
    elif kind == "duplicate":
        table["obs/spot_id"][0] = table["obs/spot_id"][1]
    elif kind == "disagree":
        table["obsm/spatial"][0, 0] += 0.1
    elif kind == "nonzero":
        table["obs/measured"][0] = False
    else:
        spec["spatialdata"]["counts_layer"] = "../X"
    with pytest.raises(ValueError):
        spatial.project(spec, path)


def test_store_path_and_modification_checks(store, monkeypatch):
    from biomount.local import spatial_store
    path, spec = store
    with pytest.raises(ValueError, match="local SpatialData"):
        spatial.project({**spec, "files": {"spatialdata": "https://example.org/another.zarr"}}, path)
    link = path / "section.zarr" / "extra"
    link.symlink_to(path / "section.json")
    with pytest.raises(ValueError, match="self-contained"):
        spatial.project(spec, path)
    link.unlink()
    load = spatial_store.load

    def altered(*args):
        result = load(*args)
        link.write_text("later")
        return result
    monkeypatch.setattr(spatial_store, "load", altered)
    with pytest.raises(ValueError, match="changed during import"):
        spatial.project(spec, path)
