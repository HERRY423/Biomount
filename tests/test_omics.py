"""Real small selected RNA stores, spatial point graphs and integrity checks."""

import json
from pathlib import Path
import shutil

import pytest

from biomount import omics
from biomount.local import rna


def write(path, value):
    path.write_text(json.dumps(value), encoding="utf-8")
    return path


def points(root, method):
    (root / "table.tsv").write_text("point_id\tsample_id\tframe_id\na\t1\tF\nb\t1\tF\nc\t1\tF\nd\t2\tF\ne\t1\tG\n")
    (root / "xy.tsv").write_text("point_id\tx\ty\ne\t0\t0\nd\t0\t0\nc\t1\t0\nb\t-1\t0\na\t0\t0\n")
    registration = {"target": "atlas", "version": "v1", "source_units": "pixel", "units": "micrometer",
                    "affine": [[2, 0, 1], [0, 2, 0], [0, 0, 1]]}
    write(root / "transform.json", {"F": registration, "G": registration})
    return write(root / "spec.json", {"format": "biomount.points.v1", "neighbors": method,
                                      "files": {"table": "table.tsv", "coordinates": "xy.tsv",
                                                "transform": "transform.json"}})


@pytest.mark.parametrize("method,edges", [({"radius_um": 2}, ["ab", "ac", "ba", "ca"]),
                                           ({"k": 1}, ["ab", "ba", "ca"]), ({"radius_um": 1.99}, [])])
def test_registered_points(tmp_path, method, edges):
    pytest.importorskip("scipy")
    path, output = points(tmp_path, method), tmp_path / "out"
    image = tmp_path / "pyramid.bin"
    image.write_bytes(b"outside")
    summary = omics.project("graph", path, output)
    assert summary["groups"] == 3
    rows = (output / "edges.tsv").read_text().splitlines()[1:]
    assert rows == [f"{a}\t{b}\t2.0" for a, b in edges]
    image.write_bytes(b"changed")
    pin = summary["manifest_sha256"]
    assert omics.project("verify", path, output, pin)["verified"]
    with pytest.raises(ValueError, match="pin"):
        omics.project("verify", path, output, "0" * 64)
    for file in (tmp_path / "table.tsv", tmp_path / "xy.tsv", tmp_path / "transform.json", output / "edges.tsv"):
        original = file.read_bytes()
        file.write_bytes(original + b" ")
        with pytest.raises(ValueError, match="changed"):
            omics.project("verify", path, output, pin)
        file.write_bytes(original)


def test_registration_contract_and_local_files(tmp_path):
    output = tmp_path / "out"
    path = points(tmp_path, {"k": 1})
    reg = tmp_path / "transform.json"
    data = json.loads(reg.read_bytes())
    for key, bad in (("units", "pixel"), ("source_units", None), ("affine", [[0, 0, 0]] * 3)):
        write(reg, {**data, "F": {**data["F"], key: bad}})
        with pytest.raises(ValueError):
            omics.project("graph", path, output)
        assert not output.exists()
    alias = tmp_path / "outside"
    alias.symlink_to(reg)
    spec = json.loads(path.read_bytes())
    spec["files"]["coordinates"] = "outside"
    with pytest.raises(ValueError, match="link"):
        omics.project("graph", write(path, spec), output)


def study(root, kind, layer="counts"):
    return write(root / "spec.json", {"format": rna.FORMAT, "assay": "single-cell", "id": "cells",
                                      "study_identity": {"namespace": "test", "accession": "A"},
                                      "reference": {"name": "human", "assembly": "GRCh38", "release": "v1"},
                                      "pipeline_version": "fixture", "cell_vocabulary": {"name": "labels", "release": "1"},
                                      "files": {kind: "input." + kind},
                                      "object": {"layer": layer, "sample_id": "sample", "symbol": "sym",
                                                 **({"modality": "rna"} if kind == "h5mu" else {})}})


def object_data():
    ad = pytest.importorskip("anndata", minversion="0.12")
    import pandas as pd
    from scipy.sparse import csr_matrix
    obs = pd.DataFrame({"sample": ["s", "s", "t"], "donor_id": ["d", "d", "e"],
                        "condition": ["control", "control", "case"], "cell_type": ["B", "B", "T"],
                        "discard": ["unused"] * 3}, index=["c1", "c2", "c3"])
    var = pd.DataFrame({"sym": ["A", "B"]}, index=["g1", "g2"])
    table = ad.AnnData(obs=obs, var=var)
    table.layers["counts"] = csr_matrix([[1, 2], [0, 1], [3, 4]])
    return table


def store(root, kind, table):
    import anndata as ad
    if kind == "zarr":
        pytest.importorskip("zarr", minversion="3")
        with ad.settings.override(zarr_write_format=3):
            table.write_zarr(root / "input.zarr")
    else:
        md = pytest.importorskip("mudata")
        other = table[:, :1].copy()
        other.var_names = ["other-feature"]
        md.MuData({"rna": table, "other": other}).write_h5mu(root / "input.h5mu")


@pytest.mark.parametrize("kind", ["zarr", "h5mu"])
def test_counts_feed_existing_rna_import(tmp_path, kind):
    table = object_data()
    store(tmp_path, kind, table)
    path, output = study(tmp_path, kind), tmp_path / "out"
    summary = omics.project("rna", path, output)
    assert summary["nonzero"] == 5 and summary["layout"] == "csr_matrix"
    import anndata as ad
    projected = ad.read_h5ad(output / "counts.h5ad")
    assert projected.X.toarray().tolist() == [[1, 2], [0, 1], [3, 4]]
    assert "discard" not in projected.obs
    descriptor = json.loads((output / "study.json").read_bytes())
    record = rna.project(descriptor, output)
    assert record["design"] is None and record["input_adapter"]["kind"] == "h5ad"
    assert omics.project("verify", path, output, summary["manifest_sha256"])["verified"]
    bad = json.loads(path.read_bytes())
    bad["object"].pop("modality", None)
    bad["object"]["layer"] = "absent"
    with pytest.raises((KeyError, ValueError)):
        omics.project("rna", write(path, bad), tmp_path / "bad")
    assert not (tmp_path / "bad").exists()


def test_missing_and_invalid_counts(tmp_path):
    table = object_data()
    table.layers["counts"] = table.layers["counts"].toarray() * 0.5
    store(tmp_path, "zarr", table)
    source = study(tmp_path, "zarr")
    with pytest.raises(ValueError, match="integer"):
        omics.project("rna", source, tmp_path / "bad")
    (tmp_path / "input.zarr" / "link").symlink_to(source)
    with pytest.raises(ValueError, match="links"):
        omics.project("rna", source, tmp_path / "bad")


def test_missing_labels_and_oversized_axis(tmp_path):
    table = object_data()
    store(tmp_path, "zarr", table)
    source = study(tmp_path, "zarr")
    spec = json.loads(source.read_bytes())
    spec["object"]["condition"] = "missing_column"
    output = tmp_path / "bad"
    assert omics.command(["rna", str(write(source, spec)), "--out", str(output)]) == 2
    assert not output.exists()
    axis = tmp_path / "input.zarr" / "obs" / "_index" / "zarr.json"
    attrs = json.loads(axis.read_bytes())
    attrs["shape"] = [2**36]
    write(axis, attrs)
    with pytest.raises(ValueError, match="excessive"):
        omics.project("rna", study(tmp_path, "zarr"), output)
    assert not output.exists()


def test_external_h5mu_link_rejected_before_access(tmp_path):
    h5py = pytest.importorskip("h5py")
    with h5py.File(tmp_path / "input.h5mu", "w") as f:
        f.attrs["encoding-type"] = "mudata"
        f["mod"] = h5py.ExternalLink("unavailable.h5", "/")
    with pytest.raises(ValueError, match="external"):
        omics.project("rna", study(tmp_path, "h5mu"), tmp_path / "out")


@pytest.fixture
def registered_demo(tmp_path):
    pytest.importorskip("scipy")
    folder = Path(__file__).resolve().parents[1] / "examples" / "omics"
    return shutil.copytree(folder, tmp_path / "source") / "points.json"


def test_delaunay_fixture_isolation_and_tamper_replay(tmp_path, registered_demo):
    output = tmp_path / "tri"
    report = omics.project("graph", registered_demo, output)
    assert (report["points"], report["groups"], report["directed_edges"]) == (10, 3, 22)
    rows = [line.split("\t") for line in (output / "edges.tsv").read_text().splitlines()[1:]]
    undirected = ("AB", "BC", "CD", "DA", "BD", "EF", "FG", "GE", "HI", "IJ", "JH")
    assert {a + b for a, b, _ in rows} == set(undirected) | {b + a for a, b in undirected}
    assert ["A", "B", "2.0"] in rows and ["H", "I", "2.0"] in rows
    pin = report["manifest_sha256"]
    assert omics.project("verify", registered_demo, output, pin)["verified"]
    # A reordered TSV is still a different artifact, but replaying it must
    # reproduce the same geometry and edge order.
    coords = registered_demo.parent / "xy.tsv"
    head, *body = coords.read_text().splitlines()
    coords.write_text("\n".join([head, *reversed(body)]) + "\n")
    with pytest.raises(ValueError, match="changed"):
        omics.project("verify", registered_demo, output, pin)
    second = tmp_path / "second"
    omics.project("graph", registered_demo, second)
    assert (second / "edges.tsv").read_bytes() == (output / "edges.tsv").read_bytes()
    with (output / "manifest.json").open("ab") as stream:
        stream.write(b" ")
    with pytest.raises(ValueError, match="pin"):
        omics.project("verify", registered_demo, output, pin)


@pytest.mark.parametrize("fixture,error", [
    ("rectangle", "cocircular"), ("near-rectangle", "cocircular"), ("line", "degenerate"),
    ("pair", "three points"), ("limit", "exceeds max_neighbors"), ("invalid", "2..256"),
])
def test_delaunay_rejects_ambiguous_or_truncated_graph(tmp_path, registered_demo, fixture, error):
    if fixture in ("limit", "invalid"):
        spec = json.loads(registered_demo.read_bytes())
        spec["neighbors"]["delaunay"]["max_neighbors"] = 2 if fixture == "limit" else True
        write(registered_demo, spec)
    else:
        xy = registered_demo.parent / "xy.tsv"
        data = xy.read_text()
        if fixture == "line":
            data = data.replace("J\t2\t1.5", "J\t3\t0")
        elif fixture == "pair":
            data = data.replace("J\t2\t1.5", "")
            table = registered_demo.parent / "table.tsv"
            table.write_text(table.read_text().replace("J\ts1\tfield-2\n", ""))
        else:
            y = "3" if fixture == "rectangle" else "3.00000000000001"
            data = data.replace("D\t0\t2", f"D\t0\t{y}")
        xy.write_text(data.rstrip() + "\n")
    out = tmp_path / "out"
    with pytest.raises(ValueError, match=error):
        omics.project("graph", registered_demo, out)
    assert not out.exists()
