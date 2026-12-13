import hashlib
import json
from argparse import Namespace

import pytest

from biomount import clinvar_delta, clinvar_variants, local
from biomount.__main__ import main
from biomount.config import CONFIG
from biomount.execution import digest


@pytest.fixture(autouse=True)
def isolate(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    monkeypatch.setattr("biomount.fetch._http", lambda *_: pytest.fail("delta must run offline"))


def install(tmp_path, tag, records, *, complete=False, with_vcv=True):
    path = tmp_path / (tag + ".tsv")
    rows = ["\t".join(clinvar_variants.COLUMNS) + ("\tVCV" if with_vcv else "")]
    for vid, build, rev in records:
        status = "reviewed by expert panel" if rev == 1 else "unknown review level"
        row = [vid, vid + 10, "GRCh" + str(build), "1", 100 + vid, "A", "G", "Benign", status, 1, "-", "A"]
        if with_vcv:
            row.append(f"VCV{vid:09d}.{rev}")
        rows.append("\t".join(map(str, row)))
    path.write_text("\n".join(rows) + "\n")
    return local._install("clinvar-variants", tag, path, local.URLS["clinvar-variants"], None, False, complete)


def run(out, assembly="GRCh38"):
    return clinvar_delta.run_delta(Namespace(baseline="old", current="new", assembly=assembly, out=out))


def test_scoped_ordered_delta_checks_release_wide_presence(tmp_path):
    old = install(tmp_path, "old", [(8, 38, 1), (6, 38, 1), (4, 38, 1), (2, 37, 1), (3, 38, 1)], complete=True)
    new = install(tmp_path, "new", [(6, 38, 2), (4, 38, 1), (3, 37, 1), (2, 38, 1), (1, 38, 1)], complete=True)
    active = local.active_versions()
    out = tmp_path / "comparison"
    report = run(out)
    assert json.loads((out / "manifest.json").read_bytes()) == report == run(tmp_path / "replay")
    assert report["baseline"]["files"] == old["files"]
    assert report["current"]["index_sha256"] == new["index"]["sha256"]
    assert report["delta_id"] == digest({k: v for k, v in report.items() if k != "delta_id"})
    data = (out / "delta.jsonl").read_bytes()
    assert report["delta_sha256"] == hashlib.sha256(data).hexdigest()
    assert report["summary"] == {k: 1 for k in (
        "added", "current_only", "baseline_only", "removed", "changed", "unchanged"
    )}
    rows = [json.loads(line) for line in data.splitlines()]
    assert [(row["variation_id"], row["change"]) for row in rows] == [
        (1, "added"), (2, "current_only"), (3, "baseline_only"), (6, "changed"), (8, "removed")
    ]
    assert rows[3]["before"]["stars"] == 3
    assert rows[3]["changed_fields"] == ["review_status", "stars", "vcv"]
    assert rows[3]["after"]["stars"] is None and rows[3]["after"]["vcv"] == "VCV000000006.2"
    assert run(tmp_path / "other", "GRCh37")["summary"]["removed"] == 0
    assert local.active_versions() == active


def test_partial_releases_never_imply_new_or_removed_ids(tmp_path, capsys):
    install(tmp_path, "old", [(7, 38, 1)], with_vcv=False)
    install(tmp_path, "new", [(9, 38, 1)], with_vcv=False)
    out = tmp_path / "partial"
    assert main(["advisory", "delta", "--baseline", "old", "--current", "new", "--out", str(out)]) == 0
    report = json.loads(capsys.readouterr().out)
    assert report["summary"] == dict(current_only=1, baseline_only=1, unchanged=0, changed=0, added=0, removed=0)
    assert not report["current"]["complete_release"]
    with pytest.raises(ValueError, match="no records"):
        run(tmp_path / "missing-assembly", "GRCh37")
    with pytest.raises(ValueError, match="new private"):
        run(out)
    with pytest.raises(ValueError, match="new private"):
        run(CONFIG.data_dir / "drift" / "private")


def test_identical_rows_and_damaged_inputs(tmp_path):
    for tag in ("old", "new"):
        install(tmp_path, tag, [(1, 38, 1)], with_vcv=False)
    out = tmp_path / "identical"
    assert run(out)["summary"]["unchanged"] == 1
    assert (out / "delta.jsonl").read_bytes() == b""
    current = local.load("clinvar-variants", "new")
    (current.directory / "source.tsv").write_bytes(b"changed")
    with pytest.raises(ValueError, match="digest mismatch"):
        run(tmp_path / "corrupt")
    assert not (tmp_path / "corrupt").exists()


def test_failed_stream_does_not_leave_a_partial_release(tmp_path, monkeypatch):
    for tag in ("old", "new"):
        install(tmp_path, tag, [(1, 38, 1)])

    def interrupted(output, *_):
        output.write(b"unfinished")
        raise OSError("write interrupted")

    monkeypatch.setattr(clinvar_delta, "_write", interrupted)
    with pytest.raises(OSError, match="write interrupted"):
        run(tmp_path / "failed")
    assert not (tmp_path / "failed").exists()
