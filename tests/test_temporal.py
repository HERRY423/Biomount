"""Independent valid-time and transaction-time cutoffs for archived evidence."""

import gzip
import json
from pathlib import Path

import pytest

from biomount import brief_cli, execution, temporal as t
from biomount.projects import json_bytes
from biomount.snapshots import digest

ROOT = Path(__file__).resolve().parents[1]
SAMPLE = next((ROOT / "sample").glob("*/manifest.json")).parent
XML = ROOT / "examples/hybrid-discovery/local/clinvar-2.xml.gz"
KEY = "VCV000018088"
DAY = "2021-05-10"
RECORD = "gene/HBB/record.json"


@pytest.fixture
def archive(tmp_path, monkeypatch):
    # No public CLI accepts this clock. These dates only model transaction order.
    clock = ["2025-03-01T12:00:00.000001Z"]
    monkeypatch.setattr(t, "_now", lambda: clock[0])
    monkeypatch.setattr("biomount.fetch._http", lambda *_: pytest.fail("unexpected network"))
    return tmp_path / "history", clock


def provider(tmp_path, review, version, key=1):
    path = tmp_path / f"{version}.xml"
    path.write_text(f'<ClinVarVariationRelease ReleaseDate="2025-02-01"><VariationArchive '
                    f'Accession="VCV{key:09d}" Version="{version}" VariationID="{key}">'
                    '<RecordStatus>current</RecordStatus><ClassifiedRecord><Classifications>'
                    f'<GermlineClassification><ReviewStatus>{review}</ReviewStatus></GermlineClassification>'
                    '</Classifications></ClassifiedRecord></VariationArchive></ClinVarVariationRelease>')
    return path


def test_late_arrival_correction_and_historical_delivery(archive, tmp_path):
    store, clock = archive
    raw = provider(tmp_path, "practice guideline", 1)
    v1 = t.ingest(store, "clinvar", raw, until="2025-03-01")
    assert v1.basis == "clinvar-release-date" and v1.effective == "2025-02-01"
    assert t.ingest(store, "clinvar", raw, until=v1.until) == v1
    assert not t.history(store, "clinvar", known_at="2025-03-01T12:00:00Z")
    key, day = "VCV000000001", "2025-02-03"
    assert t.as_of(store, "clinvar", key, day, known_at=day)["status"] == "not_known"
    assert t.as_of(store, "clinvar", key, day)["fields"]["review_stars"] == 4
    assert t.as_of(store, "clinvar", key, v1.until)["status"] == "gap"
    assert t.as_of(store, "clinvar", KEY, day)["status"] == "missing_record"
    receipt = tmp_path / "receipt"
    with pytest.raises(ValueError, match="full byte"):
        t.deliver(store, "clinvar", key, day, receipt, lambda block: len(block) - 1)
    assert not receipt.exists()
    clock[0] = "2025-03-02T11:02:03.000000Z"
    token = t.deliver(store, "clinvar", key, day, receipt, len)
    assert json.loads(receipt.read_bytes())["delivered"] == clock[0]
    clock[0] = "2025-03-03T11:02:03.000000Z"
    changed = provider(tmp_path, "reviewed by expert panel", 2)
    v2 = t.ingest(store, "clinvar", changed, until=v1.until, correct=[v1.release_id])
    assert t.history(store, "clinvar", known_at=v1.known) == [v1]
    assert t.history(store, "clinvar") == [v2]
    assert t.as_of(store, "clinvar", key, day)["fields"]["review_stars"] == 3
    assert t.as_of(store, "clinvar", key, day, known_at=v1.known)["fields"]["review_stars"] == 4
    assert t.verify(store, receipt=receipt, expect=v2.release_id)["receipt_id"] == token
    with pytest.raises(ValueError, match="unexpected timeline head"):
        t.verify(store, expect=v1.release_id)
    clock[0] = "2025-03-04T11:02:03.000000Z"
    with pytest.raises(ValueError, match="active releases"):
        t.ingest(store, "clinvar", raw, correct=[v1.release_id])


def test_conflict_and_explicit_resolution(archive, tmp_path):
    store, clock = archive
    first = t.ingest(store, "clinvar", XML, DAY)
    second_path = tmp_path / "new.xml"
    second_path.write_bytes(gzip.decompress(XML.read_bytes()).replace(b'Version="2"', b'Version="3"', 1))
    clock[0] = "2025-03-02T12:00:00.000000Z"
    second = t.ingest(store, "clinvar", second_path, DAY)
    conflict = t.as_of(store, "clinvar", KEY, DAY)
    assert conflict["status"] == "conflict" and "fields" not in conflict
    with pytest.raises(ValueError, match="conflicting"):
        t.history(store, "clinvar")
    with pytest.raises(ValueError, match="conflict"):
        t.deliver(store, "clinvar", KEY, DAY, tmp_path / "receipt", len)
    clock[0] = "2025-03-03T12:00:00.000000Z"
    corrected = t.ingest(store, "clinvar", second_path, DAY, correct=[first.release_id, second.release_id])
    assert t.history(store, "clinvar") == [corrected]
    assert t.as_of(store, "clinvar", KEY, DAY, known_at=second.known)["status"] == "conflict"


def test_views_read_set_and_replay(archive, tmp_path):
    store, clock = archive
    when = "2025-03-01"
    version = t.ingest(store, "snapshot", SAMPLE, when, sha256=SAMPLE.name)
    assert version.sha256 == SAMPLE.name and version.until == "2025-03-02"
    assert version.assembly == "GRCh38" and dict(version.records())[RECORD] == json.loads((SAMPLE / RECORD).read_bytes())
    clock[0] = "2025-03-03T10:00:00.000000Z"
    view, receipt = tmp_path / "view", tmp_path / "read.json"
    ident = t.view(store, "snapshot", RECORD, [when, "2025-03-02"], view)
    relative = f"project/{version.project}/{RECORD}"
    active = view / f"@known:{when}" / relative
    assert json.loads(active.read_bytes())["status"] == "observed"
    diff = view / f".diff/@{when}..@2025-03-02" / relative
    assert json.loads(diff.read_bytes())["status"] == "undetermined"
    assert not receipt.exists()
    t.deliver(store, "snapshot", RECORD, when, receipt, len)
    data = json.loads(receipt.read_bytes())
    assert data["payload_sha256"] == digest((SAMPLE / RECORD).read_bytes())
    assert t.verify(store, view=view, receipt=receipt)["view_id"] == ident["view_id"]
    read, = data["read_set"]["reads"].values()
    read["delivered"] = 0
    data.pop("receipt_id")
    data["receipt_id"] = execution.digest(data)
    receipt.write_bytes(json_bytes(data))
    with pytest.raises(ValueError, match="incomplete"):
        t.verify(store, receipt=receipt)
    active.write_bytes(b"{}")
    with pytest.raises(ValueError, match="replay"):
        t.verify(store, view=view)


def test_source_dates_explicit_bounds_and_integrity(archive, tmp_path):
    store, clock = archive
    raw = provider(tmp_path, "practice guideline", 1)
    with pytest.raises(ValueError, match="ReleaseDate"):
        t.ingest(store, "clinvar", raw, "2025-01-01")
    with pytest.raises(ValueError, match="postdates"):
        t.ingest(store, "clinvar", XML, "2015-05-10")
    with pytest.raises(ValueError, match="digest"):
        t.ingest(store, "clinvar", XML, DAY, sha256="0" * 64)
    for start, end in (("2026-02-01", None), (DAY, DAY)):
        with pytest.raises(ValueError):
            t.ingest(store, "clinvar", XML, start, until=end)
    v = t.ingest(store, "clinvar", XML, DAY)
    assert not t.history(store, "clinvar", known_at=DAY)
    with pytest.raises(ValueError):
        t.as_of(store, "clinvar", KEY, "2100-12-01")
    with pytest.raises(ValueError):
        t.as_of(store, "clinvar", "../bad", DAY)
    v.path.write_bytes(b"altered")
    with pytest.raises(ValueError, match="digest mismatch"):
        t.as_of(store, "clinvar", KEY, DAY)


def test_cli_views_and_receipt(archive, tmp_path, capsys):
    store, _ = archive
    def cli(action, *args):
        return brief_cli.main(["claim", "timeline", action, "--store", str(store), *args])
    args = ["--source", "clinvar"]
    assert cli("ingest", *args, "--input", str(XML), "--effective", DAY) == 0
    head = json.loads(capsys.readouterr().out)["release_id"]
    out, rec = tmp_path / "out", tmp_path / "receipt.json"
    args += ["--key", KEY, "--at", DAY]
    assert cli("view", *args, "--at", "2021-05-11", "--out", str(out)) == 0
    assert json.loads((out / f"@{DAY}/clinvar/{KEY}/record.json").read_bytes())["status"] == "observed"
    assert json.loads((out / f"@known:{DAY}/clinvar/{KEY}/record.json").read_bytes())["status"] == "not_known"
    capsys.readouterr()
    assert cli("read", *args, "--receipt", str(rec)) == 0
    assert json.loads(capsys.readouterr().out)["vcv"] == KEY + ".2"
    assert cli("verify", "--expect", head, "--view", str(out), "--receipt", str(rec)) == 0
    assert cli("read", *args, "--known-at", DAY, "--receipt", str(tmp_path / "no")) == 2
    assert not (tmp_path / "no").exists()


def test_provider_tables_share_one_clock_without_cross_source_lookups(archive, tmp_path):
    from examples.observatory.demo import inputs

    store, clock = archive
    inputs(tmp_path)
    folder = tmp_path / "baseline"
    for n, (source, filename) in enumerate((("mane", "mane.txt.gz"), ("hgnc", "hgnc.tsv"),
                                            ("retractions", "retractions.csv")), 1):
        clock[0] = f"2025-03-0{n}T13:00:00.000000Z"
        release = t.ingest(store, source, folder / filename, "2025-02-01")
        key, fields = next(release.records())
        row = t.as_of(store, source, key, release.effective)
        assert row["fields"] == fields and row["release"]["known"] == clock[0]
    assert t.verify(store)["versions"] == 3
    with pytest.raises(ValueError, match="postdates"):
        t.ingest(store, "retractions", folder / "retractions.csv", "2024-01-01")
    duplicated = folder / "retractions.csv"
    duplicated.write_bytes(duplicated.read_bytes() + duplicated.read_bytes().splitlines()[-1])
    with pytest.raises(ValueError, match="duplicate"):
        t.ingest(store, "retractions", duplicated, "2025-02-05")
    assert t.verify(store)["versions"] == 3
    path = store / "timeline.json"
    tampered = json.loads(path.read_bytes())
    tampered["versions"][0]["known"] = "2025-02-01T00:00:00.000000Z"
    path.write_bytes(json_bytes(tampered))
    with pytest.raises(ValueError, match="chain"):
        t.verify(store)
