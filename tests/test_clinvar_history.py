"""Exercise the historical summary format independently of hosted data and of VCV XML."""

import gzip
import json
from pathlib import Path

import pytest

from biomount import brief_cli, clinvar_history as h, temporal as t
from biomount.projects import json_bytes
from biomount.snapshots import digest

HEADER = "#AlleleID\tGeneSymbol\tClinicalSignificance\tReviewStatus\tNumberSubmitters\tAssembly\t"
DAY = "2016-02-04"
IDS = [41, 45]
KEY = "A41"
ROOT = Path(__file__).resolve().parents[1]


def sample(folder, month="2016-01", day=DAY, identifier="VariationID", repeat=1):
    path = folder / f"variant_summary_{month}.txt.gz"
    row = "41\tMYGENE\tBenign\tcriteria provided, single submitter\t1\tGRCh38\t987\n"
    raw = (HEADER + identifier + "\n" + row * repeat + row.replace("GRCh38", "GRCh37")
           + row.replace("41", "4100"))
    block = gzip.compress(raw.encode())
    path.write_bytes(block)
    entry = {"url": h.ROOT + month[:4] + "/" + path.name, "released": day + " 00:05:03",
             "bytes": len(block), "sha256": digest(block)}
    return path, entry


def projected(folder, month="2016-01", **kwargs):
    raw, meta = sample(folder, month, **kwargs)
    value = h.project(raw, month, meta, IDS)
    path = folder / (month + ".json")
    path.write_bytes(json_bytes(value))
    return path


def test_month_is_not_valid_time_or_known_time(tmp_path):
    path = projected(tmp_path)
    store = tmp_path / "archive"
    v = t.ingest(store, h.SOURCE, path, sha256=digest(path.read_bytes()))
    assert v.effective == DAY and v.until == "2016-02-05" and v.basis == "clinvar-directory-released"
    assert t.as_of(store, h.SOURCE, KEY, DAY, known_at=DAY)["status"] == "not_known"
    for day in ("2016-01-01", "2016-02-05"):
        assert t.as_of(store, h.SOURCE, KEY, day)["status"] == "gap"
    for key, state in ((KEY, "observed"), ("A45", "missing_record"), ("A4100", "outside_panel")):
        assert t.as_of(store, h.SOURCE, key, DAY)["status"] == state
    actual = t.as_of(store, h.SOURCE, KEY, DAY)["fields"]
    assert (actual["allele_id"], actual["variation_id"], actual["review_stars"]) == (41, 987, 1)
    for option in (dict(effective="2016-01-01"), dict(until="2016-03-01")):
        with pytest.raises(ValueError, match="release day only"):
            t.ingest(store, h.SOURCE, path, **option)
    receipt = tmp_path / "receipt.json"
    token = t.deliver(store, h.SOURCE, KEY, DAY, receipt, len)
    assert t.verify(store, receipt=receipt, expect_receipt=token)["head"] == v.release_id
    v.path.write_bytes(b"corrupt")
    with pytest.raises(ValueError):
        t.verify(store)


def test_legacy_ids_and_repeated_rows_are_not_resolved_by_guessing(tmp_path):
    store = tmp_path / "history"
    early = projected(tmp_path, identifier="VariantID")
    t.ingest(store, h.SOURCE, early)
    first = t.as_of(store, h.SOURCE, KEY, DAY)
    assert first["fields"]["variation_id"] is None
    t.ingest(store, h.SOURCE, projected(tmp_path, "2016-02", day="2016-03-03"))
    later = t.as_of(store, h.SOURCE, KEY, "2016-03-03")
    assert t._difference(first, later)["status"] == "undetermined"
    t.ingest(store, h.SOURCE, projected(tmp_path, "2016-03", day="2016-04-01", repeat=2))
    assert t.as_of(store, h.SOURCE, KEY, "2016-04-01")["status"] == "ambiguous"
    with pytest.raises(ValueError, match="ambiguous"):
        t.deliver(store, h.SOURCE, KEY, "2016-04-01", tmp_path / "r", len)


def test_source_projection_and_tamper_replay(tmp_path, capsys):
    raw, meta = sample(tmp_path)
    panel, catalog, out = [tmp_path / k for k in ("ids", "catalog", "output")]
    panel.write_text("41\n45\n")
    catalog.write_bytes(json_bytes({"2016-01": meta}))
    args = ["claim", "timeline", "project", "--input", str(raw), "--alleles", str(panel),
            "--month", "2016-01", "--catalog", str(catalog)]
    assert brief_cli.main([*args, "--out", str(out)]) == 0
    assert json.loads(capsys.readouterr().out)["selected"] == 1
    assert brief_cli.main([*args, "--verify", str(out)]) == 0
    out.write_bytes(out.read_bytes().replace(b"Benign", b"Pathogenic"))
    assert brief_cli.main([*args, "--verify", str(out)]) == 2
    assert brief_cli.main([*args, "--out", str(out)]) == 2
    for change in ({"sha256": "b" * 64}, {"url": "https://example.org/other"}, {"rows": 10}):
        with pytest.raises(ValueError):
            h.project(raw, "2016-01", {**meta, **change}, IDS)
    damaged = raw.read_bytes()[:-5]
    raw.write_bytes(damaged)
    with pytest.raises(ValueError, match="gzip"):
        h.project(raw, "2016-01", {**meta, "bytes": len(damaged), "sha256": digest(damaged)}, IDS)


def test_panel_ids_are_public_controls_only():
    raw = ROOT / "benchmarks/results/recheck-vcv-pairs.json"
    pairs = json.loads(raw.read_bytes())["pairs"]
    assert digest(raw.read_bytes()) == "ea8bd3553638a69b90d8375b5776e0f5a038543e7b1674e6b4f367431a3653d9"
    ids = h.panel(ROOT / "examples/clinvar-history/alleles.txt")
    assert len(ids) == 51
    for side in ("a", "b"):
        assert set(ids) == {int(p[side]["allele"]) for p in pairs} | {33127}


@pytest.mark.parametrize("mode", ["duplicate", "outside", "header", "wrong_assembly", "out_of_bounds"])
def test_invalid_projection_rejected(tmp_path, mode):
    raw = projected(tmp_path)
    value = h.read(raw)
    if mode == "duplicate":
        value["selected"] *= 2
    if mode == "outside":
        value["alleles"] = [45]
    if mode == "header":
        value["header"] += "\tGeneSymbol"
    if mode == "wrong_assembly":
        value["selected"][0][1] = value["selected"][0][1].replace("GRCh38", "GRCh37")
    if mode == "out_of_bounds":
        value["selected"][0][0] = value["total_rows"] + 2
    raw.write_bytes(json_bytes(value))
    with pytest.raises(ValueError):
        h.read(raw)
