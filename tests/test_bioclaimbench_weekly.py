"""Separate same-band movements and missing comparisons on a weekly parent."""

import csv
import json
import sys

import pytest

from benchmarks.bioclaimbench import weekly_check as audit
from scripts import build_shards, radar_weekly


def observation(label, allele=15, alt="T"):
    coords = [dict(chrom="chr1", pos_vcf=i, assembly=f"GRCh{n}", ref_vcf="A", alt_vcf=alt)
              for i, n in [(400, 37), (700, 38)]]
    return dict(classification=label, allele_id=allele, coordinates=coords)


def cases():
    return [
        ("VCV000000001", observation("Benign"), observation("Likely benign")),
        ("VCV000000002", observation("Likely benign"), observation("Uncertain significance")),
        ("VCV000000003", observation("Pathogenic", 16, "C"), observation("Benign", 17, "C")),
        ("VCV000000004", {}, observation("Uncertain significance", 18, "G")),
        ("VCV000000005", observation(None, 19, "C"), observation(None, 19, "C")),
        ("VCV000000006", observation("Pathogenic", 20, "G"), observation("Conflicting classifications of pathogenicity", 20, "G")),
    ]


def test_no_site_alert_from_unpaired_accession_and_no_doubling_from_aliases(tmp_path):
    files, sizes, calls, counts, moves = audit.project(cases(), tmp_path)
    assert sizes == [6, 3, 3]  # Three distinct ALT observations in each coordinate file.
    assert counts == dict(tier_shift=2, new_conflict=1, same_band=1, comparison_missing=1, no_label=1)
    assert moves == {"P->B": 1, "B->U": 1, "P->!": 1}
    assert len(calls) == 8 and {x[3] for x in calls if x[0] != 1} == {"VCV000000002", "VCV000000006"}
    for path in files[1:]:
        assert "VCV" not in path.read_text()
        assert all(line.endswith("\t.\t.\t.") for line in path.read_text().splitlines()[3:])


def test_weekly_check_round_trip_and_wrong_line_refusal(tmp_path, monkeypatch):
    source = cases()
    monkeypatch.setattr(audit, "observed", lambda *args: iter(source))
    events = [event for key, a, b in source
              for event in radar_weekly._clinical(dict(key=key, before=a or None, after=b or None))]
    catalog = build_shards.build(events, tmp_path / "radar", "2026-12-18", {"control": "local"},
                                 {"clinvar": {"scope": "test"}}, codec="gzip")
    cli = audit.subprocess.check_output

    def invoke(cmd, **kw):
        return cli([sys.executable, "-m", "biomount", *cmd[1:]], **kw)

    monkeypatch.setattr(audit.subprocess, "check_output", invoke)
    args = (tmp_path, catalog["manifest_sha256"], "bm")
    export = tmp_path / "transitions.tsv"
    report = audit.screen(*args, transitions=export)
    assert report["verified_events"] == 8 and report["direct_opposites"] == 1
    assert report["transitions"] == dict(rows=3, sha256=audit.digest(export.read_bytes()),
                                         with_shared_sites={"GRCh37": 2, "GRCh38": 2})
    with export.open(encoding="utf-8", newline="") as f:
        first, second, third = csv.DictReader(f, delimiter="\t")
    assert first["from_band"] == "B" and first["to_band"] == "U"
    assert first["GRCh37"] == "GRCh37:1-400-A-T" and first["GRCh38"] == "GRCh38:1-700-A-T"
    assert second["vcv"] == "VCV000000003" and not second["GRCh37"] and not second["GRCh38"]
    assert third["to_band"] == "!" and third["allele_id"] == "20"

    def misplaced(cmd, **kw):
        out = json.loads(invoke(cmd, **kw))
        out["findings"][0]["line"] += 1
        return json.dumps(out)

    monkeypatch.setattr(audit.subprocess, "check_output", misplaced)
    with pytest.raises(ValueError, match="decisions differ"):
        audit.screen(*args, transitions=tmp_path / "wrong.tsv")
    assert not (tmp_path / "wrong.tsv").exists()


def test_transition_export_never_overwrites_and_refuses_unsafe_cells(tmp_path):
    calls = audit.project(cases(), tmp_path)[2]
    dst = tmp_path / "check.tsv"
    altered = {(*row[:5], " =1+1", *row[6:]) for row in calls}
    with pytest.raises(ValueError, match="unsafe"):
        audit.export_transitions(altered, dst)
    assert not dst.exists()
    dst.write_bytes(b"previous")
    with pytest.raises(FileExistsError):
        audit.export_transitions(calls, dst)
    assert dst.read_bytes() == b"previous"


def test_both_pins_checked_before_opening_any_object(tmp_path):
    pytest.importorskip("pyarrow")
    (tmp_path / "radar").mkdir()
    (tmp_path / "observatory").mkdir()
    doc = audit.canonical({"inputs": {"observatory": {"release_id": "a" * 64}}})
    (tmp_path / "radar/radar.json").write_bytes(doc)
    (tmp_path / "observatory/manifest.json").write_bytes(audit.canonical({"release_id": "a" * 64}))
    with pytest.raises(ValueError, match="wrong catalog"):
        list(audit.observed(tmp_path, "b" * 64))
    with pytest.raises(ValueError, match="different parent"):
        list(audit.observed(tmp_path, audit.digest(doc)))
