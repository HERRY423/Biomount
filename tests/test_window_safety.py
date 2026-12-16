"""Publisher and reader must agree on the limits of local reference evidence."""

import hashlib
import json
import shutil
import xml.etree.ElementTree as ET

import pytest

from biomount import local, observatory as obs, observatory_sources as sources, reference


def _publish(tmp_path, monkeypatch, sequence, pos, ref, alt, chrom="1"):
    # Short, digest-verified test chromosome. Never substitute a demo window for the file.
    digest = "SQ." + reference.truncated(hashlib.sha512(sequence.encode()))
    c = reference.Contig("GRCh38", chrom, reference.chromosome("GRCh38", chrom).accession, len(sequence), digest)
    (tmp_path / digest).write_text(sequence, encoding="ascii")
    monkeypatch.setitem(reference.CONTIGS, (c.assembly, c.chrom), c)
    monkeypatch.setattr(reference.CONFIG, "reference_dir", str(tmp_path))
    monkeypatch.setattr(local, "selected", lambda name, *, local_only: None)
    site = dict(assembly=c.assembly, chrom=chrom, pos_vcf=pos, ref_vcf=ref, alt_vcf=alt)
    raw = json.dumps({"coordinates": [site], "requires_full_fasta": []})
    result, = sources.with_reference_windows([dict(source="clinvar", before=None, after=raw)])
    return json.loads(result["after"])


@pytest.mark.parametrize("repeat,stop", [(450, "N"), (450, "R"), (10_001, "T")])
def test_failed_expansion_keeps_shifted_positions_in_gap(tmp_path, monkeypatch, repeat, stop):
    row = _publish(tmp_path, monkeypatch, "GGC" + "A" * repeat + stop, 3, "C", "CA")
    assert not row["coordinates"]
    gap, = row["requires_full_fasta"]
    assert gap["start"] <= 3 and gap["end"] >= 3 + repeat


def test_ambiguity_on_left_does_not_hide_unvisited_right_repeat(tmp_path, monkeypatch):
    row = _publish(tmp_path, monkeypatch, "TGNN" + "AC" * 350 + "TGG", 7, "A", "ACA")
    assert not row["coordinates"]
    assert row["requires_full_fasta"] == [dict(assembly="GRCh38", chrom="1", start=4, end=705)]


@pytest.mark.parametrize("sequence,pos", [("AAAACTG", 3), ("CTGAAAA", 5)])
def test_mt_origin_cannot_be_excluded_by_a_linear_gap(tmp_path, monkeypatch, sequence, pos):
    row = _publish(tmp_path, monkeypatch, sequence, pos, "A", "AA", "MT")
    assert not row["coordinates"]
    assert row["requires_full_fasta"] == [dict(assembly="GRCh38", chrom="MT", start=1, end=len(sequence))]


def test_window_budget_and_terminators_are_independent(tmp_path, monkeypatch):
    row = _publish(tmp_path, monkeypatch, "C" + "A" * 1998 + "T", 1, "C", "CA")
    site, = row["coordinates"]
    w = site["window"]
    assert len(w["bases"]) == 2000
    assert sources.window_identity(site, 1999, "A", "AA") == {
        "vrs_id": w["vrs_id"], "vrs_start": 1, "vrs_end": 1999}
    assert sources.window_identity(site, 1999, "A", "AAAA") is None  # expanded ALT > 2 kb
    for start, bases in ((1, w["bases"][1:]), (0, w["bases"][:-1])):
        truncated = dict(site, window=dict(w, start=start, bases=bases))
        assert sources.window_identity(truncated, 99, "A", "AA") is None
    row = _publish(tmp_path, monkeypatch, "C" + "A" * 1998 + "T", 1, "C", "CAAA")
    assert not row["coordinates"] and row["requires_full_fasta"][0]["end"] == 2000


@pytest.mark.parametrize("metadata,bounds", [
    ({"outerStart": "8", "innerStart": "12", "innerStop": "14", "outerStop": "55"}, (8, 55)),
    ({"start": "10", "stop": "2010"}, (10, 2010)),
    ({"variantLength": "2001"}, (10, 2010)),
    ({"variantLength": "?"}, (10, 10)),
])
def test_short_anchor_does_not_override_uncertain_or_oversized_location(metadata, bounds):
    loc = ET.Element("SequenceLocation", positionVCF="10", referenceAlleleVCF="C", alternateAlleleVCF="T", **metadata)
    site = sources._placement(loc, reference.chromosome("GRCh38", "1"))
    assert site == dict(assembly="GRCh38", chrom="1", start=bounds[0], end=bounds[1])


def test_probe_conflict_on_a_flank_invalidates_otherwise_replayable_window(upstream):
    (key, record), = sources.iter_records("clinvar", upstream("VCV000018088.62.xml.gz"))
    site = next(s for s in record["coordinates"] if s["assembly"] == "GRCh37")
    # Synthetic flanks. The right-hand base disagrees with the packaged probe at 27264097.
    _add_window(site, "ACT")
    sources.validate_record("clinvar", key, record)
    with pytest.raises(ValueError, match="conflicting ClinVar reference windows"):
        with obs._window_evidence("sample") as observe:
            observe(site)


def _add_window(site, bases):
    pos = site["pos_vcf"]
    site["window"] = dict(start=pos - 2, bases=bases)
    site["window"].update(sources.window_identity(site, pos, site["ref_vcf"], site["alt_vcf"]))


def _bundle(old, new, dest, day, flanks):
    """Re-seal a sample with artificial SNV flanks that do not change the VRS ID."""
    obs.build(old, new, day, dest)
    path = dest / "manifest.json"
    manifest = json.loads(path.read_bytes())
    info = manifest["sources"]["clinvar"]
    row, = obs._verified_rows(dest, "clinvar", info, decode=True)
    for side, flank in zip(("before", "after"), flanks):
        for site in row[side]["coordinates"]:
            _add_window(site, flank + "CG")
        row[side] = obs._compact(row[side])
    objects = dest / "objects"
    (objects / (info["objects"][0]["sha256"] + ".parquet")).unlink()
    info["objects"] = list(obs._write_objects(objects, [row]))
    info["reference_windows"] = True
    del manifest["release_id"]
    manifest["release_id"] = obs.digest(manifest)
    path.write_bytes(obs.json_bytes(manifest))
    return manifest["release_id"]


def test_resealed_flank_conflict_rejected_within_and_across_releases(tmp_path):
    pytest.importorskip("pyarrow")
    from examples.observatory.demo import inputs

    inputs(tmp_path)
    old, new = tmp_path / "baseline", tmp_path / "current"
    broken = tmp_path / "broken"
    pin = _bundle(old, new, broken, "2026-12-01", "AT")
    with pytest.raises(ValueError, match="conflicting ClinVar reference windows"):
        obs.verify(broken, expect=pin)
    first, second = tmp_path / "first", tmp_path / "second"
    a = _bundle(old, new, first, "2026-12-01", "AA")
    b = _bundle(new, old, second, "2026-12-08", "TT")
    assert obs.verify(first, expect=a) and obs.verify(second, expect=b)
    with pytest.raises(ValueError, match="conflicting ClinVar reference windows"):
        obs.verify(second, expect=b, previous=first, previous_id=a)
    with pytest.raises(ValueError, match="conflicting ClinVar reference windows"):
        with obs.watch_index(second, expect=b, require_full=False, since="2026-12", prior=[(first, a)]):
            pytest.fail("conflicting evidence reached a private scan")


def test_full_window_projection_does_not_fall_back_to_unverified_literals(upstream):
    (_, record), = sources.iter_records("clinvar", upstream("VCV000018088.62.xml.gz"))
    with pytest.raises(ValueError, match="missing RefGet window"):
        with obs._window_evidence("full") as observe:
            observe(record["coordinates"][0])


def test_checkpoint_cannot_supply_its_own_window(upstream):
    (key, record), = sources.iter_records("clinvar", upstream("VCV000018088.62.xml.gz"))
    _add_window(record["coordinates"][0], "ACG")
    row = dict(key=key, source="clinvar", before=None, after=obs._compact(record))
    with pytest.raises(ValueError, match="raw ClinVar coordinate"):
        list(sources.with_reference_windows([row]))


def test_since_does_not_inherit_head_coverage_for_legacy_history(tmp_path):
    pytest.importorskip("pyarrow")
    from examples.observatory.demo import inputs

    inputs(tmp_path)
    old, new = tmp_path / "baseline", tmp_path / "current"
    first, second = tmp_path / "first", tmp_path / "second"
    clone = shutil.copytree(old, tmp_path / "clone")
    obs.build(clone, old, "2026-12-01", first)
    path = first / "manifest.json"
    manifest = json.loads(path.read_bytes())
    del manifest["release_id"], manifest["sources"]["clinvar"]["allele_projection"]
    manifest["release_id"] = obs.digest(manifest)
    path.write_bytes(obs.json_bytes(manifest))
    head = _bundle(old, new, second, "2026-12-08", "AA")
    with obs.watch_index(second, expect=head, require_full=False, since="2026-12",
                         prior=[(first, manifest["release_id"])]) as leads:
        assert not leads.info["allele_projection"] and not leads.info["reference_windows"]
