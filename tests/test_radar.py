"""Publicly pinned evidence, selective byte reads, local privacy and trust boundaries."""

import bz2
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import shutil
import subprocess

import pytest

from biomount import brief_cli, delta_shards, fetch, policy, radar
from biomount.storage import json_bytes
from scripts.build_shards import build

ROOT = Path(__file__).resolve().parents[1]
VCF = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
CHANGE = "1\t110064634\t.\tG\tA,C\t.\t.\t."


def tiny(path, codec="gzip"):
    events = [(["gene:" + key], dict(source="hgnc", id=k, kind="renamed", before=key, after=now))
              for key, k, now in [("PARK2", "HGNC:8607", "PRKN"), ("SEPT9", "HGNC:7323", "SEPTIN9")]]
    return build(events, path, "2026-01-01", {"test": "local"}, {"hgnc": {"scope": "test"}},
                 page_size=1, codec=codec)["manifest_sha256"]


def test_bundled_demo_has_all_five_sources_and_no_network(tmp_path, capsys, monkeypatch):
    def denied(*_):
        pytest.fail("the default command is offline")
    monkeypatch.setattr(fetch, "open_stream", denied)
    out = tmp_path / "screen.json"
    assert brief_cli.main(["--mode", "offline", "radar", "--demo", "--json", "--out", str(out)]) == 0
    result = json.loads(capsys.readouterr().out)
    assert json.loads(out.read_bytes()) == result
    assert {r["source"] for r in result["findings"]} == delta_shards.SOURCES | {"deseq2"}
    assert result["counts"] == dict(new_conflict=1, tier_shift=1, renamed=2, transcript_mismatch=1,
                                    evidence_changed=1, retraction=1, cook_outlier_replayed=22)
    assert result["inputs"][-1]["diagnostics"]["deseq2_version"] == "1.34.0"
    release = result["release"]
    assert 0 < release["read_bytes"] < release["total_bytes"] / 20 and release["blocks_read"] <= 8
    assert brief_cli.main(["radar", "--demo", "--out", str(out)]) == 2
    assert brief_cli.main(["radar", "--demo", "--check", str(out)]) == 0
    assert brief_cli.main(["radar", "--demo", "--clinvar-from", "2026-11", "--check", str(out)]) == 2
    capsys.readouterr()
    assert brief_cli.main(["radar", "--demo", "--limit", "1", "--fail-on", "urgent", "--json"]) == 1
    assert json.loads(capsys.readouterr().out)["omitted"] == 28


def test_explicit_diagnostics_cannot_bind_the_wrong_table(upstream, tmp_path, capsys):
    path = upstream("treatment_mCherry_hND6_.deseq2.results.tsv")
    proof = delta_shards.de_control()["diagnostics"]
    out = tmp_path / "record.json"
    args = ["radar", str(path), "--diagnostics", str(proof)]
    assert brief_cli.main([*args, "--out", str(out)]) == 0
    assert "Cook 33.16 > 18" in capsys.readouterr().out
    assert brief_cli.main([*args, "--check", str(out)]) == 0
    assert brief_cli.main(["radar", str(path), "--check", str(out)]) == 2
    assert brief_cli.main([*args, str(path)]) == 2
    assert brief_cli.main(["radar", str(tmp_path / "paper.bib"), "--diagnostics", str(proof)]) == 2
    with pytest.raises(SystemExit):
        radar.command(["--demo", "--diagnostics", str(proof)])


def test_upstream_clinvar_windows_and_notice_priority(upstream, tmp_path, capsys):
    cohort = upstream("clinvar_20261208_papu.vcf.gz")
    paper = tmp_path / "paper.md"
    paper.write_text("https://doi.org/10.1002/jcp.22146\n")
    review = radar.scan([cohort, paper], limit=3)
    assert review["counts"] == dict(tier_shift=2, new_conflict=21, conflict_to_tier=2, retraction=1)
    notice, = [x for x in review["findings"] if x["source"] == "retractions"]
    assert notice["review_url"] == "https://doi.org/10.1002/jcp.24594"
    assert review["inputs"][0]["sites"] == dict(literal_alleles=2396, out_of_scope=10, outside_delta=2371)
    radar.display(review)
    out = capsys.readouterr().out
    assert "25/2396 literal alleles matched" in out and "10 out of scope" in out
    recent = radar.scan([cohort], clinvar_from="2026-11")
    assert recent["release"]["clinvar_window"] == dict(baseline="2026-11", current="2026-12", records=1880)
    assert recent["counts"] == {"new_conflict": 1}
    assert recent["findings"][0]["id"] == "VCV004847637"
    with pytest.raises(ValueError, match="baseline"):
        radar.scan([cohort], clinvar_from="2026-10")
    with delta_shards.Shards() as db, pytest.raises(ValueError):
        db.lookup(["2026-11|VCV004847637"])


def test_unannotated_site_optimization_matches_complete_vcf_resolver(upstream, monkeypatch, tmp_path):
    src = upstream("golden.postprocess_single_site_output.vcf.gz")
    sites = tmp_path / "sites.vcf"
    sites.write_text("##reference=GRCh38\n" + VCF + "\tFORMAT\tPARK2\n"
                     "1\t110064634\tVCV000021487\tG\tA\t.\tPASS\t.\tGT\t0/1\n"
                     "chr1\t110064634\trs1\tG\tA\t.\tPASS\t.\tGT\t0/1\n"
                     "1\t11022340\t.\tA\tG\t.\t.\t.\tGT\t0/1\n"
                     "1\t11022340\t.\tA\tA\t.\t.\t.\tGT\t0/1\n"
                     "1\t11022340\t.\tA\tG,C\t.\t.\t.\tGT\t0/1\n")
    actual = radar.scan([src, sites])
    assert actual["inputs"][0]["assembly"] == "GRCh37"
    assert actual["inputs"][0]["sites"] == {"literal_alleles": 80, "outside_delta": 80}
    assert actual["counts"] == dict(identity_mismatch=1, tier_shift=1, new_conflict=2)
    monkeypatch.setattr(radar._Sites, "literal", None)
    assert radar.scan([src, sites]) == actual


def test_high_volume_prefilter_never_drops_a_present_key(tmp_path):
    path = tmp_path / "catalog"
    pin = tiny(path)
    with delta_shards.Shards(path, expect=pin) as db:
        for _ in range(32768):
            assert not db.contains("gene:MISSING")
        assert db.prefix_bits and not db.contains("gene:MISSING")
        for key in ("gene:SEPT9", "gene:PARK2"):
            assert db.contains(key)


def test_same_line_aliases_and_repeated_lines_are_different_counts(tmp_path):
    note = tmp_path / "note.qmd"
    note.write_text("PMID:40719151 https://doi.org/10.1055/a-2664-7887\nPMID:40719151\n")
    review = radar.scan([note])
    assert review["counts"] == {"reinstatement": 2}
    assert review["unique_records"] == {"reinstatement": 1}
    assert {r["id"] for r in review["findings"]} == {"66501"}
    assert {r["line"] for r in review["findings"]} == {1, 2}
    assert radar.command([str(note), "--fail-on", "urgent"]) == 0


def test_policy_catalog_constraints_are_enforced_before_looking_up_the_paper(tmp_path, monkeypatch, capsys):
    p = tmp_path / "manuscript.md"
    p.write_text("VCV004847637\n")
    command = ["pack", "run", "paper/live-shield", str(p)]
    assert brief_cli.main([*command, "--clinvar-from", "2026-11"]) == 0
    receipt = json.loads(capsys.readouterr().out)
    assert receipt["result"]["counts"] == {"new_conflict": 1}
    monkeypatch.setattr(fetch, "open_stream", lambda *_: pytest.fail("unexpected egress"))
    assert brief_cli.main([*command, "--max-age-days", "-1"]) == 2
    assert brief_cli.main([*command, "--public", "2026-12-18"]) == 2
    assert brief_cli.main(["--mode", "offline", *command, "--public", "2026-12-18",
                           "--allow-remote-ranges"]) == 2


def test_radar_mixed_public_batch_and_diagnostic_honesty(upstream, tmp_path):
    table = upstream("treatment_mCherry_hND6_.deseq2.results.tsv")
    assert (delta_shards.BUNDLED / table.name).read_bytes() == table.read_bytes()
    paper = tmp_path / "private.bib"
    paper.write_text("@comment{10.1002/jcp.22146}\n@article{SEPT9, title={PARK2},\n"
                     "doi = {\n10.1002/JCP.22146}}\n")
    vcf = ROOT / "benchmarks/bioclaimbench/blind/queries.vcf"
    result = radar.scan([paper, vcf, table], limit=500)
    assert result["inputs"][0]["counts"] == {"renamed": 1, "retraction": 1}
    assert result["inputs"][1]["sites"]["out_of_scope"] == 3
    assert result["counts"]["tier_shift"] == 34 and result["counts"]["new_conflict"] == 105
    assert "same_band" not in result["counts"] and "persistent_conflict" not in result["counts"]
    report = result["inputs"][-1]
    assert report["bh_valid"] and report["tested"] == 960 and report["total"] == 982
    assert report["missing"] == {"raw_and_adjusted_missing": 22}
    assert "private.bib" not in json.dumps(result)


def test_reference_assembly_and_samples_never_guess(tmp_path):
    f = tmp_path / "study.vcf"
    raw = VCF + "\tFORMAT\tSEPT9\n" + CHANGE + "\tGT\t0/2\n"
    f.write_text(raw)
    result = radar.scan([f])
    assert not result["counts"] and result["inputs"][0]["sites"] == {"missing_assembly": 2}
    assert "SEPT9" not in json.dumps(result)
    assert radar.scan([f], assembly="GRCh38")["counts"] == {"tier_shift": 1}
    f.write_text("##reference=GRCh38\n" + raw)
    with pytest.raises(ValueError, match="assembly"):
        radar.scan([f], assembly="GRCh37")
    f.write_text("##reference=GRCh38\n" + raw.replace("G\tA,C", "G\tA,A"))
    with pytest.raises(ValueError, match="duplicate"):
        radar.scan([f])
    f.write_text("##reference=GRCh38\n" + raw.replace("\t.\tG", "\tVCV000000111\tG"))
    assert radar.scan([f])["counts"] == {"identity_mismatch": 1}


@pytest.mark.parametrize("info,expected", [
    ("ALLELEID=19684;VCV=VCV000004645.2", "tier_shift"),
    ("ALLELEID=123456789", "identity_mismatch"),
    ("ALLELEID=19684;VariationID=19684", "identity_mismatch"),
    ("ALLELEID=19684;VariationID=4645", "tier_shift"),
    ("ALLELEID=private-text", "identity_unresolved"),
    ("ALLELEID=.", "tier_shift"),
    ("ALLELEID=19684,111", "identity_unresolved"),
    ("CLNHGVS=NC_000001.11:g.110064634G%3EA", "tier_shift"),
    ("CLNHGVS=NC_000001.10:g.110064634G%3EA", "identity_mismatch"),
    ("CLNHGVS=NC_000001.11:g.110064634G%3ET", "identity_mismatch"),
])
def test_vcf_annotation_cannot_overrule_a_conflicting_identity(tmp_path, info, expected):
    f = tmp_path / "annotated.vcf"
    f.write_bytes(("##source=ClinVar\n##reference=GRCh38\n" + VCF + "\tFORMAT\tprivate-text\n"
                   "1\t110064634\t4645\tG\tA\t.\t.\t" + info + "\tGT\t0/1\n").encode())
    result = radar.scan([f])
    assert result["counts"] == {expected: 1}
    assert "private-text" not in json.dumps(result)
    event, = result["findings"]
    if expected.startswith("identity_"):
        assert event["reported_kind"] == "tier_shift" and event["identity_fields"]
        assert "Pathogenic" not in radar._description(event)


@pytest.mark.parametrize("tag,number,raw,expected", [
    ("ALLELEID", "A", "1,19684", "tier_shift"),
    ("ALLELEID", "A", "19684,1", "identity_mismatch"),
    ("ALLELEID", "R", ".,1,19684", "tier_shift"),
    ("ALLELEID", "1", "19684", "identity_unresolved"),
    ("ALLELEID", ".", "1,19684", "identity_unresolved"),
    ("ALLELEID", "A", "19684", "identity_unresolved"),
    ("VariationID", "A", "4645,1", "identity_mismatch"),
    ("VCV", "A", "VCV000004645,VCV000000002", "identity_mismatch"),
    ("VCV", "A", "VCV000000002,.", "tier_shift"),
    ("CLNHGVS", "A", "NC_000001.11:g.110064634G%3EA", "identity_unresolved"),
    ("CLNHGVS", "R", ".,NC_000001.11:g.110064634G%3EA", "identity_unresolved"),
    ("CLNHGVS", "A", "NC_000001.11:g.110064634G%3EC,", "identity_unresolved"),
    ("CLNHGVS", "A", "NC_000001.11:g.110064634G%3EC,.", "tier_shift"),
    ("CLNHGVS", "R", ".,.,NC_000001.11:g.110064634G%3EA", "tier_shift"),
    ("CLNHGVS", "A", ".,NC_000001.11:g.110064634G%3EC", "identity_mismatch"),
])
def test_vcf_binds_info_to_the_matching_alternate_not_a_sibling(tmp_path, tag, number, raw, expected):
    path = tmp_path / "per-alt.vcf"
    path.write_bytes((f'##reference=GRCh38\r\n##INFO=<ID={tag},Number={number},Type=String,Description="IDs">\r\n'
                      f'{VCF}\r\n1\t110064634\t.\tG\tC,A\t.\tPASS\t{tag}={raw}\r\n').encode())
    assert radar.scan([path])["counts"] == {expected: 1}


def test_matched_id_and_info_are_checked_separately_and_reset(tmp_path):
    path = tmp_path / "annotated.vcf"
    header = f"##source=ClinVar\n##reference=GRCh38\n{VCF}\n"
    line = "1\t110064634\t1\tG\tA\t.\t.\tVCV=VCV000004645\n"
    path.write_bytes((header + line + "1\t110064634\t.\tG\tA\t.\t.\t.\n").encode())
    result = radar.scan([path])
    assert result["counts"] == dict(identity_mismatch=1, tier_shift=1)
    assert result["findings"][0]["identity_fields"] == ["ID"]
    path.write_bytes((header + line.rstrip() + ";VCV=VCV000000003\n").encode())
    with pytest.raises(ValueError, match="duplicate VCF identity"):
        radar.scan([path])
    ambiguous = "1\t110064634\tVCV000004645;VCV000000002\tG\tA\t.\t.\t.\n"
    path.write_bytes((header + ambiguous).encode())
    assert radar.scan([path])["counts"] == dict(identity_unresolved=1)


def test_identifier_mentions_and_reinstatement_do_not_turn_into_assertions(tmp_path):
    f = tmp_path / "draft.qmd"
    f.write_text("NM_000014.6 NM_000014 ENSG00000141510\nCIViC:EID12652\n"
                 "https://doi.org/10.1002/jcp.24594\n")
    result = radar.scan([f])
    assert result["counts"] == {"evidence_changed": 1, "transcript_unversioned": 1}
    records = [dict(source="retractions", id=str(i), kind=k) for i, k in enumerate(("retraction", "reinstatement"))]
    assert {v["kind"] for v in radar._event("PMID:1", records, set())} == {"notice_history"}


def test_corrupt_unrelated_block_skipped_selected_block_refused(tmp_path):
    d = tmp_path / "blocks"
    pin = tiny(d)
    data = d / "radar.blocks"
    raw = data.read_bytes()
    data.write_bytes(bytes([raw[0] ^ 1]) + raw[1:])
    with delta_shards.Shards(d, expect=pin) as s:
        first, second = sorted(("gene:SEPT9", "gene:PARK2"), key=delta_shards.fingerprint)
        assert s.lookup([second])[second][0]["before"] == second.split(":")[1]
        assert s.report["blocks_read"] == 1 and s.lookup(["x"]) == {}
        with pytest.raises(ValueError, match="digest"):
            s.lookup([first])
        with pytest.raises(ValueError, match="digest"):
            s.verify_all()
    with pytest.raises(ValueError, match="digest"):
        delta_shards.Shards(d, expect="0" * 64)
    with pytest.raises(ValueError, match="independent"):
        delta_shards.Shards(d)
    (d / "radar.idx").write_bytes(b"\x00" * 16)
    with pytest.raises(ValueError, match="digest"):
        delta_shards.Shards(d, expect=pin)


def test_unordered_index_and_invalid_block_layout_rejected_even_if_repinned(tmp_path):
    d = tmp_path / "blocks"
    tiny(d)
    manifest = json.loads((d / "radar.json").read_bytes())
    data = (d / "radar.idx").read_bytes()
    (d / "radar.idx").write_bytes(data[8:] + data[:8])
    manifest["index_sha256"] = sha256((d / "radar.idx").read_bytes()).hexdigest()
    for gap in (0, 1):
        manifest["blocks"][0][0] = gap
        raw = json_bytes(manifest)
        (d / "radar.json").write_bytes(raw)
        with pytest.raises(ValueError, match="invalid delta"):
            delta_shards.Shards(d, expect=sha256(raw).hexdigest())


def test_offline_remote_and_trust_boundary(tmp_path, monkeypatch):
    root = tmp_path / "shards"
    pin = tiny(root)
    with policy.mount("offline"), pytest.raises(ValueError, match="disabled"):
        delta_shards.Shards(root, expect=pin, remote=True)
    with pytest.raises(ValueError, match="independent"):
        delta_shards.Shards(root, trusted_root=tmp_path / "root")
    seen = []
    def verify(manifest, signature, trusted):
        seen.append((manifest, signature, sha256(trusted.read_bytes()).hexdigest()))
    monkeypatch.setattr(delta_shards.feed_signature, "verify_observatory", verify)
    with delta_shards.Shards(root, signature=tmp_path / "proof") as db:
        assert db.report["trust"] == "sigstore"
    assert seen[0][2] == delta_shards.TRUST_ROOT


@pytest.mark.parametrize("bad", [None, "status", "total", "length", "body", "encoding"])
def test_ranges_never_send_study_identifiers_or_accept_a_full_response(tmp_path, monkeypatch, bad):
    from biomount.config import CONFIG
    monkeypatch.setattr(CONFIG, "mode", "open")
    root = tmp_path / "shards"
    pin = tiny(root)
    data = (root / "radar.blocks").read_bytes()
    (root / "radar.blocks").unlink()
    sent = []

    def request(req):
        assert policy.permits(req) and req.input_class == "S2"
        assert req.url == "https://github.com/HERRY423/Biomount/releases/download/observatory-2026-01-01/radar.blocks"
        assert req.body is None and set(req.headers) == {"Range"}
        sent.append(req.headers["Range"])
        start, end = map(int, sent[-1][6:].split("-"))
        size = end - start + 1
        assert 0 < size < len(data)
        stream = BytesIO(data[start:end + 1] if bad != "body" else bytes(size))
        stream.status = 200 if bad == "status" else 206
        stream.headers = {"Content-Range": f"bytes {start}-{end}/{len(data) + (bad == 'total')}",
                          "Content-Length": str(size + (bad == "length")),
                          "Content-Encoding": "gzip" if bad == "encoding" else "identity"}
        return stream

    monkeypatch.setattr(fetch, "open_stream", request)
    with delta_shards.Shards(root, expect=pin, remote=True) as db:
        if bad:
            with pytest.raises(ValueError):
                db.lookup(["gene:PARK2"])
        else:
            assert db.lookup(["gene:PARK2"])["gene:PARK2"][0]["after"] == "PRKN"
            assert db.lookup(["gene:PARK2"])["gene:PARK2"][0]["before"] == "PARK2"
            assert db.report["blocks_read"] == 1
            assert db.report["read_bytes"] == db.cached == len(next(iter(db.pages.values())))
    assert len(sent) == 1


def test_require_an_unambiguous_single_range_and_full_key(tmp_path, monkeypatch):
    for headers in ({"Range": "bytes=1-2", "range": "not a public byte range"},
                    {"Range": "bytes=0-1,5-7"}, {"Range": "bytes=1-"}):
        with pytest.raises(ValueError):
            fetch.Request("https://github.com/", "Biomount Radar", input_class="S2", headers=headers)
    f = tmp_path / "cohort.vcf"
    f.write_text("##reference=GRCh38\n" + VCF + "\n1\t110064634\t.\tG\tC\t.\t.\t.\n")
    original = delta_shards.ordered
    monkeypatch.setattr(delta_shards, "ordered", lambda k: original(
        "GRCh38:1-110064634-G-A" if k == "GRCh38:1-110064634-G-C" else k))
    result = radar.scan([f])
    assert result["release"]["blocks_read"] == 1 and not result["findings"]
    assert result["inputs"][0]["sites"] == dict(literal_alleles=1, outside_delta=1)


def test_parquet_range_page_round_trip(tmp_path):
    pytest.importorskip("pyarrow")
    root = tmp_path / "external"
    pin = tiny(root, "parquet")
    with delta_shards.Shards(root, expect=pin) as d:
        assert d.lookup(["gene:PARK2"])["gene:PARK2"][0]["after"] == "PRKN"
        assert d.report["blocks_read"] == 1


def test_missing_and_changed_exports_fail_before_monthly_parser(tmp_path, monkeypatch):
    from scripts import radar_inputs

    monkeypatch.setattr(radar_inputs, "monthly", lambda *a: pytest.fail("monthly scan started"))
    with pytest.raises(ValueError, match="missing pinned sources") as missing:
        next(radar_inputs.project(tmp_path, {}))
    assert all(name in str(missing.value) for name in radar_inputs.PINS)
    for name in radar_inputs.PINS:
        (tmp_path / name).write_bytes(b"wrong release")
    with pytest.raises(ValueError, match="digest differs for hgnc_complete_set"):
        next(radar_inputs.project(tmp_path, {}))


def test_ordered_layout_separates_sites_windows_and_accessions():
    ordered = delta_shards.ordered
    assert ordered("GRCh38:1-42-A-T") == 0x84000002A3
    assert ordered("2026-11|GRCh37:MT-1-AT-C") == 0x96B6E2B532BF2082
    assert ordered("2026-11|GRCh37:MT-999999999-C-G") == 0x5F0367B9AC9FF6
    assert ordered("GRCh37:X-400-A-C") == 0x5C00001901
    assert ordered("GRCh38:Y-40-T-A") == 0xE00000028C
    ids = ["NM_00001", "NR_00001", "ENST00001", "HGNC:1", "pmid:1", "CIViC:EID1",
           "VCV000000001", "VCV0000000001", "2026-11|VCV000000001", "9999-12|VCV999999999999"]
    ids += [f"{month}GRCh{build}:{chrom}-{pos}-{ref}-{alt}"
            for month in ("", "2026-11|", "9999-12|") for build in (37, 38)
            for chrom in ("1", "12", "22", "X", "Y", "MT") for pos in (1, 999999999)
            for ref in "ACGT" for alt in "ACGT" if ref != alt]
    assert len(ids) == len(set(map(ordered, ids)))
    assert all(0 <= ordered(k) < 1 << 63 for k in ids)
    with pytest.raises(ValueError):
        ordered("2026-13|GRCh38:1-42-A-T")


def test_compressed_pages_reject_corruption_extensions_and_expansion(monkeypatch):
    raw = bz2.compress(b'[["example",[]]]')
    assert list(delta_shards._page(raw, "bz2", 1)) == [(0, ["example", []])]
    for bad in (raw[:-3], raw + raw, raw + b" ", b"wrong", raw[:12] + b"x" + raw[13:]):
        with pytest.raises(ValueError):
            list(delta_shards._page(bad, "bz2", 1))
    monkeypatch.setattr(delta_shards, "LIMIT", 32)
    with pytest.raises(ValueError):
        list(delta_shards._page(bz2.compress(b'["' + b"a" * 1024 + b'"]'), "bz2", 1))


@pytest.mark.parametrize("codec", ["gzip", "bz2"])
def test_many_misses_do_not_hide_ordered_or_hashed_hits(tmp_path, codec):
    records = [([key], dict(source="clinvar", id=f"VCV{vid:09}", before="Benign", after="Pathogenic",
                            allele_id=str(vid), kind="tier_shift"))
               for vid, key in enumerate(("GRCh38:1-42-A-T", "GRCh37:X-400-A-C", "GRCh37:MT-1-AT-C"), 1)]
    keys = [entry[0] for entry, _ in records]
    path = tmp_path / "catalog"
    pin = build(records, path, "2026-12-18", {"test": "local"}, {"clinvar": {"scope": "test"}},
                page_size=1, codec=codec)["manifest_sha256"]
    with delta_shards.Shards(path, expect=pin) as reader:
        for _ in range(32769):
            assert not reader.contains("GRCh38:1-42-A-C")
        assert all(reader.contains(k) for k in keys)
        assert reader.possible_snv("42") and reader.possible_snv("400")
        # Equal low bits cannot establish the site, the build or even a matching allele.
        alias = 42 + (1 << 24)
        assert reader.possible_snv(str(alias))
        assert reader.lookup([f"GRCh38:1-{alias}-A-T", "GRCh37:1-42-A-T", "GRCh38:1-42-A-C"]) == {}
        assert reader.lookup(keys) == {k: [v] for [k], v in records}


def test_surviving_snv_and_non_snv_hits_after_filter_activation(tmp_path):
    records = [([key], dict(source="clinvar", id=f"VCV{vid:09}", before="Likely benign",
                            after="Pathogenic", allele_id=str(vid), kind="tier_shift"))
               for vid, key in enumerate(("GRCh37:MT-999999999-C-G", "GRCh37:MT-1-AT-C"), 1)]
    catalog = tmp_path / "compact"
    pin = build(records, catalog, "2026-12-18", {"test": "local"}, {"clinvar": {"scope": "test"}},
                codec="bz2")["manifest_sha256"]
    path = tmp_path / "sites.vcf"
    path.write_text("##reference=GRCh37\n" + VCF + "\n" + "1\t1\t.\tA\tC\t.\t.\t.\n" * 32769
                    + "chrMT\t999999999\t.\tC\tG\t.\tPASS\t.\nMT\t1\t.\tAT\tC\t.\t.\t.\n")
    result = radar.scan([path], root=catalog, expect=pin)
    assert result["inputs"][0]["sites"] == dict(literal_alleles=32771, outside_delta=32769)
    assert [row["line"] for row in result["findings"]] == [32772, 32773]
    assert result["counts"] == {"tier_shift": 2}


def test_native_search_matches_python_on_the_full_index(tmp_path):
    if not shutil.which("rustc"):
        pytest.skip("rustc unavailable")
    lib = tmp_path / "lib.dat"
    subprocess.run(["rustc", "--crate-type", "cdylib", "--edition=2021",
                    str(ROOT / "rust/claim-engine/src/lib.rs"), "-o", str(lib)], check=True)
    with delta_shards.Shards(native=lib) as d:
        for i, (value,) in enumerate(delta_shards.U64.iter_unpack(d.buf)):
            assert d.find(d.buf, value) == i
        assert d.lookup(["gene:SEPT9"])["gene:SEPT9"][0]["after"] == "SEPTIN9"
        assert d.lookup(["missing"]) == {}
