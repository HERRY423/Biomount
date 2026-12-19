"""A time series must account for transient evidence without bridging a gap."""

from copy import deepcopy
import gzip
from hashlib import sha256
import json

import pytest

from biomount import delta_shards, radar, radar_records as records
from scripts import radar_history as history


MONTHS = ["2025-12", "2026-01", "2026-02"]
VCF = ("##fileformat=VCFv4.2\n##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
       + "".join(f"1\t{i}\t.\tA\tG\t.\t.\t.\n" for i in range(1, 12)))


def series(tmp):
    header = ("#AlleleID\tVariationID\tHGNC_ID\tAssembly\tChromosome\tPositionVCF\tReferenceAlleleVCF\t"
              "AlternateAlleleVCF\tClinicalSignificance\n")
    b, lb, p, c = ("Benign", "Likely benign", "Pathogenic", "Conflicting classifications of pathogenicity")
    data = [(b, c, lb), (b, lb, b), (c, p, c), (p, b, b), (p, c, c), (c, c, p), (p, None, b),
            (p, "risk factor", b), (b, lb, p), (b, p, p), (p, p, b)]
    pins = {}
    for t, month in enumerate(MONTHS):
        content = header
        for i, labels in enumerate(data, 1):
            label = labels[t]
            if label is None:
                continue
            gene = "2" if i == 10 and t == 1 else "1"
            line = f"{i}\t{100+i}\tHGNC:{gene}\tGRCh38\t1\t{i}\tA\tG\t{label}\n"
            content += line
            if (i, t) in ((9, 1), (11, 0)):
                content += line
        content += f"1\t101\tHGNC:1\tGRCh37\t1\t1\tA\tG\t{[p, p, b][t]}\n"
        raw = gzip.compress(content.encode())
        (tmp / f"variant_summary_{month}.txt.gz").write_bytes(raw)
        pins[month] = dict(bytes=len(raw), archive_date=month+"-02", sha256=sha256(raw).hexdigest(), url="test")
    return pins


def test_history_separates_endpoint_change_return_and_gaps(tmp_path, capsys):
    pins = series(tmp_path)
    out = tmp_path / "shards"
    proof = history.compile_history(tmp_path, pins, out)
    pin = proof["catalog"]["manifest_sha256"]
    f = tmp_path / "sites.vcf"
    f.write_text(VCF)
    report = radar.scan([f], root=out, expect=pin)
    assert report["counts"] == dict(intermediate_change=2, history_gap=4, tier_shift=1,
                                    new_conflict=1, conflict_to_tier=1)
    hits = {h["line"]-3: h for h in report["findings"]}
    assert 2 not in hits and 11 not in hits
    assert hits[1]["history"][-1] == ["2026-02", "Likely benign"]
    assert hits[3]["kind"] == "intermediate_change"
    for i, gap in zip((7, 9, 10, 8), records.GAP_REASONS):
        assert hits[i]["gap"] == gap and hits[i]["after"] is None
        assert hits[i]["history"][-1] == ["2026-01", None] and len(hits[i]["history"]) == 2
    radar.display(report)
    text = capsys.readouterr().out
    assert "2026-01 Conflicting classifications" in text and "2026-01 identity_changed" in text
    assert proof["counts"]["GRCh38"]["excluded_at_baseline"] == 1
    f.write_text(VCF.replace("GRCh38", "GRCh37"))
    assert radar.scan([f], root=out, expect=pin)["counts"] == {"tier_shift": 1}
    pins[MONTHS[-1]]["sha256"] = "0"*64
    with pytest.raises(ValueError, match="different ClinVar"):
        history.compile_history(tmp_path, pins, tmp_path / "second")
    assert not (tmp_path / "second").exists()
    manifest = json.loads((out / "radar.json").read_bytes())
    del manifest["inputs"][MONTHS[1]]
    path = out / "radar.json"
    path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError):
        delta_shards.Shards(out, expect=sha256(path.read_bytes()).hexdigest())


def test_untrusted_history_cannot_forge_an_intervening_change():
    key = "GRCh38:1-1-A-G"
    event = dict(source="clinvar", id="VCV000000010", allele_id="8", kind="intermediate_change",
                 before="Benign", after="Likely benign",
                 history=[[m, label] for m, label in zip(MONTHS, ["Benign", "Pathogenic", "Likely benign"])])
    assert records.valid_event(key, event, MONTHS)
    assert not records.valid_event(key, event)
    assert not records.valid_event(event["id"], event, MONTHS)
    assert not records.valid_event(key, dict(event, after="Benign"), MONTHS)
    assert not records.valid_event(key, dict(event, gap="ambiguous"), MONTHS)
    assert not records.valid_event(key, dict(event, kind="new_conflict"), MONTHS)
    for value in (None, [], "Benign", "Benign, other", "not provided"):
        bad = deepcopy(event)
        bad["history"][1][1] = value
        assert not records.valid_event(key, bad, MONTHS)
    for months in (MONTHS[1:], MONTHS[::-1], MONTHS*2, [], None, [MONTHS[0], MONTHS[2], "2026-03"]):
        assert not records.consecutive_months(months)
    for a, x in enumerate(history.LABELS, history.OFFSET):
        for b, y in enumerate(history.LABELS, history.OFFSET):
            same = records.clinical_change(x, y) in {"stable", "same_band", "persistent_conflict"}
            assert same == (history.BANDS[a] == history.BANDS[b])


def test_history_checked_by_separate_cohort_reader(tmp_path, monkeypatch):
    from benchmarks.bioclaimbench import clinical_scale as scale, monthly
    out = tmp_path / "series"
    pins = series(tmp_path)
    pin = history.compile_history(tmp_path, pins, out)["catalog"]["manifest_sha256"]
    tables = [scale.rows(tmp_path / f"variant_summary_{month}.txt.gz") for month in MONTHS]
    keys, identities, first = monthly.cohort(tables[0], 10)
    raw = b"".join(key+b"\t"+ident+b"\n" for key, ident in zip(keys, identities))
    monthly._write(tmp_path / "cohort.tsv.gz", raw)
    pins[MONTHS[0]]["cohort_sha256"] = sha256(raw).hexdigest()
    monkeypatch.setattr(monthly, "N", 10)
    monkeypatch.setattr(monthly, "MONTHS", MONTHS)
    monkeypatch.setattr(monthly, "PIN", pins)
    states = {MONTHS[0]: first}
    for month, table in zip(MONTHS[1:], tables[1:]):
        states[month] = monthly.project(table, keys, identities)
    check = monthly.verify_history(tmp_path, states, out, pin)
    assert check["tested"] == 10 and check["negative"] == 1 and check["matches"] == 9
    states[MONTHS[1]] = first
    with pytest.raises(ValueError, match="wrong history"):
        monthly.verify_history(tmp_path, states, out, pin)


def test_host_can_mount_pinned_history_without_disclosing_alleles(tmp_path):
    from biomount import brief_cli, native_packs
    out = tmp_path / "local-history"
    pin = history.compile_history(tmp_path, series(tmp_path), out)["catalog"]["manifest_sha256"]
    vcf = tmp_path / "private-cohort.vcf"
    vcf.write_text(VCF)
    receipt = tmp_path / "review.json"
    assert brief_cli.main(["--mode", "offline", "radar", str(vcf), "--shards", str(out),
                           "--expect", pin, "--out", str(receipt)]) == 0
    catalog = dict(path=out.name, sha256=pin)
    spec = dict(files=[vcf.name], catalog=catalog, sha256=sha256(receipt.read_bytes()).hexdigest())
    screen = native_packs.mount_screens(tmp_path, {"changes": spec})["changes"]
    assert screen["counts"]["intermediate_change"] == 2
    assert screen["catalog"]["history_months"] == MONTHS
    assert screen["catalog"]["manifest_sha256"] == pin
    for value in (vcf.name, out.name, "VCV", "HGNC:", "Pathogenic", "GRCh38:1-"):
        assert value not in json.dumps(screen)
    for denied in (dict(catalog, sha256="0"*64), dict(path=out.name), dict(catalog, remote=True),
                   dict(catalog, path="../outside"), dict(catalog, native="unsafe")):
        with pytest.raises(ValueError):
            native_packs.mount_screens(tmp_path, {"changes": dict(spec, catalog=denied)})
    with pytest.raises(ValueError, match="approved receipt"):
        native_packs.mount_screens(tmp_path, {"changes": dict(spec, sha256=pin)})
