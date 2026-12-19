"""No current-month filter may change the definition of the baseline cohort."""

import gzip
from hashlib import sha256

import pytest

from benchmarks.bioclaimbench import clinical_scale as scale, monthly


def raw(index, label=b"Benign", identity=b"7\t1\tHGNC:8"):
    return str(index).encode(), identity + b"\t" + label


def test_baseline_membership_uses_no_future_releases_and_gaps_stay_separate():
    records = [raw(i) for i in range(8)] + [raw(0), raw(7, label=b"Pathogenic")]
    keys, identities, labels = monthly.cohort(records, count=5)
    assert list(keys) == [b"1", b"2", b"3", b"4", b"5"]
    assert labels == bytes([monthly.ENCODE[b"Benign"]] * 5)
    with pytest.raises(ValueError):
        monthly.cohort(records, count=7)
    codes = monthly.project([raw(5), raw(2), raw(3, identity=b"7\t1\tHGNC:999"),
                             raw(4, label=b"risk factor"), raw(2, label=b"Pathogenic"), raw(7)], keys, identities)
    assert codes == bytes([0, 1, 2, 3, labels[-1]])
    assert monthly.changes(labels[0], 0) == "not_comparable"


def test_consecutive_transitions_never_bridge_a_gap():
    b, p, c = [monthly.ENCODE[s] for s in
               (b"Benign", b"Pathogenic", b"Conflicting classifications of pathogenicity")]
    states = dict(first=bytes([b, b, p, c, b]), middle=bytes([c, 0, b, p, b]), last=bytes([b, p, b, c, b]))
    result, masked = monthly.analyze(states)
    assert masked == {(b, c, b), (c, p, c)}
    assert result["paths"]["continuous"] == 4
    assert result["paths"]["observable_steps"] == 5
    assert result["paths"]["continuous_return_to_start"] == 2
    assert result["paths"]["sites_with_gap_and_observed_change"] == 0
    assert result["endpoints"]["tier_shift"] == 2
    assert result["snapshots"][1]["vs_previous"]["tier_shift"] == 1
    assert result["snapshots"][2]["vs_previous"]["not_comparable"] == 1
    with pytest.raises(ValueError):
        monthly.analyze(dict(states, middle=b""))
    with pytest.raises(ValueError):
        monthly.analyze(dict(states, first=bytes(5)))


def test_vector_and_site_pins_protect_replay(tmp_path, monkeypatch):
    for month in scale.MONTHS:
        assert monthly.PIN[month]["sha256"] == scale.PINS["variant_summary_" + month + ".txt.gz"]["sha256"]
    data = [bytes([monthly.ENCODE[x]]) for x in [b"Benign", b"Pathogenic", b"Benign"]]
    months = monthly.MONTHS[:3]
    pins = {}
    for month, value in zip(months, data):
        pins[month] = {"vector_sha256": sha256(value).hexdigest()}
        monthly._write(tmp_path / (month + ".bin.gz"), value)
    line = b"1\t2\t.\tA\tG\t7\t9\tHGNC:8\n"
    path = tmp_path / "cohort.tsv.gz"
    pins[months[0]]["cohort_sha256"] = sha256(line).hexdigest()
    monkeypatch.setattr(monthly, "PIN", pins)
    monkeypatch.setattr(monthly, "N", 1)
    monkeypatch.setattr(monthly, "MONTHS", months)
    monthly._write(path, line)
    states = monthly.vectors(tmp_path)
    _, masked = monthly.analyze(states)
    table = tmp_path / "review.tsv"
    assert monthly.examples(tmp_path, table, states, masked) == 1
    assert table.read_bytes().endswith(b"VCV000000009\tHGNC:8\tBenign\tPathogenic\tBenign\n")
    path.write_bytes(gzip.compress(line.replace(b"HGNC:8", b"HGNC:9")))
    changed = tmp_path / "other.tsv"
    with pytest.raises(ValueError):
        monthly.examples(tmp_path, changed, states, masked)
    assert not changed.exists()
    (tmp_path / (months[1] + ".bin.gz")).write_bytes(gzip.compress(data[0]))
    with pytest.raises(ValueError):
        monthly.vectors(tmp_path)


def test_same_site_can_reappear_in_adjacent_catalogs_but_vanish_from_endpoints(tmp_path, monkeypatch):
    from biomount import radar
    months = monthly.MONTHS[:3]
    baseline = b"1\t2\t.\tA\tG\t7\t9\tHGNC:8\n2\t4\t.\tG\tA\t5\t8\tHGNC:1\n"
    pins = {k: {"archive_date": k + "-02"} for k in months}
    pins[months[0]]["cohort_sha256"] = sha256(baseline).hexdigest()
    monkeypatch.setattr(monthly, "PIN", pins)
    monkeypatch.setattr(monthly, "N", 2)
    monkeypatch.setattr(monthly, "MONTHS", months)
    monthly._write(tmp_path / "cohort.tsv.gz", baseline)
    b, p = monthly.ENCODE[b"Benign"], monthly.ENCODE[b"Pathogenic"]
    states = dict(zip(months, (bytes([b, p]), bytes([p, b]), bytes([b, b]))))
    _, masked = monthly.analyze(states)
    out = tmp_path / "history"
    manifest = monthly.catalogs(tmp_path, out, states, masked)
    for key, n in zip(("2026-04_to_2026-05", "2026-05_to_2026-06", "2026-04_to_2026-06"), (1, 1, 0)):
        result = radar.scan([out / "returns.vcf"], root=out / key, expect=manifest[key]["sha256"])
        assert len(result["findings"]) == n
        if n:
            assert result["findings"][0]["id"] == "VCV000000009"
    with pytest.raises(ValueError):
        monthly.catalogs(tmp_path, out, states, masked)
