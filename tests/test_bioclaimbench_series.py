"""The second reader must neither bridge gaps nor promote same-band wording to an alert."""

import gzip
from hashlib import sha256
import json
from pathlib import Path

import pytest

from benchmarks.bioclaimbench import verify_series as control


def _sample(tmp_path):
    header = ("Assembly\tChromosome\tPositionVCF\tReferenceAlleleVCF\tAlternateAlleleVCF\t"
              "#AlleleID\tVariationID\tHGNC_ID\tClinicalSignificance")
    inputs = {}
    conflict = "Conflicting classifications of pathogenicity"
    for n in range(4, 13):
        month = f"2026-{n:02}"
        rows = [header]
        for assembly in control.BUILDS:
            for site in range(1, 14):
                if (site == 3 and n == 6) or (site == 11 and n == 4):
                    continue
                gene = 123 if site == 2 and n == 8 else 99
                allele = "A" if site == 12 else "G"
                label = "Benign"
                if (site == 1 and n in (7, 8)) or (site == 8 and n == 4) or (site == 13 and n >= 9):
                    label = conflict
                if (site == 5 and n == 5) or (site == 9 and n == 4):
                    label = "other"
                if site == 6 and n >= 8:
                    label = "Likely benign"
                if site == 7 and n >= 11:
                    label = "Uncertain significance"
                rows.append(f"{assembly}\t1\t{site}\tA\t{allele}\t{site}\t{site}\tHGNC:{gene}\t{label}")
                if (site == 4 and n == 10) or (site == 10 and n == 4):
                    rows.append(rows[-1])
        data = gzip.compress(("\n".join(rows)+"\n").encode())
        (tmp_path / ("variant_summary_"+month+".txt.gz")).write_bytes(data)
        inputs[month] = {"bytes": len(data), "sha256": sha256(data).hexdigest()}
    return inputs


def test_independent_oracle_from_unchanged_source_headers(tmp_path):
    pins = _sample(tmp_path)
    stats = control.extract(tmp_path, pins, tmp_path)
    for build in control.BUILDS:
        assert stats[build] == {"sites": 9, "events": 8}
        with gzip.open(tmp_path / (build+".expected.jsonl.gz"), "rb") as f:
            expected = {int(r["allele_id"]): r for r in map(json.loads, f)}
        assert set(expected) == {1, 2, 3, 4, 5, 7, 8, 13}
        assert expected[1]["kind"] == "intermediate_change" and len(expected[1]["history"]) == 9
        for site, reason, stop in [(2, "identity_changed", "08"), (3, "no_eligible_record", "06"),
                                   (4, "ambiguous", "10"), (5, "label_outside_codebook", "05")]:
            row = expected[site]
            assert row["kind"] == "history_gap" and row["gap"] == reason
            assert row["history"][-1] == ["2026-"+stop, None]
        assert [expected[x]["kind"] for x in (7, 8, 13)] == ["tier_shift", "conflict_to_tier", "new_conflict"]
        with gzip.open(tmp_path / (build+".vcf.gz"), "rt") as f:
            lines = f.readlines()
        assert len(lines) == 12 and build in lines[1] and all("VCV" not in line for line in lines)
        for row in expected.values():
            assert lines[row["line"]-1].split("\t")[1] == row["allele_id"]
    pins["2026-12"]["sha256"] = "0"*64
    with pytest.raises(ValueError, match="unexpected input"):
        control.extract(tmp_path, pins, tmp_path)


def test_verifier_binds_both_the_source_archive_and_cohort(tmp_path):
    pins = json.loads(Path(control.__file__).with_name("monthly_sources.json").read_bytes())
    def stage():
        data = json.dumps({"inputs": pins}).encode()
        (tmp_path/"radar.json").write_bytes(data)
        return sha256(data).hexdigest()

    pin = stage()
    _, oracle = control.source_pins(tmp_path, pin)
    assert sum(v["events"] for v in oracle.values()) == 57837
    with pytest.raises(ValueError, match="wrong catalog"):
        control.source_pins(tmp_path, "0"*64)
    (tmp_path/"enrolled.json").write_text("{}")
    with pytest.raises(ValueError, match="altered enrollment"):
        control.replay(tmp_path, tmp_path, pin, "should-not-run", None)
    pins["2026-12"]["archive_date"] = "2026-11-01"
    with pytest.raises(ValueError, match="mismatched monthly"):
        control.source_pins(tmp_path, stage())
