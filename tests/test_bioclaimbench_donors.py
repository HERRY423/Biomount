"""Independent barcode join, paired donor assignment and frozen H5AD findings."""

from hashlib import sha256
import json

import pytest

from benchmarks.bioclaimbench import donor_review as audit


def test_independent_mapping_and_barcode_ambiguity():
    # The same bare barcode can occur once in each arm, under a different donor.
    observed = {("ctrl", "a"): 0, ("ctrl", "b"): 1, ("stim", "a"): 1, ("stim", "b"): 0}
    ref = {k: (("first", "second")[v], "singlet") for k, v in observed.items()}
    ref["ctrl", "c"] = ("third", "doublet")
    report = audit.evaluate(observed, ref)
    assert report["paired_units"] == 2 and report["unit_condition_pairs"] == 4
    assert report["reused_barcodes"] == report["different_donors"] == 2
    assert "first" not in json.dumps(report) and report["other_rows"] == {"doublet": 1}
    for bad, message in [
        ({("stim", "b"): ("second", "singlet")}, "donor changed"),
        ({("ctrl", "a"): ("second", "singlet")}, "ambiguous control"),
        ({("ctrl", "a"): ("first", "doublet")}, "unresolved donor"),
    ]:
        with pytest.raises(ValueError, match=message):
            audit.evaluate(observed, {**ref, **bad})
    del observed["stim", "a"]
    with pytest.raises(ValueError, match="missing paired"):
        audit.evaluate(observed, ref)


def test_only_the_documented_suffixes_are_equivalent():
    code = "A" * 14
    cell = audit.key(code + "-2", "stim", audit.H5)
    assert cell == audit.key(code + "-11", "stim", audit.GEO)
    assert cell == audit.key(code + "-1", "stim", audit.GEO)
    assert cell != audit.key(code + "-1", "ctrl", audit.GEO)
    with pytest.raises(ValueError, match="unknown key"):
        audit.key(code + "-1", "stim", audit.H5)


def test_real_design_counts_and_loss_accounting(tmp_path):
    payload = audit.REFERENCE.read_bytes()
    assert sha256(payload).hexdigest() == "c2b463201a542be13ac0f2a17b9beee9a686c5e681e7d8a5b35bd9edb672c81c"
    record = json.loads(payload)
    assert record["inputs"] == {name: dict(url=u, sha256=h) for name, (u, h) in audit.SOURCES.items()}
    stats = record["counts"]
    assert stats["matched_singlets"] == stats["observed"] == sum(stats["conditions"].values()) == 24673
    assert stats["observed"] + sum(stats["other_rows"].values()) == stats["source_rows"] == 29065
    assert stats["different_donors"] == 207 and stats["reused_barcodes"] == 234
    for name, screen in record["screens"].items():
        rep = screen["replication"]
        assert rep["paired_units"] == stats["paired_units"] == 8
        assert rep["repeated_rows"] == stats["observed"] - stats["unit_condition_pairs"] == 24657
        assert screen["status"] == ("undetermined" if name == "donor_blocked" else "falsified")
    (tmp_path / audit.H5).write_text("unrelated")
    with pytest.raises(ValueError, match="unexpected input"):
        audit.verify(tmp_path)
