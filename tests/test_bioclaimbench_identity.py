"""Apply the weekly identity controls in offline CI without importing PyArrow."""

from collections import Counter
from hashlib import sha256

import pytest

from benchmarks.bioclaimbench import identity_controls as controls
from biomount import radar
from scripts.build_shards import build


@pytest.mark.parametrize(
    "number,digest",
    [
        ("A", "7d40c649490e3e52f69c6fff92ad41b5bd943b78f7e6f598f11d071529c8f4fa"),
        ("R", "81f0635104573972deabd3303784ce35a6170dcd6d2a59ca141e92700ca0addf"),
    ],
)
def test_weekly_identity_assignment(tmp_path, monkeypatch, number, digest):
    cohort = list(controls.pairs())
    assert Counter(row[2]["kind"] for row in cohort) == {
        "new_conflict": 58,
        "conflict_to_tier": 19,
        "tier_shift": 4,
    }
    events = [
        (
            [e["site"]],
            dict(
                source="clinvar",
                id=e["vcv"],
                allele_id=e["allele_id"],
                before=e["left"].replace("_", " "),
                after=e["right"].replace("_", " "),
                kind=e["kind"],
            ),
        )
        for _, _, e, _, _ in cohort
    ]
    catalog = tmp_path / "catalog"
    receipt = build(
        events, catalog, "2026-12-18", {"test": "local"}, {"clinvar": {"scope": "test"}}, codec="gzip"
    )
    pin = receipt["manifest_sha256"]
    monkeypatch.setattr(controls.solver, "CATALOG", pin)
    data, truth = controls.controls(number, cohort)
    assert sha256(data).hexdigest() == digest
    path = tmp_path / "identity.vcf"
    path.write_bytes(data)
    report = radar.scan([path], root=catalog, expect=pin, limit=len(truth))
    assert report["counts"] == {
        "new_conflict": 464,
        "conflict_to_tier": 152,
        "tier_shift": 32,
        "identity_mismatch": 648,
        "identity_unresolved": 648,
    }
    scored = controls.compare(report, truth, data)
    assert scored["rows"] == 1944 and not scored["unexpected"]
    assert scored["by_field"] == {
        name: dict(correct=486, matched=162, swapped=162, short=162) for name in controls.TAGS
    }
    # Having the right totals cannot excuse reporting the wrong site or line.
    report["findings"][0]["line"] = report["findings"][1]["line"]
    assert controls.compare(report, truth, data)["unexpected"] == 2
    with pytest.raises(ValueError, match="different input"):
        controls.compare(report, truth, data + b"\n")
