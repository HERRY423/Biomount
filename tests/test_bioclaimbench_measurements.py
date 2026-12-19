"""Regrade every measured method answer without a model, network or optional SDKs."""

import pytest

from benchmarks.bioclaimbench import measurements


@pytest.mark.parametrize("transfer", [False, True], ids=["initial", "new-items"])
def test_archived_answers_and_paired_controls(transfer):
    reports = measurements.regrade(challenge=transfer)
    assert tuple(r["model"] for r in reports) == (measurements.MODELS[-1:] if transfer else measurements.MODELS)
    total = 0
    for r in reports:
        assert r["repeats"] == 2 and r["tasks"] == 50 and r["seed"] == 4025 + int(transfer)
        assert r["paired_repeats"]["groups"] == 17
        for arm in ("raw", "assisted", "routed", "compact"):
            if arm not in r:
                continue
            row = r[arm]
            total += row["grounded"]["denominator"]
            assert sum(row["outcomes"].values()) == row["grounded"]["denominator"] == 100
            assert row["grounded"]["n"] == row["outcomes"].get("correct", 0)
            assert row["all_contrasts_correct"]["denominator"] == 34
            assert row["total_tokens"] == row["input_tokens"] + row["output_tokens"] > 0
            assert row["wall_ns"] > 0 and row["reproducible"]["denominator"] == 50
    assert total == (400 if transfer else 1400)
    pair = reports[-1]
    assert pair["routing"]["routes"] == {"records": 100}
    assert pair["routed"]["outcomes"] == pair["raw"]["outcomes"]
    assert pair["projection"]["vs_raw"]["groups"] == 17
    assert [pair[arm]["grounded"]["n"] for arm in ("raw", "assisted")] == (
        [20, 26] if transfer else [18, 32]
    )
    if not transfer:
        assert [sum(r[arm]["grounded"]["n"] for r in reports[:-1]) for arm in ("raw", "assisted")] == [10, 22]


def test_changed_archive_is_rejected_before_scoring(tmp_path, monkeypatch):
    path = tmp_path / "changed.zip"
    path.write_bytes(measurements.ARCHIVE.read_bytes() + b"\n")
    monkeypatch.setattr(measurements, "ARCHIVE", path)
    with pytest.raises(ValueError, match="malformed trial"):
        measurements.regrade()
