"""Offline regression for the version-pinned public VCV sample."""

import json
from pathlib import Path
import runpy
import subprocess
import sys

import pytest

from benchmarks.recheck_vcv import offline_cli

CASE = Path(__file__).resolve().parents[1] / "examples/public-drift"


def test_archived_claims_and_ci_gate(tmp_path):
    work = tmp_path / "replay"
    raw = subprocess.check_output(
        [sys.executable, CASE / "claims.py", "--work", work], cwd=tmp_path
    )
    result = json.loads(raw)
    assert result["pairs"] == 50
    assert result["statuses"] == {"still_holds": 34, "now_false": 16}
    report = json.loads((work / "evaluation/claims.json").read_bytes())
    assert result["evaluation_id"] == report["evaluation_id"]
    states = {row["id"]: row["status"] for row in report["claims"]}
    assert states["VCV000587514"] == "still_holds"  # BRAF control
    assert states["VCV000598618"] == "now_false"    # one star to two
    assert states["VCV000597380"] == "now_false"    # classification only
    assert states["VCV000591261"] == "still_holds"  # zero to one stays below two

    # An out-of-panel ID cannot be counted as a counterexample or a successful check.
    snapshots = report["snapshots"]
    outside = work / "outside.json"
    condition = {"record": "gene/BRAF/record.json", "variation_id": 1,
                 "field": "clinvar.review_status", "op": "<", "value": 2}
    outside.write_text(json.dumps({"format": "biomount.claim.v2", "claims": [{"id": "outside", "all": [condition]}]}))
    offline_cli(work, "audit", "claims", "--baseline", work / "frozen" / snapshots["baseline"],
                "--current", work / "drift/snapshots" / snapshots["current"],
                "--rules", outside, "--out", work / "outside", "--fail-on", "undetermined", codes=(1,))
    (missing,) = json.loads((work / "outside/claims.json").read_bytes())["claims"]
    assert missing["status"] == "undetermined"
    assert missing["baseline"] is missing["current"] is None


def test_reference_check_rejects_wrong_records_even_with_correct_counts(monkeypatch):
    monkeypatch.syspath_prepend(str(CASE))
    replay = runpy.run_path(str(CASE / "claims.py"))
    pairs = [p for p in replay["panel"](replay=True) if p["panel_gene"] == "BRAF"]
    rows = [
        {"id": "VCV000587514", "baseline": True, "current": False, "status": "now_false", "failed_premises": [2]},
        {"id": "VCV000598618", "baseline": True, "current": True, "status": "still_holds", "failed_premises": []},
    ]
    with pytest.raises(ValueError, match="disagrees"):
        replay["check_results"](pairs, rows)
    with pytest.raises(ValueError, match="duplicate"):
        replay["check_results"](pairs, [rows[0], rows[0]])
