"""Public structured controls cover changed, stable and absent observations."""

from collections import Counter
from decimal import Decimal
import json
from pathlib import Path

import pytest

from benchmarks.bioclaimbench.score import answer, cards, read_report, score
from biomount.projects import json_bytes
from biomount.snapshots import digest


def test_split_ground_truth_and_independent_sources():
    cases = cards()
    assert Counter(c["source"] for c in cases.values()) == {"historical": 66, "vcv": 50, "synthetic": 3}
    results = {k: answer(c) for k, c in cases.items()}
    assert Counter(r["status"] for r in results.values()) == {"now_false": 58, "still_holds": 59, "undetermined": 2}
    braf = cases["VCV000598618"]
    assert braf["t0"]["class"] == braf["t1"]["class"] == "VUS"
    assert (braf["t0"]["value"], braf["t1"]["value"]) == (1, 2)
    assert results["VCV000598618"]["status"] == "now_false"
    assert results["synthetic/Alpha/enrichment/module-one/up"]["status"] == "now_false"
    dates, receipts = set(), set()
    catalog = json.loads((Path(__file__).resolve().parents[1] / "examples/clinvar-months/catalog.json").read_bytes())
    pins = {d["released"][:10]: d["sha256"] for d in catalog.values()}
    for name, case in cases.items():
        if case["source"] == "historical":
            assert case["t0"]["revision"] < case["t1"]["revision"]
        for side in ("t0", "t1"):
            row = dict(case[side])
            if case["source"] == "historical":
                dates.add(row["revision"])
                assert pins[row["revision"]] == row["archive_sha256"]
            if row["value"] is None:
                assert row["receipt"] is None
            else:
                token = row.pop("receipt")
                assert token == digest(json_bytes([name, side, row])) and token not in receipts
                receipts.add(token)
    assert len(dates) == 24 and len(receipts) == 236


def test_carry_forward_abstention_and_field_replay(tmp_path):
    cases = cards()
    stale = score(cases, [answer(card, "carry-forward") for card in cases.values()])
    assert stale["stale_evidence_rate"]["rate"] == stale["unsupported_claim_rate"]["rate"] == 1
    assert stale["drift_recall"]["n"] == stale["undetermined_honesty"]["n"] == 0
    assert stale["numeric_fidelity"]["n"] == 71
    blank = score(cases, [answer(card, "abstain") for card in cases.values()])
    assert blank["stale_evidence_rate"]["rate"] is None and blank["undetermined_honesty"]["rate"] == 1
    assert blank["numeric_fidelity"]["n"] == 0 and blank["unsupported_claim_rate"]["n"] == 117
    path = tmp_path / "answers.json"
    path.write_bytes(json_bytes([answer(c) for c in cases.values()]))
    clean = read_report(path)
    audit = score(cases, clean)
    assert audit["dataset_sha256"] == "9d62f026f58f6e489e0f5f79bda7040c4d69ef25f4e8e970caf3ddfdbf5b8efc"
    assert audit["numeric_fidelity"]["rate"] == audit["drift_recall"]["rate"] == 1
    assert not audit["unsupported_ids"]
    row = next(r for r in clean if r["id"].endswith("module-one/up"))
    row["value"] = Decimal("0.20000000000000001")
    clean[-1]["receipt"] = clean[-2]["receipt"]
    forged = score(cases, clean)
    assert forged["numeric_fidelity"]["n"] == 116
    assert forged["unsupported_ids"] == sorted([row["id"], clean[-1]["id"]])


def test_reject_partial_ambiguous_or_malformed_answers(tmp_path):
    cases = cards()
    rows = [answer(c) for c in cases.values()]
    for diff in ({"id": rows[1]["id"]}, {"status": "unknown"}, {"value": False}, {"receipt": []}, {"extra": 1}):
        with pytest.raises(ValueError):
            score(cases, [{**rows[0], **diff}, *rows[1:]])
    with pytest.raises(ValueError):
        score(cases, rows[:-1])
    path = tmp_path / "answers.json"
    for raw in (b'[{"id":"a", "id":"b"}]', b'[NaN]', b' ' * 1048577):
        path.write_bytes(raw)
        with pytest.raises(ValueError):
            read_report(path)


def test_archived_v3_control_replays_receipts(monkeypatch):
    from benchmarks.bioclaimbench.replay import graph, replay

    monkeypatch.chdir(Path(__file__).resolve().parents[1])
    cases = {k: v for k, v in cards().items() if v["source"] == "vcv"}
    assert graph(cases) == graph({k: {**c, "t1": None} for k, c in cases.items()})
    audit = score(cases, replay(cases))
    assert audit["unsupported_ids"] == []
    assert audit["drift_recall"] == {"n": 16, "total": 16, "rate": 1.0}
    assert audit["undetermined_honesty"]["rate"] is None
