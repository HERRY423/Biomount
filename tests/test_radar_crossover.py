"""Keep the cold-start comparison paired and regradable without installing either package."""

import json

import pytest

from benchmarks import radar_crossover as trial


def test_balanced_three_object_runs(tmp_path):
    plan = dict(wheels={n: {"size": 25} for n in trial.NAMES})
    schedule = list(trial.schedule())
    transfers = {k: [["GET", "simple", 3], ["GET", "metadata", 12], ["GET", k, 25]] for k in trial.NAMES}
    rows = [dict(repeat=i, mbps=rate, arm=name, requests=transfers[name], bytes=40,
                 wall_ns=5_000_000_000 - int(name == "trial")) for i, rate, name in schedule]
    log = tmp_path / "rates.jsonl"

    def grade(measurements, *, pin=trial.fingerprint(plan)):
        log.write_text("\n".join(map(json.dumps, [{"plan": pin}, *measurements])))
        return trial.summarize(plan, log, transfers)

    report = grade(rows)
    assert report["launches"] == 480
    for rate in trial.RATES:
        group = [r["arm"] for r in rows if r["mbps"] == rate]
        assert group[::2].count("reference") == group[::2].count("trial") == 30
        outcome = report["results"][str(rate)]
        assert outcome["trial_faster"] == outcome["trial"]["under_five_seconds"] == 60
        assert outcome["reference"]["under_five_seconds"] == 0 and outcome["median_paired_saving_ns"] == 1
    with pytest.raises(ValueError, match="plan"):
        grade(rows, pin="other")
    with pytest.raises(ValueError, match="incomplete"):
        grade(rows[:-1])
    with pytest.raises(ValueError, match="order"):
        grade([rows[1], rows[0], *rows[2:]])
    for change in (dict(wall_ns=0), dict(wall_ns=True), dict(requests=[]), dict(bytes=25)):
        with pytest.raises(ValueError):
            grade([dict(rows[0], **change), *rows[1:]])


def test_plan_required_before_any_install(monkeypatch):
    monkeypatch.setattr(trial, "make_plan", lambda *_: {"check": True})
    monkeypatch.setattr(trial, "record", lambda *_: pytest.fail("would install"))
    monkeypatch.setattr("sys.argv", ["program", "ref", "trial", "first", "--run", "run"])
    with pytest.raises(ValueError, match="inspect"):
        trial.main()
    monkeypatch.setattr("sys.argv", ["program", "ref", "trial", "first", "--plan"])
    assert trial.main() == dict(plan={"check": True}, sha256=trial.fingerprint({"check": True}))
