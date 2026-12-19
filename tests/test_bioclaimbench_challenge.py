"""A changed family inventory, donor graph or timestamp must survive the blind export."""

from collections import Counter
from hashlib import sha256

import pytest

from benchmarks.bioclaimbench import challenge, kernel_control, local_gguf, method_cases, v2


@pytest.mark.parametrize("seed", [0, 4026, 20261218])
def test_transfer_rubric_and_exact_support(tmp_path, seed):
    suite = challenge.cases(seed)
    assert suite == challenge.cases(seed)
    assert Counter(t["family"] for t, _ in suite) == Counter(t["family"] for t, _ in method_cases.cases(seed))
    assert len({g["group"] for _, g in suite}) == 17
    score = v2.score(suite, [kernel_control.decide(task) for task, _ in suite])
    assert score["grounded"]["n"] == 50 and score["all_contrasts_correct"]["n"] == 17
    for task, key in suite:
        assert key["verdict"] in local_gguf.CHOICES[task["family"]].split()
        if task["family"] == "adjustment":
            assert len(task["query"]["inventory"]) == len(task["rows"]) == key["value"]
        if task["family"] == "citation" and key["verdict"] == "notice_history":
            ids = {r["record"] for r in task["rows"] if r["row"] in key["witness"]}
            assert ids == {"38190", "24073"} and key["value"] == 2
        if key["group"] == "replication/links":
            assert len(task["rows"]) == 9 and key["value"] == 7
    pins = {"raw": "31636dff632c5af2071d8b6a8110c3cce97e1b953462b0ed71bddc2522ccd222",
            "assisted": "378cc1ff53024a27289a89b4d2c649693d85c9f9e5dcfe7a266ea018e694bf30"}
    for arm, pin in pins.items():
        path = tmp_path / arm
        v2.export(suite, path, arm)
        if seed == 4026:
            assert sha256(path.read_bytes()).hexdigest() == pin
        for packet in v2.read(path):
            assert not {"verdict", "answer", "group", "gold"} & packet.keys()
            assert ("kernel" in packet) == (arm == "assisted")


@pytest.mark.parametrize("cases, seed", [(method_cases.cases, 4025), (challenge.cases, 4026)])
def test_tool_observations_alone_are_sufficient_for_the_rubric(cases, seed, monkeypatch):
    """Disclose how much work the tool does before evaluating a model's use of it."""
    from benchmarks.bioclaimbench import compact_trial

    items = cases(seed)
    projected = compact_trial.project([task for task, _ in items])
    # Use only exported observations. Even the query and instructions are withheld.
    monkeypatch.setattr(kernel_control, "inspect", lambda task: task["kernel"])
    reports = []
    for packet in projected:
        assert all(set(row) == {"row"} for row in packet["rows"])
        minimal = {k: packet[k] for k in ("id", "family", "rows", "kernel")}
        reports.append(kernel_control.decide(minimal))
    score = v2.score(items, reports)
    assert score["grounded"]["n"] == 50
    assert score["all_contrasts_correct"]["n"] == 17


def test_answer_reuse_is_measured_separately_from_prompted_models():
    row, = v2.transfer_test(4025, repetitions=1)["observations"]
    assert row == dict(seed=4026, copy_original=[38, 35, 10], copy_to_new=[0, 0, 0],
                       copy_within_new=[8, 4, 0], rules=[50, 16, 0], kernel=[50, 50, 17])


def test_source_pool_changes_fail_closed(monkeypatch):
    monkeypatch.setattr(challenge, "POOL_PIN", "0"*64)
    with pytest.raises(ValueError, match="digest"):
        challenge.cases(4026)
