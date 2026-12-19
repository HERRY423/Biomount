"""Synthetic traces for the offline judge. These are never benchmark results."""

import copy
from hashlib import sha256
from pathlib import Path

import pytest

from benchmarks.bioclaimbench import compact_trial, graph_trial as graph, local_gguf as base, method_cases, trials, v2


def _write(path, records):
    path.write_bytes(b"".join(v2.encoded(row) + b"\n" for row in records))


def _step(prompt, raw):
    return dict(prompt_sha256=graph.pin(prompt), raw=raw, input_tokens=7, output_tokens=1)


def _answer(task):
    prompt, _, aliases = base.prepare(task)
    raw = '{"verdict":"abstain","witness":[],"value":0}'
    return _step(prompt, raw), base.parse(task, aliases, raw)[0]


class _Route:
    def __init__(self, choice):
        self.choice = choice

    def invoke(self, state):
        task = state["task"]
        text, menu = graph.router(task, False)
        letter = next((k for k in menu if menu[k] == self.choice), "?")
        state.update(route=self.choice, decision=_step(text, letter))
        if self.choice != "invalid":
            packet, pin = graph.select(task, self.choice)
            state.update(tool_sha256=pin, tool_ns=int(pin is not None), result=_answer(packet)[0])
        return state


def _logs(root, items):
    direct, routed = root / "direct", root / "routed"
    direct.mkdir()
    routed.mkdir()
    cfg = dict(runner="local_gguf", engine="fixture", threads=1, seed=0, temperature=0,
               context=2048, max_tokens=80, qwen3=False, runner_sha256=base.file_hash(Path(base.__file__)))
    for repeat in (0, 1):
        for arm in ("assisted", "raw", "routed"):
            packets = [v2.packet(t, "raw" if arm == "routed" else arm) for t, _ in items]
            path = (routed if arm == "routed" else direct) / f"{arm}-{repeat}.jsonl"
            config = dict(cfg)
            if arm == "routed":
                config.update(runner="graph_trial", langgraph="1.3.4", sources=graph.sources(), route_limit=2,
                              runner_sha256=base.file_hash(Path(graph.__file__)))
            head = dict(model="fixture", revision="0"*64, config=config, arm=arm, repeat=repeat, load_ns=1,
                        run_id=graph.pin(path.name)[:32],
                        packets_sha256=sha256(b"".join(v2.encoded(t) + b"\n" for t in packets)).hexdigest())
            rows = []
            for i, packet in enumerate(packets):
                if arm == "routed":
                    row = graph.record(_Route(["inspect", "records", "invalid"][i % 3]), packet)
                else:
                    step, answer = _answer(packet)
                    row = dict(step, packet_sha256=v2.digest(packet), answer=answer, error=None)
                rows.append(dict(row, wall_ns=10 + repeat))
            _write(path, [head, *rows])
    return direct, routed


def test_challenge_requires_the_matching_seed_and_case_generator(tmp_path):
    items = v2.method_items(4026, challenge=True)
    direct, routed = _logs(tmp_path, items)
    result = trials.compare(direct, seed=4026, graph=routed, challenge=True)
    assert result["suite"] == "challenge" and result["tasks"] == 50
    for seed, flag in [(4026, False), (4025, True)]:
        with pytest.raises(ValueError):
            trials.compare(direct, seed=seed, graph=routed, challenge=flag)


def test_graph_replays_evidence_and_charges_both_decisions(tmp_path, monkeypatch):
    items = method_cases.cases(33)[:3]
    monkeypatch.setattr(method_cases, "cases", lambda _: items)
    direct, routed = _logs(tmp_path, items)
    table = trials.compare(direct, graph=routed)
    report, run = table["routing"], table["routed"]
    assert report["routes"] == {"inspect": 2, "records": 2, "invalid": 2}
    assert report["decision_tokens"] == 48 and report["tool_ns"] == 2
    assert run["total_tokens"] == sum(v["tokens"] for v in report["by_route"].values()) == 80
    assert run["failure_counts"] == {"invalid_route": 2} and run["explicit_abstentions"] == 4
    assert run["reproducible"]["n"] == report["same_choice"]["n"] == 2
    assert table["raw"]["wall_ns"] == run["wall_ns"] == 63
    p = routed / "routed-0.jsonl"
    original = list(v2.read(p))
    for i, key, value in (
        (0, "config.sources", {}), (0, "config.route_limit", 0), (0, "config.engine", "new"),
        (0, "run_id", graph.pin("raw-0.jsonl")[:32]), (0, "repeat", 1), (0, "revision", "f"*64),
        (0, "packets_sha256", "b"*64), (0, "load_ns", 0), (1, "route", "records"),
        (1, "decision.raw", "?"), (1, "decision.prompt_sha256", ""), (1, "decision.output_tokens", 0),
        (1, "decision.input_tokens", True), (1, "tool_sha256", "c"*64), (1, "tool_ns", 0),
        (1, "response.raw", "[]"), (1, "response.output_tokens", 81), (1, "response.input_tokens", 2048),
        (1, "response.prompt_sha256", "a"*64), (1, "answer.value", False), (1, "wall_ns", 1),
        (2, "tool_sha256", "b"*64), (2, "packet_sha256", "d"*64), (2, "tool_ns", 2),
        (3, "response", original[1]["response"]), (3, "error", None),
    ):
        records = copy.deepcopy(original)
        parent, _, field = key.rpartition(".")
        (records[i][parent] if parent else records[i])[field] = value
        _write(p, records)
        with pytest.raises(ValueError):
            trials.compare(direct, graph=routed)
    for records in (original[:-1], original + [None]):
        _write(p, records)
        with pytest.raises(ValueError):
            trials.compare(direct, graph=routed)
    p.unlink()
    with pytest.raises(ValueError):
        trials.compare(direct, graph=routed)


def test_router_offer_is_blind_and_answers_receive_only_selected_evidence():
    menus = set()
    for task, _ in method_cases.cases(4025):
        text, menu = graph.router(task, False)
        menus.add(menu["A"])
        assert task["id"] not in text and task["instruction"] not in text
        assert all(r["row"] not in text for r in task["rows"])
        assert graph.select(task, "records") == (task, None)
        compact, digest = graph.select(task, "inspect")
        assert compact["rows"] == [{"row": r["row"]} for r in task["rows"]]
        assert digest == v2.digest(v2.packet(task, "assisted")["kernel"])
        with pytest.raises(ValueError):
            graph.select(compact, "inspect")
    assert menus == {"records", "inspect"}


def test_compact_follow_up_requires_distinct_recomputed_packets(tmp_path, monkeypatch):
    from argparse import Namespace
    items = method_cases.cases(33)[:4]
    monkeypatch.setattr(method_cases, "cases", lambda _: items)
    direct, routed = _logs(tmp_path, items)
    dest = tmp_path / "fixed"
    dest.mkdir()
    v2.export(items, tmp_path / "raw.jsonl", "raw")

    def trial(args, arm, rep, digest):
        header = next(v2.read(direct / f"assisted-{rep}.jsonl"))
        source = args.inputs / "assisted.jsonl"
        assert arm == "assisted" and digest == header["revision"]
        header.update(packets_sha256=base.file_hash(source), run_id=graph.pin(f"compact-{rep}")[:32])
        rows = [header]
        for packet, (raw, _) in zip(v2.read(source), items):
            assert packet == graph.select(raw, "inspect")[0]
            step, answer = _answer(packet)
            rows.append(dict(step, answer=answer, packet_sha256=v2.digest(packet), error=None, wall_ns=20+rep))
        _write(args.out / f"assisted-{rep}.jsonl", rows)

    monkeypatch.setattr(base, "trial", trial)
    for i in range(2):
        compact_trial.run(tmp_path, dest, Namespace(sha256="0"*64), i)
    result = trials.compare(direct, graph=routed, compact=dest)
    assert result["projection"]["vs_assisted"]["net_correct"] == 0
    assert result["compact"]["outcomes"] == {"abstain": 8}
    assert result["projection"]["paired_outcomes"]["routed"]["invalid_route"] == {"abstain": 2}
    assert all(t > 0 for t in result["projection"]["projection_ns"])
    assert "compact" not in trials.compare(direct, graph=routed)
    proof = dest / "projection-0.json"
    clean = next(v2.read(proof))
    for field, value in [("trace_sha256", "0"*64), ("sources", {}), ("projection_ns", True),
                         ("projection_ns", 0), ("raw_sha256", ""), ("repeat", 1), ("packets_sha256", "")]:
        _write(proof, [dict(clean, **{field: value})])
        with pytest.raises(ValueError):
            trials.compare(direct, compact=dest)
    _write(proof, [clean])
    log = dest / "assisted-0.jsonl"
    log.write_bytes((direct / log.name).read_bytes())
    _write(proof, [dict(clean, trace_sha256=base.file_hash(log))])
    with pytest.raises(ValueError):
        trials.compare(direct, compact=dest)
