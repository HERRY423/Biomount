"""Independent checks on the action model, information, guarantees and preflight boundary."""

from collections import Counter
from itertools import product
import json
import math
from random import Random

import pytest

import biomount as bm
from biomount import belnap, decision_diagram, evidence_bus, gap_planner, triage
from biomount.brief_cli import main

T = belnap.Truth


def test_feasible_threshold_vectors_and_physical_cost(tmp_path):
    file = tmp_path / "values.tsv"
    file.write_text("id\tpadj\tlog2FoldChange\nX\tNA\tNA\n")
    with bm.session("selectors", root=tmp_path, public=True) as s:
        first = s.bind_table(file, key="id")["X"]
        second = s.bind_table(file, key="id")["X"]
        s.claim("strict", first.padj < .01)
        s.claim("loose", second.padj < .05)
        s.claim("effect", first.log2fc > 1)
        s.claim("opposite", second.log2FoldChange <= 1)
    review = bm.open_session(s.lock, expect_lock=s.receipt["sha256"])
    policy = {"actions": {"strict#1": {"cost": 7}, "effect#1": {"cost": 2}}}
    data = review.gaps(policy)
    assert len(data["ranking"]) == 2
    assert data["guaranteed_plan"]["cost"] == 9
    both = review.triage(policy, limit=2)["proceed"]
    assert len(both) == 2 and all(len(a["targets"]) == 1 for a in both)
    assert {a["targets"][0]["column"] for a in both} == {"padj", "log2FoldChange"}
    loose, strict = [review.rows[name]["root"] for name in ("loose", "strict")]
    by_cost = {r["cost"]: r for r in data["ranking"]}
    assert {(v[strict], v[loose]) for v in by_cost[7]["outcomes"]} == {
        ("supported", "supported"), ("falsified", "supported"), ("falsified", "falsified")}
    assert len(by_cost[2]["outcomes"]) == 2
    with pytest.raises(ValueError, match="duplicate"):
        review.gaps({"actions": {"loose#1": {}, "strict#1": {}}})
    for members, reason in [(["strict#1", "effect#1"], "split"), (["strict#1", "loose#1"], "impossible")]:
        with pytest.raises(ValueError, match=reason):
            review.gaps({"groups": {"assay": {"members": members, "outcomes": [{"p": 1, "states": [True, False]}]}}})


def test_joint_assay_and_zero_mass_conservative_guarantee():
    graph = {"a": ("predicate", []), "b": ("predicate", []), "both": ("all", ["a", "b"])}
    group = {"members": ["both#1", "both#2"], "outcomes": [
        {"states": [True, True], "p": .8}, {"states": [False, False], "p": .2}]}
    policy = {"cost_unit": "usd", "actions": {"assay": {"cost": 5}}, "groups": {"assay": group}}
    result = gap_planner.analyze(graph, {"both": "both"}, {"a": None, "b": None}, policy)
    row, = result["ranking"]
    assert row["members"] == ["a", "b"]
    assert row["information_bits"] == pytest.approx(.72192809488736)
    assert row["bits_per_cost"] == pytest.approx(row["information_bits"] / 5)
    assert result["guaranteed_plan"] == {"actions": ["assay"], "status": "exact", "cost": 5}
    group["outcomes"] += [{"states": [True, False], "p": 0}]
    graph["both"] = ("merge", ["a", "b"])
    plan = gap_planner.analyze(graph, {"both": "both"}, {"a": None, "b": None}, policy)
    assert plan["guaranteed_plan"]["status"] == "unresolvable"
    group["outcomes"][0]["p"] = .9
    with pytest.raises(ValueError, match="sum to one"):
        gap_planner.analyze(graph, {"both": "both"}, {"a": None, "b": None}, policy)


def test_large_shared_graph_exact_and_conservative_fallback(monkeypatch):
    states = {f"v{i:03}": None for i in range(128)}
    graph = {k: ("predicate", []) for k in states}
    graph.update({"joint": ("all", list(states)), "blocked": ("predicate", []),
                  "dead": ("all", ["joint", "blocked"])})
    states["blocked"] = False
    roots = {"dead": "dead", "joint": "joint"}
    result = gap_planner.analyze(graph, roots, states)
    assert result["sensitivity"]["joint"] == {"method": "exact", "factors": 255}
    assert result["guaranteed_plan"]["cost"] == 128
    for action in result["ranking"]:
        assert action["inert_for"] == ["dead"]
        assert action["information_bits"] > 0
        assert action["scenarios"]["falsified"]["joint"] == "falsified"

    def overflow(*args):
        raise decision_diagram.Limit
    monkeypatch.setattr(decision_diagram.Diagram, "build", overflow)
    partial = gap_planner.analyze(graph, {"dead": "dead"}, states)
    assert partial["sensitivity"]["dead"]["method"] == "stratified"
    assert all(a["effect"] == "unclassified" and not a["inert_for"] for a in partial["ranking"])
    assert partial == gap_planner.analyze(graph, {"dead": "dead"}, states)


@pytest.mark.parametrize("outer,inner", [("all", "any"), ("any", "all")])
def test_crossing_pairs_need_distinct_residual_functions(outer, inner):
    # Explicitly order all left inputs before all right inputs. Each pair can
    # expose a prefix state while its ten neighbors are neutral on the suffix.
    keys = [f"{side}{i}" for side in "ab" for i in range(11)]
    current = {k: T.conflicted if i % 2 else T.undetermined for i, k in enumerate(keys)}
    actions = {k: dict(members=[k], patterns=[{k: 1}, {k: 2}], probabilities=[1., 0.]) for k in keys}
    graph = {k: ("predicate", []) for k in keys}
    graph.update({f"pair{i}": (inner, [f"a{i}", f"b{i}"]) for i in range(11)})
    graph["goal"] = (outer, [f"pair{i}" for i in range(11)])
    diagram = decision_diagram.Diagram(keys, actions)
    assert diagram._too_wide(graph, "goal", current, actions)
    with pytest.raises(decision_diagram.Limit):
        diagram.build(graph, list(graph), current, actions)
    assert len(diagram.nodes) == 4
    # An absent outcome, an extra clause wholly inside the selected variables,
    # or a different order invalidates this particular width certificate.
    together = [f"{side}{i}" for i in range(11) for side in "ab"]
    narrow = decision_diagram.Diagram(together, actions)
    assert not narrow._too_wide(graph, "goal", current, actions)
    assert narrow.build(graph, list(graph), current, actions) >= 4
    actions["a0"]["patterns"].pop()
    assert not diagram._too_wide(graph, "goal", current, actions)
    actions["a0"]["patterns"].append({"a0": 2})
    graph["extra"] = (inner, ["a0", "a1"])
    graph["goal"][1].append("extra")
    assert not diagram._too_wide(graph, "goal", current, actions)


def test_strata_are_disjoint_complete_and_share_jitter_at_close_boundaries():
    rng = Random(93)
    for n in (0, 1, 131, 4096):
        for weights in ([1.], [0., .5, 0., .5], [.3, .00001, .00003, .69996], [1 / 7] * 7):
            masks = list(gap_planner._strata(weights, n, rng))
            seen = 0
            for i, (weight, mask) in enumerate(zip(weights, masks)):
                assert not seen & mask
                if weight == 0:
                    assert mask == 0
                seen |= mask
                assert abs(bin(seen).count("1") - n * sum(weights[:i+1])) < 1
            assert len(masks) == len(weights) and seen == (1 << n) - 1
    # Equal priors use independent permutations, even for an exact half split.
    first, second = [next(gap_planner._strata([.5, .5], 4096, rng)) for _ in range(2)]
    assert 950 <= bin(first & second).count("1") <= 1100


def test_bit_parallel_trials_match_individual_replay_with_partial_results():
    graph = {k: ("predicate", []) for k in ("x", "y", "z", "f", "t")}
    graph.update({"m": ("merge", ["t", "f"]), "both": ("all", ["x", "m"]),
                  "either": ("any", ["both", "y"]), "inv": ("not", ["z"]),
                  "decision": ("merge", ["either", "inv"])})
    current = dict(x=T.undetermined, y=T.conflicted, z=T.undetermined, f=T.falsified,
                   t=T.supported, m=T.conflicted)
    actions = {
        "joint": dict(members=["x", "y"], patterns=[dict(x=0, y=3), dict(x=1, y=2), dict(x=2, y=1)],
                      probabilities=[.3, .45, .25]),
        "z": dict(members=["z"], patterns=[dict(z=1), dict(z=2)], probabilities=[.35, .65]),
        "m": dict(members=["m"], patterns=[dict(m=1), dict(m=2)], probabilities=[.55, .45]),
    }
    keys = list(actions)

    def replay(indices):
        state = current.copy()
        for k, j in zip(keys, indices):
            if j is not None:
                state.update({key: T(v) for key, v in actions[k]["patterns"][j].items()})
        for name, (op, refs) in graph.items():
            if name not in state:
                state[name] = belnap.combine(op, [state[k] for k in refs])
        return int(state["decision"])

    samples = 271
    rng = Random(7341)
    masks = [list(gap_planner._strata(actions[k]["probabilities"], samples, rng)) for k in keys]
    draws = [tuple(next(i for i, word in enumerate(row) if word & (1 << bit)) for row in masks)
             for bit in range(samples)]
    observations = [replay(row) for row in draws]
    single, gains, count = gap_planner._scenarios(
        list(graph), graph, current, keys, actions, sample_budget=samples * (len(graph) + len(keys)))
    assert count == samples
    for i, key in enumerate(keys):
        expect = [replay([j if pos == i else None for pos in range(len(keys))])
                  for j in range(len(actions[key]["patterns"]))]
        assert single[i] == expect
        inputs = [row[i] for row in draws]
        joint, px, py = Counter(zip(inputs, observations)), Counter(inputs), Counter(observations)
        info = sum(v / samples * math.log2(samples * v / (px[x] * py[y])) for (x, y), v in joint.items())
        assert gains[i] == pytest.approx(info, abs=1e-12)
    assert gap_planner._scenarios(list(graph), graph, current, keys, actions, sample_budget=0) == (single, {}, 0)


def test_column_major_storage_and_real_factor_overflow():
    # Declaration order separates every pair. Keep sibling factors adjacent.
    n = 64
    states = {f"{x}{i}": None for x in "ab" for i in range(n)}
    graph = {k: ("predicate", []) for k in states}
    graph.update({f"pair{i}": ("any", [f"a{i}", f"b{i}"]) for i in range(n)})
    graph.update({f"x{i}": ("any", [f"a{i}", f"b{i+n//2}"]) for i in range(n//2)})

    def inspect():
        nodes = dict(graph, root=("all", [k for k in graph if k not in states]))
        return gap_planner.analyze(nodes, {"d": "root"}, states)

    result = inspect()
    assert result["sensitivity"]["d"]["method"] == "exact"
    assert result["guaranteed_plan"]["cost"] == 128
    # Cross-linked triples exhaust the real work budget. Even if the rare
    # positive outcome is absent in the samples it must never authorize a skip.
    graph.update({f"c{i}": ("any", [f"a{i}", f"b{(i+1)%n}", f"b{(i*7+3)%n}"])
                  for i in range(n) if (i + 1) % n != (i * 7 + 3) % n})
    result = inspect()
    assert result["sensitivity"]["d"] == {"method": "stratified", "samples": 4096}
    assert result["guaranteed_plan"]["status"] == "unknown" and not result["top_by_value"]
    assert all(not a["inert_for"] and "uncertain_sensitivity" in a["review_reasons"] for a in result["ranking"])


def test_numeric_tool_domain_follows_kind_even_for_two_part_paths():
    # Tool result paths have no probability constraint from a table column name.
    nodes = {"x": {"inputs": [{"handle": "@e1", "path": ["result", "padj"]}], "op": ">", "value": 1}}
    observations = {"x": {"observations": [{"kind": "tool", "handle": "@e1", "source_sha256": "0"*64,
                                            "tool": "fixture", "path": ["result", "padj"]}]}}
    result = gap_planner.analyze({"x": ("predicate", [])}, {"read": "x"}, {"x": None}, nodes=nodes,
                                 observations=observations)
    assert result["ranking"][0]["decision_bits"] == 1


def test_exhaustive_oracle_for_random_shared_graphs():
    rng = Random(20261218)
    for _ in range(120):
        states = {f"q{i}": rng.choice((None, "conflicted", True, False)) for i in range(4)}
        graph = {k: ("predicate", []) for k in states}
        for i in range(5):
            op = rng.choice(("all", "any", "merge", "not"))
            name = "g" + str(i)
            graph[name] = (op, rng.sample(list(graph), 1 if op == "not" else 2))
        report = gap_planner.analyze(graph, {"goal": name}, states)
        actions = {r["node"]: r for r in report["ranking"]}
        keys = sorted(actions)
        results, bad, hist = {}, set(), Counter()
        for mask in product(range(3), repeat=len(keys)):
            change = {k: T(v) for k, v in zip(keys, mask) if v}
            table = {k: T.of(v) for k, v in states.items()}
            for k, (op, refs) in graph.items():
                if k in change:
                    table[k] = change[k]
                elif op != "predicate":
                    table[k] = belnap.combine(op, (table[r] for r in refs))
            actual = results[mask] = table[name]
            if actual in (T.conflicted, T.undetermined):
                bad.add(frozenset(change))
            if all(mask):
                hist[actual] += 1
        for i, k in enumerate(keys):
            inert = all(out == results[mask[:i]+(0,)+mask[i+1:]] for mask, out in results.items())
            assert inert == ("goal" in actions[k]["inert_for"])
            if report["open_claims"]:
                pairs = Counter((mask[i], value) for mask, value in results.items() if all(mask))
                gain = sum(n * math.log2(2 * n / hist[y]) for (_, y), n in pairs.items()) / 2**len(keys)
                assert actions[k]["information_bits"] == pytest.approx(gain, abs=1e-11)
        if report["open_claims"]:
            possible = {frozenset(k for k, v in zip(keys, mask) if v)
                        for mask in product((0, 1), repeat=len(keys))} - bad
            minimal = {s for s in possible if not any(other < s for other in possible)}
            assert {frozenset(s) for s in report["goals"]["goal"]["minimal_sets"]} == minimal
            safe = [s for s in possible if not any(s <= counter for counter in bad)]
            plan = report["guaranteed_plan"]
            if safe:
                assert frozenset(plan["actions"]) in safe and plan["cost"] == min(map(len, safe))
            else:
                assert plan["status"] == "unresolvable"


def test_prior_never_supplies_an_experimental_bit_and_costs_gate_work(tmp_path, capsys):
    measured, virtual = tmp_path / "records.tsv", tmp_path / "prediction.tsv"
    measured.write_text("id\tvalue\nA\tNA\nB\tNA\nC\tNA\nD\t0\n")
    virtual.write_text("id\tscore\nA\t0.99\n")
    with bm.session("prior", root=tmp_path, public=True) as s:
        m = s.bind_table(measured, key="id", evidence_type="experimental")
        sim = s.bind_table(virtual, key="id", evidence_type="in_silico_prior")
        s.claim("predicted", m["A"].value > 0)
        s.claim("independent", m["B"].value > 0)
        s.claim("inert", (m["C"].value > 1) & (m["D"].value > 1))
        s.prior("predicted#1", sim["A"].score, model="simulation")
    view = bm.open_session(s.lock, expect_lock=s.receipt["sha256"])
    initial = view.statement()
    policy = {"actions": {"predicted#1": {"kind": "measurement", "cost": 1},
                         "independent#1": {"kind": "measurement", "cost": 2}}, "cost_unit": "tokens"}
    result = view.gaps(policy)
    assert result["open_claims"] == ["independent", "predicted"]
    a, = [a for a in result["ranking"] if "prior" in a]
    assert a["prior"]["type"] == "in_silico_prior" and a["prior"]["p_support"] == .99
    assert a["decision_bits"] == pytest.approx(.0807931359)
    take = view.triage(policy)
    assert take["proceed"][0]["node"] == view.rows["independent"]["root"]
    assert take["selected_cost"] == 2 and take["skip_inert"][0]["inert_for"] == ["inert"]
    assert view.triage(policy, limit=2, budget=1)["proceed"][0]["node"] == a["node"]
    assert view.triage(policy, budget=0)["proceed"] == []
    assert view.statement() == initial and view.rows["predicted"]["current"] == "undetermined"
    cfg, out = tmp_path / "policy.json", tmp_path / "decision.json"
    cfg.write_text(json.dumps(policy))
    args = ["triage", "--locked", str(s.lock), "--expect-lock", view.pin, "--policy", str(cfg)]
    assert main(args+["--out", str(out)]) == 0
    assert json.loads(capsys.readouterr().out)["counts"]["proceed"] == 1
    assert main(args+["--verify", str(out)]) == 0
    assert main(args+["--budget", "0", "--verify", str(out)]) == 2
    with pytest.raises(ValueError, match="prior"):
        with bm.session("bad", root=tmp_path / "bad", public=True) as bad:
            x = bad.bind_table(virtual, key="id", evidence_type="in_silico_prior")
            bad.claim("observed", x["A"].score > 0)
    assert not (tmp_path / "bad/biomount.lock").exists()


def test_conflict_witness_pair_and_mcp_owner_only(tmp_path):
    record = tmp_path / "evidence.tsv"
    record.write_text("id\tv\nA\t5\nB\t-2\n")
    with bm.session("conflict", root=tmp_path, public=True) as s:
        t = s.bind_table(record, key="id")
        s.claim("conflict", s.merge(t["A"].v > 0, t["B"].v > 0))
    review = bm.open_session(s.lock, expect_lock=s.receipt["sha256"])
    result = triage.plan(review)
    pair, = result["conflicts"]
    assert pair["witness_relation"] == "distinct_readings"
    for key, line, expected in (("support", 2, 5), ("refute", 3, -2)):
        row, = pair[key][0]["observations"]
        assert (row["line"], row["actual"]) == (line, expected)
    assert result["proceed"] == [] and "adjudicate_conflict" in result["review"][0]["reasons"]
    author = evidence_bus.Channel(review, author=True)
    tool, = [t for t in author.tools if t["name"] == "evidence_triage"]
    assert tool["annotations"]["readOnlyHint"]
    assert tool["annotations"]["openWorldHint"] is False
    request = {"name": "evidence_triage", "arguments": {}}
    reply = author.handle_bus("tools/call", request, [None])
    assert reply["structuredContent"]["conflicts"] == [pair]
    assert json.loads(reply["content"][0]["text"]) == result["counts"]
    assert "evidence_triage" not in {t["name"] for t in evidence_bus.Channel(review).tools}
    for bad in ({"cache": "path"}, {"native": "bad"}, {"limit": 11}, {"budget": True}):
        request["arguments"] = bad
        assert author.handle_bus("tools/call", request, [None])["isError"]


def test_held_retractions_and_reopenable_roots(tmp_path):
    (tmp_path / "base.tsv").write_text("id\tv\nA\t1\nB\tNA\nC\tNA\nD\t-1\n")
    with bm.session("guard", root=tmp_path, public=True) as s:
        clean = s.bind_table(tmp_path / "base.tsv", key="id")
        revoked = s.bind_table(tmp_path / "base.tsv", key="id", retracted=True)
        s.claim("may-conflict", s.merge(clean["A"].v > 0, clean["B"].v > 0))
        s.claim("withdrawn", (revoked["A"].v > 0) & (clean["C"].v > 0))
        s.claim("masked", (clean["D"].v > 0) & (clean["B"].v > 0))
    review = bm.open_session(s.lock, expect_lock=s.receipt["sha256"])
    result = review.triage(limit=50)
    assert result["skip_settled"] == [{"claim": "masked", "state": "falsified"}]
    assert {k for item in result["review"] for k in item["reasons"]} == {"can_reopen_decision", "retracted_source"}
    assert result["proceed"] == []
    with bm.evidence_cache(tmp_path / "db") as cache:
        pin = cache.index(s.lock, expect_lock=review.pin)["snapshot_sha256"]
        assert cache.triage(pin, limit=50) == dict(result, snapshot_sha256=pin)
        check = lambda key: [">", ["@e1", key, "v"], 0]
        merged = cache.query(pin, ["merge", check("A"), check("B")])
        assert merged["state"] == "supported" and merged["decision"] == "defer"


def test_cost_rounding_and_untrusted_policy(tmp_path):
    (tmp_path / "set.tsv").write_text("id\tv\nA\tNA\nB\tNA\n")
    with bm.session("price", root=tmp_path, public=True) as s:
        data = s.bind_table(tmp_path / "set.tsv", key="id")
        s.claim("a", data["A"].v > 0)
        s.claim("b", data["B"].v > 0)
    review = bm.open_session(s.lock, expect_lock=s.receipt["sha256"])
    policy = {"actions": {"a#1": {"cost": .1}, "b#1": {"cost": .2}}, "cost_unit": "usd"}
    result = review.triage(policy, budget=.3, limit=2)
    assert len(result["proceed"]) == 2 and result["selected_cost"] == .3
    for invalid in (True, -1, math.inf, 1e-310, math.nan):
        policy["actions"]["a#1"]["cost"] = invalid
        with pytest.raises(ValueError):
            review.triage(policy)
    bad = tmp_path / "policy.json"
    bad.write_text("null")
    assert main(["triage", "--locked", str(s.lock), "--policy", str(bad)]) == 2


def test_joint_information_matches_independent_weighted_enumeration(monkeypatch):
    # Several decisions share a switch. Their joint outcome can reveal at
    # most one bit about that switch per unit of priority.
    graph = {v: ("predicate", []) for v in "abc"}
    graph.update({"ab": ("all", ["a", "b"]), "ac": ("any", ["a", "c"]),
                  "third": ("merge", ["ab", "ac"])})
    roots = {"ab": "ab", "ac": "ac", "copy": "ab", "third": "third"}
    states = dict.fromkeys("abc")
    probabilities = {"a": .3, "b": .4, "c": .75}
    priorities = {"ab": 3, "ac": 1, "copy": 2, "third": 2}
    policy = {"weights": priorities, "actions": {k: {"p_support": p} for k, p in probabilities.items()}}
    result = gap_planner.analyze(graph, roots, states, policy)
    for action in result["ranking"]:
        k = action["node"]
        affected = set(next(iter(action["scenarios"].values()))) - set(action["inert_for"])
        total = 0.
        for level in range(1, max(priorities.values()) + 1):
            decisions = [r for r in sorted(affected) if priorities[r] >= level]
            counts, xs, ys = Counter(), Counter(), Counter()
            for values in product((True, False), repeat=3):
                sample = dict(zip("abc", values))
                weight = math.prod(p if sample[j] else 1-p for j, p in probabilities.items())
                table = belnap.Radar(graph, roots, sample).values
                x, y = sample[k], tuple(table[roots[name]] for name in decisions)
                counts[x, y] += weight
                xs[x] += weight
                ys[y] += weight
            total += sum(p * math.log2(p / (xs[x] * ys[y])) for (x, y), p in counts.items())
        assert action["gain_method"] == "exact"
        assert action["decision_bits"] == pytest.approx(total, abs=1e-11)
    def exhausted(*args):
        raise decision_diagram.Limit
    monkeypatch.setattr(decision_diagram, "joint_gain", exhausted)
    limited = gap_planner.analyze(graph, roots, states, policy)
    assert not limited["top_by_value"]
    assert all(item["gain_method"] == "lower_bound" and "joint_information_bound" in item["review_reasons"]
               for item in limited["ranking"])


def test_joint_window_and_identical_outputs_never_exceed_action_entropy(tmp_path):
    from pathlib import Path
    import shutil

    path = Path(__file__).resolve().parents[1] / "examples/planning/preflight"
    folder = shutil.copytree(path, tmp_path / "plan")
    assert main(["lock", "--root", str(folder), "--plan", "plan.json"]) == 0
    lock = folder / "biomount.lock"
    from hashlib import sha256
    review = bm.open_session(lock, expect_lock=sha256(lock.read_bytes()).hexdigest())
    cfg = json.loads((folder / "policy.json").read_bytes())
    report = review.gaps(cfg)
    actions = {a["node"]: a for a in report["ranking"]}
    assay = actions["panel"]
    assert assay["decision_bits"] == pytest.approx(-.8 * math.log2(.8) - .2 * math.log2(.1))
    thresholds, = [a for a in actions.values() if len(a["members"]) == 2 and a["node"] != "panel"]
    assert thresholds["information_bits"] > math.log2(3)
    assert thresholds["decision_bits"] == pytest.approx(math.log2(3))
    assert report["guaranteed_plan"]["cost"] == 701
    default = review.triage(cfg)
    assert default["counts"] == {"skip_settled": 3, "skip_inert": 1, "conflicts": 1,
                                 "review": 1, "proceed": 1, "defer": 3}
    assert default["proceed"][0]["node"] == review.rows["independent"]["root"]
    target, = default["proceed"][0]["targets"]
    assert target["table"] == "measured" and target["path"] == ["DEMO:5", "score"]
    assert target["evidence_type"] == "experimental"
    assert target["source_sha256"] == sha256((folder / "measured.tsv").read_bytes()).hexdigest()
    extra = review.triage(cfg, limit=4)["proceed"]
    panel, = [a for a in extra if a["node"] == "panel"]
    assert [v["path"][0] for v in panel["targets"]] == ["DEMO:6", "DEMO:7"]
    assert all(a["gain_method"] == "exact" and all(v["table"] == "measured" for v in a["targets"]) for a in extra)
    assert review.rows["predicted"]["current"] == "undetermined"
    with bm.evidence_cache(tmp_path / "db") as cache:
        pin = cache.index(lock, expect_lock=review.pin)["snapshot_sha256"]
        assert cache.triage(pin, cfg) == dict(default, snapshot_sha256=pin)
        for name, expected in (("query", "supported"), ("negative", "falsified")):
            answer = cache.query(pin, json.loads((folder / (name+".json")).read_bytes()))
            assert answer["level"] == "L2" and answer["state"] == expected


def test_prior_is_not_observed_through_a_second_binding(tmp_path):
    original = tmp_path / "scores.tsv"
    raw = "id\tprobability\tother\nA\t.7\t.5\n"
    original.write_text(raw)
    with pytest.raises(ValueError, match="prior source"):
        with bm.session("guard", root=tmp_path / "session", public=True) as s:
            s.bind_table(original, key="id", evidence_type="in_silico_prior")
            other = s.bind_table(original, key="id", evidence_type="experimental")
            s.claim("invalid", other["A"].probability > .5)
    tables = {k: dict(role="source", key="id", path=original.name, evidence_type=k, project=True)
              for k in ("experimental", "in_silico_prior")}
    spec = dict(name="guard", public=True, tables=tables,
                claims={"invalid": [">", ["experimental", "A", "other"], .5]},
                priors={"invalid#1": {"source": ["in_silico_prior", "A", "probability"], "model": "v1"}})
    (tmp_path / "plan.json").write_text(json.dumps(spec))
    assert main(["lock", "--root", str(tmp_path), "--plan", "plan.json"]) == 2
    assert not (tmp_path / "biomount.lock").exists()


def test_inconclusive_assay_is_not_a_guaranteed_resolution():
    plan = {"a": ("predicate", []), "b": ("predicate", []), "joint": ("all", ["a", "b"])}
    group = {"members": ["a", "b"], "outcomes": [
        {"p": .4, "states": [True, True]}, {"p": .4, "states": [False, False]},
        {"p": .2, "states": [None, None]}]}
    result = gap_planner.analyze(plan, {"target": "joint"}, {"a": None, "b": None},
                                 {"groups": {"assay": group}})
    action, = result["ranking"]
    assert action["scenarios"]["outcome_3"]["target"] == "undetermined"
    assert action["expected_resolved_weight"] == .8
    assert action["decision_bits"] == pytest.approx(.8)
    assert action["information_bits"] > 1  # the raw diagnostic includes whether the assay returned
    assert result["guaranteed_plan"] == {"status": "unresolvable"}


def test_measurement_failure_is_never_paid_as_discovery(tmp_path):
    table = tmp_path / "measurements.tsv"
    table.write_text("id\tv\nA\tNA\nB\tNA\n")
    with bm.session("failure", root=tmp_path, public=True) as s:
        data = s.bind_table(table, key="id")
        s.claim("a", data["A"].v > 0)
        s.claim("b", data["B"].v > 0)
    view = bm.open_session(s.lock, expect_lock=s.receipt["sha256"])
    cfg = {"actions": {"a#1": {"p_no_result": .5}, "b#1": {"p_support": .2}}}
    full = view.gaps(cfg)
    a, = [x for x in full["ranking"] if x["node"] == view.rows["a"]["root"]]
    assert a["probabilities"] == [.25, .25, .5]
    assert a["decision_bits"] == .5 and a["information_bits"] == 1.5
    assert view.triage(cfg)["proceed"][0]["node"] == view.rows["b"]["root"]
    cfg["actions"]["a#1"].update(p_support=1)
    assert view.gaps(cfg)["top_by_value"] == [view.rows["b"]["root"]]
    for p in (True, -.01, 1.1):
        cfg["actions"]["a#1"]["p_no_result"] = p
        with pytest.raises(ValueError):
            view.gaps(cfg)


def test_partial_panel_credit_is_conditional_on_returned_fields():
    graph = {k: ("predicate", []) for k in ("a", "b")}
    panel = dict(members=["a", "b"], outcomes=[
        {"states": [True, None], "p": .25}, {"states": [False, None], "p": .25},
        {"states": [True, False], "p": .4}, {"states": [True, True], "p": .1}])
    policy = {"groups": {"panel": panel}, "weights": {"a": 3, "b": 1}}
    data = gap_planner.analyze(graph, {k: k for k in graph}, dict.fromkeys(graph), policy)
    row, = data["ranking"]
    assert row["no_result_for"] == [["b"], ["b"], [], []]
    assert row["decision_bits"] == pytest.approx(1.5 + .5 * decision_diagram.entropy([.8, .2]))
    policy["actions"] = {"panel": {"p_no_result": .2}}
    with pytest.raises(ValueError, match="joint table"):
        gap_planner.analyze(graph, {k: k for k in graph}, dict.fromkeys(graph), policy)
