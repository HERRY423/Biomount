"""The judge owns references. A solver receives only the exported packets."""

import copy
import gzip
from hashlib import sha256
import json

import pytest

from benchmarks.bioclaimbench import (
    external_trial, history, kernel_control, local_gguf, method_cases, notice_replay, panel, trials, v2,
)
from biomount import delta_shards


def test_calendar_replay_retains_revisions_and_drops_previous_aliases(tmp_path):
    from scripts.radar_inputs import notices, PINS
    timeline = notice_replay.sources()
    assert len(timeline) == 9 and timeline[-1]["sha256"] == PINS["retractions.csv"]["sha256"]
    export = tmp_path / "current.csv"
    export.write_text("Record ID,OriginalPaperDOI,OriginalPaperPubMedID,RetractionNature,RetractionDate\n"
                      "66501,10.1055/a-2664-7887,40719151,Reinstatement,8/8/2025\n")
    data = b"".join(v2.encoded(row) + b"\n" for row in notices(export))
    entry = dict(day="2026-12-04", bytes=export.stat().st_size, sha256=sha256(export.read_bytes()).hexdigest(),
                 indexable=1, projection_sha256=sha256(data).hexdigest())
    current = notice_replay.project(export, entry)
    projection = tmp_path / "2026-12-04.jsonl.gz"
    projection.write_bytes(gzip.compress(data))
    assert notice_replay.read_projection(tmp_path, entry) == current
    keys, event = current["66501"]
    previous = {"66501": (keys, dict(event, kind="retraction")), "66": (["PMID:1"], dict(event, id="66"))}
    diff = notice_replay.changes(previous, current, previous.keys())
    assert diff["removed"] == diff["revised_kind"] == 1 and diff["added"] == 0
    assert diff["transitions"] == [dict(id="66501", before="retraction", after="reinstatement", original_keys=keys)]
    assert notice_replay.validate(current, {"PMID:1"}, entry, tmp_path)[0] == set(keys)
    assert notice_replay.changes({}, current, {"66501"})["reappeared"] == 1
    export.write_bytes(b"truncated")
    with pytest.raises(ValueError, match="raw notice"):
        notice_replay.project(export, entry)
    projection.write_bytes(gzip.compress(data + data))
    with pytest.raises(ValueError, match="digest"):
        notice_replay.read_projection(tmp_path, entry)


def test_recode_preserves_legacy_labels_and_separates_bad_identity(tmp_path):
    gold = history.truth()
    audit = history.audit(gold)
    assert audit["within_band_or_terminology"] == history.rate(147, 278)
    assert sum(audit["eligible"].values()) == 1056
    end_to_end = history.screen()
    assert end_to_end["precision"] == end_to_end["recall"] == history.rate(236, 236)
    assert end_to_end["no_call"]["comparison_missing"] == 260
    assert end_to_end["no_call"]["invalid_allele"] == 3
    assert not end_to_end["wrong"] and not end_to_end["missing"]
    assert audit["eligible"]["tier_shift"] == audit["eligible"]["conflict_to_tier"] == 34
    assert audit["eligible"]["new_conflict"] == 105 and audit["eligible"]["persistent_conflict"] == 113
    assert audit["invalid_allele"] == ["A140808", "A17210", "A45455"]
    dest = tmp_path / "isolated"
    history.export(dest)
    assert {p.name for p in dest.iterdir()} == set(panel.PINS) | {"TASK.md"}
    assert history.truth(dest) == gold
    (dest / "names.tsv").write_bytes(b"replaced")
    with pytest.raises(ValueError, match="digest"):
        history.truth(dest)
    reports = [{k: x for k, x in r.items() if k != "legacy"} for r in gold.values()]
    assert history.score(gold, reports)["grounded"]["n"] == 1059
    noise = next(r for r in reports if r["transition"] == "same_band")
    noise["transition"] = "tier_shift"
    assert history.score(gold, reports)["noise_as_action"] == history.rate(1, 147)
    noise["lines"] = [True, 1, 1]
    with pytest.raises(ValueError):
        history.score(gold, reports)


def test_month_pair_control_rejects_late_duplicates_and_conceals_accessions(tmp_path):
    from benchmarks.bioclaimbench import clinical_scale as scale

    old = [(f"1\t{pos}\t.\tA\tC".encode(), b"9\t13\tHGNC:1\tPathogenic") for pos in range(1, 8)]
    new = [(k, b"9\t13\tHGNC:1\tBenign") for k, _ in old]
    old.append(old[0])
    new.append(new[1])
    new[2] = (new[2][0], b"9\t13\tHGNC:2\tBenign")
    new[3] = (new[3][0], b"9\t13\tHGNC:1\tcompound label")
    new[4] = (new[4][0], b"9\t13\tHGNC:1\tLikely pathogenic")
    new[5] = old[5]
    out = tmp_path / "input.vcf"
    key = scale.project(old, new, 3, out)
    assert key["strata"] == dict(stable=1, same_band=1, tier_shift=1)
    assert list(key["expected"]) == [6] and key["expected"][6]["matched"] == "GRCh38:1-7-A-C"
    assert b"HGNC" not in out.read_bytes() and b"VCV" not in out.read_bytes()
    assert b"Benign" not in out.read_bytes() and sha256(out.read_bytes()).hexdigest() == key["vcf_sha256"]
    with pytest.raises(ValueError, match="insufficient"):
        list(scale.select(old, new, 4))
    out.rename(tmp_path / "sites.vcf")
    (tmp_path / "control.json").write_text(json.dumps(key))
    with pytest.raises(ValueError, match="million-row control"):
        scale.check(tmp_path)
    with pytest.raises(ValueError, match="incomplete"):
        scale.check(tmp_path, count=4)


def test_blind_packet_reproducible_shuffled_and_source_pinned(tmp_path, monkeypatch):
    items = method_cases.cases(17)
    assert items == method_cases.cases(17) and len(items) == 50
    assert not {t["id"] for t, _ in items} & {t["id"] for t, _ in method_cases.cases(19)}
    assert {t["family"] for t, _ in items} == method_cases.RULES.keys()
    assert len({a["group"] for _, a in items}) == 17
    for arm in trials.ARMS:
        dest = tmp_path / arm
        v2.export(items, dest, arm)
        packets = list(v2.read(dest))
        assert len(packets) == len(items)
        for packet, (task, key) in zip(packets, items):
            assert ("kernel" in packet) == (arm == "assisted")
            packet.pop("kernel", None)
            assert packet == task and not {"group", "answer", "verdict", "witness"} & packet.keys()
            assert key["id"] == task["id"]
        with pytest.raises(FileExistsError):
            v2.export(items, dest, arm)
    monkeypatch.setattr(method_cases, "DE", tmp_path / "assisted")
    with pytest.raises(ValueError, match="digest"):
        method_cases.cases(17)


def test_method_reference_selections_match_radar():
    keys = ["doi:" + r[1].lower() for r in method_cases.RW]
    keys += [r[1].partition(".")[0] for r in method_cases.MANE]
    with delta_shards.Shards() as s:
        rows = s.lookup(keys)
        for identifier, doi, pmid, notice, label in method_cases.RW:
            key = "doi:" + doi.lower()
            assert any(x["id"] == identifier and x["notice"] == notice.lower()
                       and x["kind"] == label.lower().replace(" ", "_") for x in rows[key])
            assert rows[key] == s.lookup(["PMID:" + pmid])["PMID:" + pmid]
        for gene, ref, enst in method_cases.MANE:
            row, = rows[ref.split(".")[0]]
            assert (row["id"], row["after"]) == (gene, [ref, enst])


@pytest.mark.parametrize("seed", [0, 4025, 679823])
def test_controls_reject_status_only_and_order_shortcuts(seed):
    items = method_cases.cases(seed)
    calls = [kernel_control.decide(dict(task, rows=list(reversed(task["rows"])))) for task, _ in items]
    assert v2.score(items, calls[::-1])["all_contrasts_correct"]["rate"] == 1
    counts = v2.controls(items)
    assert counts["history_kernel"]["grounded"]["n"] == 1059
    assert counts["history_text_rule"]["noise_as_action"]["n"] == 147
    assert counts["method_shortcut"]["grounded"] == history.rate(27, 50)
    assert counts["method_shortcut"]["all_contrasts_correct"] == history.rate(2, 17)
    assert counts["method_without_support"]["all_contrasts_correct"]["n"] == 0
    assert counts["method_without_support"]["grounded"]["n"] == 4
    for bad in (calls[:-1], calls + [calls[0]], [dict(calls[0], witness=["foreign"]), *calls[1:]],
                [dict(calls[0], value=True), *calls[1:]]):
        with pytest.raises(ValueError):
            v2.score(items, bad)
    calls[0]["value"] += 1
    result = v2.score(items, calls)
    assert result["verdict_only"]["n"] == 50 and result["grounded"]["n"] == 49


def _test_logs(root, seed=12):
    """Synthetic harness fixtures, no model result."""
    items = method_cases.cases(seed)
    for epoch in range(2):
        for arm in trials.ARMS:
            packets = [v2.packet(t, arm) for t, _ in items]
            meta = dict(model="test", revision="fixture", arm=arm, repeat=epoch,
                        config=dict(runner="external_trial", engine="simulation", timeout=120, adapter_sha256="a"*64,
                                    runner_sha256=external_trial.file_hash(external_trial.__file__)),
                        run_id=f"{epoch}-{arm}", load_ns=None,
                        packets_sha256=sha256(b"".join(v2.encoded(t) + b"\n" for t in packets)).hexdigest())
            with (root / f"{epoch}-{arm}.jsonl").open("wb") as f:
                f.write(v2.encoded(meta) + b"\n")
                for packet in packets:
                    answer = kernel_control.decide(packet)
                    if arm == "raw" and epoch == 0:
                        answer["value"] += 1
                    entry = dict(packet_sha256=v2.digest(packet), prompt_sha256=v2.digest(packet),
                                 answer=answer, input_tokens=None, output_tokens=None,
                                 raw=v2.encoded(answer).decode(), error=None, wall_ns=10 + epoch)
                    f.write(v2.encoded(entry) + b"\n")


def test_comparison_requires_external_raw_outputs_repeats_and_identical_packets(tmp_path):
    _test_logs(tmp_path)
    result = trials.compare(tmp_path, seed=12)
    assert result["raw"]["reproducible"]["n"] == 0 and result["assisted"]["reproducibly_correct"]["n"] == 50
    assert result["paired_first"]["gained"] == 50 and result["raw"]["input_tokens"] is None
    assert result["raw"]["value_only"] == history.rate(50, 100)
    assert result["raw"]["witness_only"] == history.rate(100, 100)
    assert result["raw"]["total_tokens"] is None
    assert result["paired_repeats"] == dict(
        groups=17, tasks=50, repeats=2, net_correct=50, accuracy_difference=.5, leave_one_group_out=[.5, .5],
        group_sensitivity=dict(improved=17, declined=0, tied=0, equal_group_difference=.5,
                               sign_reversals=dict(at_least_as_extreme=2, assignments=2**17)))
    assert result["raw"]["outcomes"] == {"wrong_value": 50, "correct": 50}
    assert result["assisted"]["outcomes"] == {"correct": 100}
    assert result["paired_outcomes"] == {"wrong_value": {"correct": 50}, "correct": {"correct": 50}}
    with pytest.raises(ValueError):
        trials.compare(tmp_path, seed=13)
    p = tmp_path / "0-raw.jsonl"
    log = list(v2.read(p))
    for i, k, bad in [(0, "run_id", "1-raw"), (0, "model", "substitute"), (0, "arm", "assisted"),
                      (0, "packets_sha256", "changed"), (1, "input_tokens", False), (1, "wall_ns", -1),
                      (5, "raw", "{}"), (1, "packet_sha256", "wrong"), (1, "prompt_sha256", "0"*64)]:
        edited = copy.deepcopy(log)
        edited[i][k] = bad
        p.write_bytes(b"".join(v2.encoded(r) + b"\n" for r in edited))
        with pytest.raises(ValueError):
            trials.compare(tmp_path, seed=12)
    p.unlink()
    with pytest.raises(ValueError):
        trials.compare(tmp_path, seed=12)


def test_disjoint_outcomes_keep_execution_failures_and_lost_evidence_separate():
    gold = dict(verdict="supported", witness=["one", "two"], value=1)

    def check(error=None, **answer):
        return trials._outcome(dict(error=error, answer=dict(gold, **answer)), gold)

    assert check(witness=["two", "one"]) == "correct"
    assert check(verdict="falsified", witness=[], value=0) == "wrong_verdict"
    assert check(witness=[]) == "wrong_witness"
    assert check(value=0) == "wrong_value"
    assert check(witness=["one"], value=2) == "wrong_witness_and_value"
    for error, expected in [(None, "abstain"), ("adapter_timeout", "adapter_failure"),
                            ("invalid_output", "invalid_output"), ("invalid_route", "invalid_route")]:
        assert check(error, verdict="abstain", witness=[], value=0) == expected
    assert trials._transitions(["correct", "correct", "abstain"], ["correct", "wrong_witness", "correct"]) == {
        "correct": {"correct": 1, "wrong_witness": 1}, "abstain": {"correct": 1}
    }
    with pytest.raises(ValueError):
        trials._transitions(["correct"], [])


def test_row_shorthand_and_malformed_generations():
    for task, _ in method_cases.cases(2):
        prompt, grammar, keys = local_gguf.prepare(task)
        assert set(keys.values()) == {r["row"] for r in task["rows"]}
        assert all(key not in prompt for key in keys.values())
        report = kernel_control.decide(task)
        short = {v: k for k, v in keys.items()}
        raw = json.dumps(dict(verdict=report["verdict"], value=report["value"],
                              witness=[short[k] for k in report["witness"]]))
        assert local_gguf.parse(task, keys, raw) == (report, None)
        assert report["verdict"] in grammar
        assert local_gguf.parse(task, keys, "[]")[1] == "invalid_output"


@pytest.mark.parametrize("raw", [b'{"x":1,"x":2}', b'{"x":NaN}', b'{"x":1e9999}'])
def test_trial_input_integrity(tmp_path, raw):
    p = tmp_path / "log"
    p.write_bytes(raw)
    with pytest.raises(ValueError):
        list(v2.read(p))


def test_repetitions_do_not_multiply_independent_contrasts():
    from itertools import product

    pairs = [(3, 6), (2, 4), (-1, 4), (0, 6)]
    x = trials._group_sensitivity(pairs)
    assert x["improved"] == 2 and x["declined"] == 1 and x["tied"] == 1
    assert x["equal_group_difference"] == .1875
    # Independent oracle including a zero-effect group shared by all sign patterns.
    changes = [sum(d*s for (d, _), s in zip(pairs, signs)) for signs in product((-1, 1), repeat=4)]
    assert sum(abs(c) >= 4 for c in changes) == 8
    assert x["sign_reversals"] == dict(at_least_as_extreme=4, assignments=8)
    assert x == trials._group_sensitivity([(9*d, 9*n) for d, n in reversed(pairs)])
    same = trials._group_sensitivity([(0, 2), (0, 4)])
    assert same["sign_reversals"] == dict(at_least_as_extreme=1, assignments=1)
