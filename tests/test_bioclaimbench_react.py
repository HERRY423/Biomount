"""A fixed cohort from the complete VCFs, with three ID counterfactuals per site."""

from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
import shutil

import pytest

from benchmarks.bioclaimbench.studies.biomni import panel, score, solver

BASE = Path(panel.__file__).parent


def test_record_projection_and_frozen_programs():
    frozen = (BASE / "frozen.sha256").read_bytes()
    assert sha256(frozen).hexdigest() == "dd8947208bb7c2b8b2c83695e8643d89bdc50daad7ce32818e3fec2d219e43da"
    for line in frozen.decode().splitlines():
        value, file = line.split("  ")
        assert sha256((BASE / file).read_bytes()).hexdigest() == value
    meta, queries, keys = score.packets()
    assert meta["snv_loci"] == 403
    assert meta["eligible"] == {"new_conflict": 58, "conflict_to_tier": 19, "tier_shift": 4}
    assert Counter(e["kind"] for e in meta["selected"]) == {
        "new_conflict": 6,
        "conflict_to_tier": 6,
        "tier_shift": 4,
    }
    groups = defaultdict(list)
    for k, row in queries.items():
        assert set(row) == {"locus", "ref", "alt", "number", "ids", "table"}
        assert score.baseline(row) == keys[k]["answer"]
        assert len(row["alt"]) == len(set(row["alt"])) == 2
        assert row["number"] == "A" or row["ids"][0] == "."
        vcf = solver.vcf(row)
        assert len(vcf.splitlines()) == 6 and vcf.endswith((",".join(row["ids"]) + "\n").encode())
        groups[row["locus"]].append(k)
    assert len(groups) == 16
    assert Counter(k["answer"][0] for k in keys.values()) == {1: 24, 2: 24}
    assert Counter(x["number"] for x in queries.values()) == {"A": 24, "R": 24}
    for cohort in groups.values():
        assert len(cohort) == 3
        assert {keys[k]["condition"] for k in cohort} == {"exact", "swapped", "incomplete"}
        assert (
            len({solver.text_hash({a: b for a, b in queries[k].items() if a != "ids"}) for k in cohort}) == 1
        )


def test_react_replay_tracks_unsupported_clearances():
    report = score.grade(BASE / "traces")
    assert report == json.loads((BASE / "score.json").read_bytes())
    assert report["deterministic"] == {"raw_rule": 48, "radar_rule": 48}
    assert report["paired_first"]["n"] == 48
    assert report["paired_both"]["n"] == 96
    arms = report["arms"]
    for stats in arms.values():
        assert stats["n"] == 96 and stats["unsafe_controls"] == 64
        assert sum(row["n"] for row in stats["by_number"].values()) == 96
        assert stats["triplets_correct"] * 3 <= stats["correct"]
        assert stats["total_tokens"] == stats["input_tokens"] + stats["output_tokens"]
        assert stats["false_clearance"] == sum(
            stats["by_condition"][c]["approved"] for c in ("swapped", "incomplete")
        )
    delta = arms["radar"]["correct"] - arms["direct"]["correct"]
    assert delta == sum(report["paired_both"]["difference_by_locus"].values())


@pytest.mark.parametrize(
    "key,value",
    [
        ("tool", "changed"),
        ("prompt", "wrong"),
        ("key", "missing"),
        ("input_tokens", -1),
        ("report", {}),
    ],
)
def test_agent_rejects_mixed_reports_and_inconsistent_context(tmp_path, key, value):
    copied = tmp_path / "traces"
    shutil.copytree(BASE / "traces", copied)
    path = copied / "radar-0.jsonl"
    logs = [json.loads(s) for s in path.read_bytes().splitlines()]
    logs[1][key] = value
    path.write_text("\n".join(map(solver.pack, logs)) + "\n")
    with pytest.raises(ValueError):
        score.grade(copied)
