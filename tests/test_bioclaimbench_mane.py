"""Fixed MANE projection, balanced contrasts and replay checks without model weights."""

from collections import Counter
from copy import deepcopy
from hashlib import sha256
import json
from zipfile import ZipFile

import pytest

from benchmarks.bioclaimbench.studies.mane import panel, score


@pytest.fixture(scope="module")
def bundle():
    return score.setup()


def test_shared_transcripts_and_unused_genes(bundle):
    files, views, items, baseline = bundle
    assert baseline == dict(current=18965, unversioned=18965, version_mismatch=4, different_transcript=23)
    assert files["plan.json"] == (panel.HERE / "plan.json").read_bytes()
    assert sha256(files["plan.json"]).hexdigest() == "ecc5de7b6e8779578bd0e25d65e3bc1c8d6477f3ae602fd123467549a732a313"
    assert set(files) == {"plan.json", "local_gguf.py", "predict.py", "source/raw.jsonl", "raw/raw.jsonl",
                          "bound/assisted.jsonl", "compact/assisted.jsonl"}
    assert len(items) == 81 and len({g["group"] for _, g in items}) == 27
    positions = Counter()
    for i, (task, gold) in enumerate(items):
        handle, = gold["witness"]
        target, = (r for r in task["rows"] if r["row"] == handle)
        assert target["hgnc"] == task["query"]["hgnc"]
        assert gold["value"] == int(target["refseq"].split(".")[-1])
        positions[task["rows"].index(target)] += 1
        original, compact, bound, source = [views[k][i] for k in ("raw", "compact", "bound", "source")]
        assert task == original and compact["kernel"] == bound["kernel"]
        assert set(compact) == set(bound) == set(source) | {"kernel"}
        assert dict(bound, rows=compact["rows"]) == compact
        assert dict(source, kernel=compact["kernel"]) == bound
        assert source["rows"] == [r if r["row"] == handle else {"row": r["row"]} for r in task["rows"]]
        for candidate in (task, compact, bound, source):
            assert [r["row"] for r in task["rows"]] == [r["row"] for r in candidate["rows"]]
            assert candidate["query"] == task["query"] and candidate["instruction"] == task["instruction"]
            assert not set(candidate) & {"value", "witness", "verdict", "group"}
    assert sorted(positions.values()) == [20, 20, 20, 21]


@pytest.mark.parametrize("damage", ["missing", "duplicate", "handle", "stale"])
def test_projection_refuses_ambiguous_and_precomputed_records(bundle, damage):
    task, gold = deepcopy(bundle[2][0])
    target, = (r for r in task["rows"] if r["row"] in gold["witness"])
    if damage == "missing":
        task["rows"].remove(target)
    elif damage == "duplicate":
        task["rows"].append(dict(target, row="extra"))
    elif damage == "handle":
        task["rows"][1]["row"] = task["rows"][2]["row"]
    else:
        task["kernel"] = {"gene_row": "foreign"}
    with pytest.raises(ValueError):
        panel.view(task, "bound")


def test_omitted_hgnc_id_cannot_resolve_to_a_neighbour(tmp_path):
    data = b"HGNC:7\tNM_1.1\tENST01.1\tNM_1.1\tENST01.2\n"
    with pytest.raises(ValueError, match="duplicate"):
        panel.shared(data + data)
    with pytest.raises(ValueError, match="gene"):
        panel.shared(data[6:])
    path = tmp_path / panel.DESIGN["archives"]["1.0"]["url"].split("/")[-1]
    path.write_bytes(data)
    with pytest.raises(ValueError, match="release"):
        panel.project(tmp_path)


def test_replay_binds_prompt_to_view_and_gene(bundle, tmp_path):
    archive = panel.HERE / "traces.zip"
    with ZipFile(archive) as z:
        score.export(tmp_path / "traces", {n: z.read(n) for n in z.namelist()})
    receipt = score.grade(tmp_path / "traces", *bundle)
    assert receipt == json.loads((panel.HERE / "score.json").read_bytes())
    assert receipt["bound_vs_compact"]["genes"] == 27
    for row in receipt["arms"].values():
        assert row["n"] == 162
        assert row["different_suffix"] == 88
        assert row["by_query"]["version_mismatch"]["n"] == 8
    target = tmp_path / "traces/bound/assisted-0.jsonl"
    other = tmp_path / "traces/compact/assisted-0.jsonl"
    target.write_bytes(other.read_bytes())
    with pytest.raises(ValueError, match="malformed trial"):
        score.grade(tmp_path / "traces", *bundle)
