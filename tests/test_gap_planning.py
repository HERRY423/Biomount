"""The hypothetical branch never earns an evidence receipt or changes the saved graph."""

from hashlib import sha256
import itertools
import json
from pathlib import Path
import shutil

import pytest

import biomount as bm
from biomount import belnap, claim_packs, evidence_bus, gap_planner, study
from biomount.brief_cli import main

ROOT = Path(__file__).resolve().parents[1]


def cli(capsys, *args, code=0):
    assert main(["--mode", "offline", *map(str, args)]) == code
    stdout = capsys.readouterr().out
    return json.loads(stdout) if stdout else None


def test_flip_not_singleton_dead_end_and_disputed_merge():
    leaves = {"u": None, "v": None, "a": True, "b": False, "p": "conflicted", "q": "conflicted"}
    plan = {k: ("predicate", []) for k in leaves}
    plan.update(failed=("all", ["b", "u"]), pair=("merge", ["p", "q"]),
                direct=("any", ["b", "v"]), disputed=("merge", ["a", "b"]))
    roots = {k: k for k in ("failed", "pair", "direct", "disputed")}
    result = gap_planner.analyze(plan, roots, leaves)
    rank = {a["node"]: a for a in result["ranking"]}
    assert rank["u"]["effect"] == "inert" and rank["u"]["inert_for"] == ["failed"]
    assert rank["p"]["effect"] == rank["q"]["effect"] == "joint_only"
    assert rank["disputed"]["adjudication"] and rank["disputed"]["guaranteed_weight"] == 1
    assert result["guaranteed_plan"]["status"] == "unresolvable"
    assert rank["v"]["scenarios"]["supported"]["direct"] == "supported"
    assert rank["v"]["information_bits"] == 1
    assert leaves["p"] == "conflicted" and leaves["v"] is None


def test_policy_counts_shared_weight_once_and_scales_past_eight():
    leaves = {f"leaf{i}": None for i in range(9)}
    graph = {k: ("predicate", []) for k in leaves}
    graph.update(big=("all", list(leaves)))
    result = gap_planner.analyze(graph, {"big": "big"}, leaves)
    assert result["guaranteed_plan"] == {"status": "exact", "actions": sorted(leaves), "cost": 9}
    assert all(row["effect"] == "direct" and row["information_bits"] == pytest.approx(0.001955882109149)
               for row in result["ranking"])
    roots = {"a": "leaf1", "b": "leaf1"}
    result = gap_planner.analyze(graph, roots, leaves, {"actions": {"a#1": {"cost": 7}}})
    assert result["guaranteed_plan"] == {"status": "exact", "actions": ["leaf1"], "cost": 7}
    for config in ({"weights": {"a": -1}}, {"actions": {"a#1": {"p_support": 1.1}}},
                   {"actions": {"b#1": {"cost": True}}}, {"actions": {"a#1": {}, "b#1": {}}},
                   {"actions": {"x#1": {}}}, {"weights": {"b": float("nan")}}):
        with pytest.raises(ValueError):
            gap_planner.analyze(graph, roots, leaves, config)


def test_every_binary_gate_minimum_agrees_with_exhaustive_assignment():
    for op, a, b in itertools.product(("all", "any", "merge"), (None, "conflicted"), (None, "conflicted")):
        graph = dict(a=("predicate", []), b=("predicate", []), outcome=(op, ["a", "b"]))
        values = {"a": a, "b": b}
        result = gap_planner.analyze(graph, {"goal": "outcome"}, values)
        if not result["open_claims"]:
            continue
        bad = []
        for x, y in itertools.product((None, True, False), repeat=2):
            updates = {k: v for k, v in (("a", x), ("b", y)) if v is not None}
            state = belnap.combine(op, [updates.get("a", a), updates.get("b", b)])
            if state.name in ("undetermined", "conflicted"):
                bad.append(set(updates))
        valid = [keys for keys in (set(), {"a"}, {"b"}, {"a", "b"}) if not any(keys <= s for s in bad)]
        best = result["guaranteed_plan"]
        if valid:
            assert set(best["actions"]) in valid and best["cost"] == min(map(len, valid))
        else:
            assert best["status"] == "unresolvable"


def test_pinned_top_three_and_no_mutation(tmp_path, capsys):
    root = tmp_path / "review"
    shutil.copytree(ROOT / "examples/planning", root)
    info = cli(capsys, "lock", "--plan", "plan.json", "--root", root)
    lock = root / "biomount.lock"
    model = bm.open_session(lock, expect_lock=info["sha256"])
    stamp = model.statement()
    policy = root / "policy.json"
    out = root / "gaps.json"
    args = ["gaps", "--locked", lock, "--policy", policy, "--expect-lock", model.pin]
    result = cli(capsys, *args, "--out", out, "--html", root / "gaps.html")
    assert result == cli(capsys, *args, "--verify", out)
    assert model.statement() == stamp and sha256(lock.read_bytes()).hexdigest() == model.pin
    assert result["guaranteed_plan"]["cost"] == 5
    expected = [model.rows[n]["root"] for n in ("identity", "citation", "independent")]
    assert result["top_by_resolution"] == expected
    # Resolving a dispute could help, but only an adjudicator can do it.
    assert result["top_by_information"] == result["top_by_value"] == [expected[0], expected[2]]
    assert result["review_required"] == [expected[1]]
    assert [a["expected_resolved_weight"] for a in result["ranking"]] == [7.5, 2.5, 3, 0]
    assert result["ranking"][3]["inert_for"] == ["masked"]
    assert result["ranking"][0]["information_bits"] == pytest.approx(7.311278124459)
    assert model.gaps(json.loads(policy.read_text()))["ranking"] == result["ranking"]
    assert "default-src 'none'" in (root / "gaps.html").read_text()
    policy.write_text("{}")
    cli(capsys, *args, "--verify", out, code=2)
    cli(capsys, "gaps", "--locked", lock, "--expect-lock", "0"*64, code=2)
    assert cli(capsys, "watch", "--locked", lock, "--radar") == model.radar
    cli(capsys, "publish", "--locked", lock, "--out", root / "crate")
    stmt = json.loads((root / "crate/statement.json").read_bytes())
    extension = stmt["predicate"]["discovery"]
    assert extension["lock_sha256"] == model.pin and len(extension["families"]) == 2
    assert len(extension["nodes"]) == len(model.plan)
    assert cli(capsys, "publish", "--locked", lock, "--verify", root / "crate")["statement_sha256"] == stamp
    family = root / "family.txt"
    family.write_text("A\n")
    cli(capsys, *args, code=2)


def test_raw_nfcore_vcf_table_paper_and_reference_together(tmp_path, upstream, capsys):
    de = upstream("treatment_mCherry_hND6_.deseq2.results.tsv")
    vcf = upstream("clinvar_20261208_papu.vcf.gz")
    shutil.copyfile(de, tmp_path / "de.tsv")
    shutil.copyfile(vcf, tmp_path / "sites.vcf.gz")
    (tmp_path / "paper.md").write_text("Evidence for ENSMUSG00000076613.\n")
    (tmp_path / "params.json").write_text('{"clinvar_vcf":"sites.vcf.gz","genome":"GRCh38"}')
    plan = dict(name="bridge", public=True, paper="paper.md", bindings=[["signal", "1", "ENSMUSG00000076613", "fig1"]],
                tables={"database": dict(role="source", path="sites.vcf.gz", assembly="GRCh38", key="allele"),
                        "de": dict(role="artifact", path="de.tsv", key="gene_id")},
                claims={"site": ["in", ["database", "GRCh38:Y-284151-T-A", "ID"], ["4484081", "other"]],
                        "signal": ["between", ["de", "ENSMUSG00000076613", "padj"], [0, 0.05]],
                        "gap": ["<", ["de", "ENSMUSG00000023978", "padj"], 0.05]})
    (tmp_path / "plan.json").write_text(json.dumps(plan))
    lock = tmp_path / "biomount.lock"
    args = ["lock", "--root", tmp_path, "--plan", "plan.json", "--workflow", "nf-core/differentialabundance",
            "--revision", "control", "--params", "params.json"]
    cli(capsys, *args, "--expect-sources", "0"*64, code=2)
    assert not lock.exists()
    result = cli(capsys, *args)
    assert result["summary"]["supported"] == 2 and result["summary"]["undetermined"] == 1
    auth = ["--locked", lock, "--expect-lock", result["sha256"]]
    assert len(cli(capsys, "gaps", *auth)["ranking"]) == 1
    trace = cli(capsys, "trace", *auth)
    assert trace["bindings"]["bindings"][0]["output"] == "fig1"
    assert trace["sources"]["tables"]["database"]["current"] == sha256(vcf.read_bytes()).hexdigest()
    assert trace["artifacts"]["tables"]["de"]["current"] == sha256(de.read_bytes()).hexdigest()
    for file in ("plan.json", "params.json", "paper.md", "de.tsv", "sites.vcf.gz"):
        path = tmp_path / file
        original = path.read_bytes()
        path.write_bytes(original + b" ")
        cli(capsys, "gaps", *auth, code=2)
        path.write_bytes(original)
    schema = pytest.importorskip("jsonschema")
    schema.validate(json.loads(lock.read_bytes()), json.loads((ROOT / "schemas/lock-v2.schema.json").read_bytes()))


def test_private_and_earlier_locks(tmp_path, capsys):
    study.init_pair(tmp_path / "old")
    cli(capsys, "lock", tmp_path / "old")
    assert cli(capsys, "gaps", "--locked", tmp_path / "old/biomount.lock")["ranking"] == []
    raw = tmp_path / "a.tsv"
    raw.write_text("id\tv\na\tNA\n")
    with bm.session("hidden", root=tmp_path) as session:
        session.claim("private", session.bind_table(raw, key="id")["a"].v > 1)
    out = tmp_path / "unsafe.json"
    cli(capsys, "gaps", "--locked", session.lock, "--out", out, code=2)
    assert not out.exists()


def test_installed_planning_profiles_are_data_only(tmp_path):
    registry = ROOT / "packs/registry.json"
    for name in ("target/validation-dossier", "paper/retraction-shield", "rnaseq/donor-review",
                 "acmg/clingen-bayesian", "protein/design-evidence"):
        out = tmp_path / (name.split("/")[1] + ".json")
        result = claim_packs.check(name, registry, out=out, row="ID99")
        assert result["synthetic_controls"]
        assert all(v == ["supported", "falsified"] for v in result["replayed"].values())
        assert json.loads(out.read_bytes())["public"] is False
        assert "ID99" in out.read_text() and "@row" not in out.read_text()


def test_author_mcp_plan_is_read_only_and_receiver_stays_separate(tmp_path):
    from biomount.server import RpcError
    raw = tmp_path / "file.tsv"
    raw.write_text("id\tv\nitem\tNA\n")
    with bm.session("scope", root=tmp_path, public=True) as owner:
        field = owner.bind_table(raw, key="id")["item"].v
        owner.claim("two", (field > 1) & (field < 3))
    review = bm.open_session(owner.lock, expect_lock=owner.receipt["sha256"])
    author = evidence_bus.Channel(review, author=True)
    receiver = evidence_bus.Channel(review)
    request = {"name": "evidence_gaps", "arguments": {}}
    result = author.handle_bus("tools/call", request, [None])["structuredContent"]
    assert result["lock_sha256"] == review.pin
    assert len(result["shared_selectors"]) == 1
    action, = result["ranking"]
    assert len(action["members"]) == 2 and len(action["outcomes"]) == 3
    assert action["information_bits"] == pytest.approx(0.918295834054)
    assert result["guaranteed_plan"]["cost"] == 1
    with pytest.raises(RpcError):
        receiver.handle_bus("tools/call", request, [None])
    request["arguments"]["native"] = "must-not-load"
    assert author.handle_bus("tools/call", request, [None])["isError"]


def test_legacy_v2_gaps_and_tampered_inputs(tmp_path, capsys):
    root = tmp_path
    (root/"old.tsv").write_text("gene_id\tpadj\nitem\t0.1\n")
    (root/"new.tsv").write_text("gene_id\tpadj\nitem\tNA\n")
    (root/"params.json").write_text("{}")
    lock = root / "biomount.lock"
    cli(capsys, "lock", "--root", root, "--out", lock, "--workflow", "nf-core/rnaseq",
        "--revision", "test", "--params", root/"params.json", "--key", "gene_id", "--row", "item",
        "--table", root/"new.tsv", "--before", root/"old.tsv", "--test", "padj", "<", "0.05",
        "--public-table")
    gaps = cli(capsys, "gaps", "--locked", lock)
    assert gaps["open_claims"] == ["result"] and gaps["ranking"][0]["label"] == "padj"
    (root/"new.tsv").write_text("gene_id\tpadj\nitem\t0.2\n")
    cli(capsys, "gaps", "--locked", lock, code=2)


def test_every_missing_adjustment_against_direct_table_scan(tmp_path, upstream, capsys):
    import csv
    from examples.planning.rna import prepare
    source = upstream("treatment_mCherry_hND6_.deseq2.results.tsv")
    folder = tmp_path / "all-missing"
    prepare(folder, source)
    receipt = cli(capsys, "lock", "--root", folder, "--plan", "plan.json")
    gaps = cli(capsys, "gaps", "--locked", folder / "biomount.lock", "--expect-lock", receipt["sha256"])
    expected = {}
    for row in csv.DictReader(source.read_text().splitlines(), delimiter="\t"):
        if row["padj"] == "NA":
            x = float(row["log2FoldChange"])
            expected[row["gene_id"]] = sum([x > 0.5, x > 1, x > 2, x > 1 and float(row["baseMean"]) > 100])
    rank = gaps["ranking"]
    assert len(rank) == len(expected) == 22
    assert len(gaps["open_claims"]) == sum(expected.values()) == 15
    assert gaps["guaranteed_plan"]["cost"] == 7
    # The same missing p-value behind several passing effect thresholds still
    # yields a single decision bit. Check provenance before authorizing work.
    triage = cli(capsys, "triage", "--locked", folder / "biomount.lock", "--limit", "22")
    assert len(triage["skip_inert"]) == 15 and len(triage["review"]) == 7
    assert triage["proceed"] == []
    assert all(row["reasons"] == ["pvalue_and_adjustment_missing"] for row in triage["review"])
    assert all(row["decision_bits"] == (1 if row["information_bits"] else 0) for row in rank)
    assert gaps["top_by_value"] == gaps["top_by_information"] == []
    assert len(gaps["review_required"]) == 7
    assert {r["predicate"]["inputs"][0]["path"][0] for r in rank if r["node"] in gaps["top_by_resolution"]} == {
        "ENSMUSG00000023978", "ENSMUSG00000056055", "ENSMUSG00000025386"}
    for item in rank:
        key, field = item["predicate"]["inputs"][0]["path"]
        assert field == "padj"
        assert item["information_bits"] == item["guaranteed_weight"] == expected[key]
        assert (item["effect"] == "inert") == (expected[key] == 0)
