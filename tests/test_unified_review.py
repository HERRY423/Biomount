"""Exercise the new paths without private inputs, network access or publication."""

from hashlib import sha256
import json
from pathlib import Path
import shutil
from types import SimpleNamespace

import pytest

from benchmarks.bioclaimbench import panel
from biomount import claim_packs, claim_v3, claims, grounded, policy, study, verification_tools
from biomount.brief_cli import main
from biomount.projects import json_bytes
from scripts import review_delivery

ROOT = Path(__file__).resolve().parents[1]
KEY = bytes(range(32))


def run(capsys, *args, code=0):
    assert main(["--mode", "offline", *map(str, args)]) == code
    raw = capsys.readouterr().out
    return json.loads(raw) if raw else None


def test_raw_upstream_workflow_without_prebuilt_snapshot(tmp_path, upstream, capsys):
    src = upstream("nf-core-rnaseq-trace.txt")
    shutil.copyfile(src, tmp_path / src.name)
    params = tmp_path / "params.json"
    params.write_text('{"genome":"GRCh38"}')
    lock = tmp_path / "biomount.lock"
    info = run(capsys, "lock", "--root", tmp_path, "--workflow", "nf-core/rnaseq", "--revision", "control",
               "--params", params, "--table", tmp_path / src.name, "--key", "task_id", "--row", "2",
               "--test", "status", "==", "COMPLETED", "--out", lock, "--public-table")
    args = ["--locked", lock, "--expect-lock", info["sha256"]]
    result = run(capsys, "claim", *args, "--out", tmp_path / "proof")
    assert result["summary"]["still_holds"] == 1
    assert json.loads(lock.read_bytes())["artifacts"]["current"]["table_sha256"] == sha256(src.read_bytes()).hexdigest()
    assert run(capsys, "verify", *args, "--verify", tmp_path / "proof") == result
    params.write_text('{"genome":"GRCh37"}')
    run(capsys, "watch", *args, code=2)


def table(root, value="0.5"):
    for name, effect in [("before", "1.8"), ("after", value)]:
        (root / (name+".tsv")).write_text(
            "gene_id\tpvalue\tpadj\tlog2FoldChange\nHGNC:1100\t0.01\t0.02\t"+effect+"\nHGNC:4827\t0.5\t0.5\t0.1\n")
    (root / "params.json").write_text('{"genome":"GRCh38"}')
    (root / "family.txt").write_text("HGNC:1100\nHGNC:4827\n")
    (root / "paper.md").write_text("Finding HGNC:1100\n")
    return ["lock", "--root", root, "--out", root / "biomount.lock", "--revision", "fixture",
            "--workflow", "nf-core/differentialabundance", "--params", root / "params.json",
            "--key", "gene_id", "--row", "HGNC:1100", "--taxon", "9606",
            "--before", root / "before.tsv", "--table", root / "after.tsv", "--bh-family", root / "family.txt"]


def test_union_claims_public_bcr_prose_and_replay(tmp_path, capsys):
    root = tmp_path / "study"
    study.init_pair(root)
    graph = root / "graph.json"
    claim_packs.check("rnaseq/upregulated", ROOT / "packs/registry.json", out=graph)
    args = table(root) + ["--rules", graph, "--public-table", "--with-study", "--paper", root / "paper.md",
                          "--bind", "upregulated", "1", "HGNC:1100", "fig1"]
    info = run(capsys, *args)
    lock = root / "biomount.lock"
    auth = ["--locked", lock, "--expect-lock", info["sha256"]]
    assert run(capsys, "lock", root, "--check")["sha256"] == info["sha256"]
    assert run(capsys, *args, "--check") == info
    watch = run(capsys, "watch", *auth)
    assert watch["summary"]["now_false"] == 2 and watch["summary"]["still_holds"] == 1
    trace = run(capsys, "trace", *auth)
    assert trace["bindings"]["bindings"][0]["output"] == "fig1"
    assert trace["dependencies"]["claims"][-1]["dependencies"] == ["workflow/selection.json"]
    proof = root / "proof"
    assert run(capsys, "claim", *auth, "--out", proof)["evaluation_id"] == watch["evaluation_id"]
    files = {p.name: p.read_bytes() for p in proof.iterdir()}
    claim_v3.verify(json.loads(files["claims.json"]), files)
    crate = root / "crate"
    event = run(capsys, "publish", *auth, "--out", crate)
    assert event["evaluation_id"] == watch["evaluation_id"]
    assert run(capsys, "publish", *auth, "--verify", crate, "--expect-statement", event["statement_sha256"])["replayed"]
    extra = ["--key", root / ".review-key", "--prose"]
    receipt = run(capsys, "cite", *auth, *extra, "--json")
    assert receipt["evaluation_id"] == event["evaluation_id"]
    draft = root / "draft.md"
    draft.write_text("## Discussion\n\nThe independent comparisons are shown below.\n"+receipt["text"], encoding="utf8")
    assert run(capsys, "verify", "--grounded", *auth, *extra, draft)["verified"]
    run(capsys, "trace", "--locked", lock, "--expect-lock", "0"*64, code=2)
    for name in ("paper.md", "family.txt", "before.tsv", "after.tsv", "params.json", "review.claim"):
        path = root / name
        raw = path.read_bytes()
        path.write_bytes(raw+b" ")
        run(capsys, "publish", *auth, "--verify", crate, code=2)
        path.write_bytes(raw)
    obj = json.loads(lock.read_bytes())
    obj["inputs"]["workflow"]["table"] = "../after.tsv"
    lock.write_bytes(json_bytes(obj))
    run(capsys, "watch", "--locked", lock, code=2)


def test_sample_default_is_redacted_and_unavailable_values_are_gaps(tmp_path, capsys):
    args = table(tmp_path, "NA") + ["--test", "log2FoldChange", ">", "1"]
    run(capsys, *args)
    auth = ["--locked", tmp_path / "biomount.lock"]
    proof = tmp_path / "proof"
    assert run(capsys, "claim", *auth, "--out", proof)["summary"]["undetermined"] == 1
    assert json.loads((proof / "claims.json").read_bytes())["redacted"]
    assert b"HGNC:1100" not in b"".join(p.read_bytes() for p in proof.iterdir())
    run(capsys, "publish", *auth, "--out", tmp_path / "crate", code=2)
    assert not (tmp_path / "crate").exists()


def test_mcp_markdown_and_hypothesis_separation(tmp_path):
    root = tmp_path / "pair"
    study.init_pair(root)
    with policy.mount("offline"):
        compiler = grounded.ReportCompiler(root / "review.claim", baseline=root / "baseline", current=root / "current")
        view = SimpleNamespace(report_compiler=compiler)
        draft = verification_tools.call(view, "report_template", {"layout": "prose"})["structuredContent"]
        rows = draft["template"].splitlines()
        text = ("## Findings\nThe review below uses frozen records.\n| Evidence |\n| --- |\n"
                + "".join("| " + row + " |\n" for row in rows)
                + "We will revisit the observation.\n⟦hyp:untested|BRCA1 may require more evidence.⟧")
        def verify(value):
            return verification_tools.call(view, "verify_report", {"prose": True,"require_receipts": True,
                                                                     "template": value})
        result = verify(text)["structuredContent"]
        assert result["verified"] and result["hypotheses"] == 1 and result["scope"] == "authenticated_spans"
        assert result["grounding_coverage"] == 1
        assert not grounded.verify_report(compiler, KEY, text, prose=True)["verified"]
        first, second = [grounded._SPAN.findall(r) for r in rows]
        for invalid in [text.replace(first[1], second[1]), text.replace("→ 2", "→ 3"),
                        text.replace("now_false", "still_holds"), text.replace(rows[1],""),
                        text.replace("⟦hyp", "Evidence ⟦hyp"), text+rows[0], text+"\u202e"]:
            assert verify(invalid)["isError"]
        for bare in ["BRAF","VCV000000111","p＝０．００１","OR=1.3","q=.1","log2FC>1","pathogenic","已撤稿"]:
            failure = verify(text+"\n"+bare)
            info = json.loads(failure["content"][0]["text"])
            assert info["issues"][0]["column"] == 1 and info["issues"][0]["repair"] and bare not in json.dumps(info)


def test_blind_benchmark_requires_exact_sources_and_abstention():
    items = panel.reference()
    assert len(items) >= 1000
    data = [dict(r, discussion="Checked.") for r in items.values()]
    result = panel.score(items, data)
    assert result["strata"]["undetermined"] >= .2*len(items)
    assert result["strata"]["conflicted"] > 200
    assert result["grounded_decisions"]["rate"] == 1
    data[0]["lines"] = [1, 1, 1]
    assert panel.score(items, data)["unsupported_decisions"]["n"] == 1
    for bad in [data[1:],data+[data[0]]]:
        with pytest.raises(ValueError):
            panel.score(items,bad)


def test_delivery_is_pinned_deduplicated_and_offline_by_default(monkeypatch, tmp_path):
    calls = []
    def api(endpoint, body=None):
        calls.append((endpoint,body))
        return [[{"body":"<!-- biomount-"+"a"*64+" -->\nclosed"}]] if not body else {"number": 7}
    monkeypatch.setattr(review_delivery, "_github", api)
    for k in "ab":
        key = k*64
        (tmp_path / (key+".json")).write_bytes(json_bytes(dict(key=key, title="review", body=f"<!-- biomount-{key} -->\n")))
    info = dict(trust="sigstore",scope="full",drafts=2)
    with pytest.raises(ValueError):
        review_delivery.plan("example/repo",tmp_path,{**info,"scope":"sample"})
    plan = review_delivery.plan("example/repo",tmp_path,info)
    pin = review_delivery.deliver(plan,None)["approval_sha256"]
    with pytest.raises(ValueError):
        review_delivery.deliver({**plan, "repository":"other/repo"},pin)
    assert not calls
    assert review_delivery.deliver(plan,pin)["sent"] == [7]
    assert len(calls) == 2


@pytest.mark.parametrize("gene,status", [("ENSMUSG00000076613","still_holds"),("ENSMUSG00000023978","undetermined")])
def test_real_nfcore_deseq2_result(tmp_path, upstream, capsys, gene, status):
    original = upstream("treatment_mCherry_hND6_.deseq2.results.tsv")
    shutil.copyfile(original, tmp_path / "result.tsv")
    params = tmp_path / "params.json"
    params.write_bytes(b'{"profile":"docker,test"}')
    lock = tmp_path / "biomount.lock"
    paper = tmp_path / "manuscript.md"
    paper.write_text(f"The selected row for {gene} is recorded in the review table.")
    run(capsys, "lock", "--root", tmp_path, "--out", lock, "--params", params,
        "--paper", paper, "--bind", "result", "1", gene, "fig1",
        "--workflow", "nf-core/differentialabundance", "--revision", "9a84f4bf1e581425c0fcb7edcec772998265eeb1",
        "--table", tmp_path / "result.tsv", "--key", "gene_id", "--row", gene,
        "--taxon", "10090", "--test", "padj", "<", "0.05", "--test", "log2FoldChange", ">", "1", "--public-table")
    before = run(capsys, "claim", "--locked", lock, "--out", tmp_path / "proof")
    assert before["summary"][status] == 1
    published = run(capsys, "publish", "--locked", lock, "--out", tmp_path / "crate")
    assert published["evaluation_id"] == before["evaluation_id"]
    statement = json.loads((tmp_path / "crate/statement.json").read_bytes())
    assert statement["predicate"]["drift_id"].startswith("sha256:")
    assert run(capsys, "publish", "--locked", lock, "--verify", tmp_path / "crate")["replayed"]
    if status == "still_holds":
        doc = json.loads((tmp_path / "crate/statement.json").read_bytes())
        assert set(x for values in doc["predicate"]["references"].values() for x in values) == {"ensembl:"+gene}
        assert json.loads(lock.read_bytes())["artifacts"]["current"]["cells"]["padj"] == 1.769978e-15


def test_every_pack_replays_and_external_keys_must_match(tmp_path, capsys):
    registry = ROOT / "packs/registry.json"
    for name, entry in json.loads(registry.read_bytes()).items():
        assert claim_packs.check(name, registry, sha256=entry["sha256"])["replayed"]
    wrong = tmp_path / "wrong.json"
    claim_packs.check("variant/frequency-filter", registry, out=wrong)
    run(capsys, *table(tmp_path), "--rules", wrong, code=2)
    assert not (tmp_path / "biomount.lock").exists()


def test_structural_lock_and_source_validation(tmp_path, capsys):
    validator = pytest.importorskip("jsonschema").Draft202012Validator
    schema = json.loads((ROOT / "schemas/lock-v2.schema.json").read_bytes())
    validator.check_schema(schema)
    check = validator(schema)
    lock = tmp_path / "biomount.lock"
    args = table(tmp_path) + ["--test", "padj", "<", "0.05"]
    run(capsys, *args, "--public-table")
    crate = tmp_path / "crate"
    run(capsys, "publish", "--locked", lock, "--out", crate)
    validator(json.loads((ROOT / "schemas/bcr-v1.schema.json").read_bytes())).validate(
        json.loads((crate / "statement.json").read_bytes()))
    obj = json.loads(lock.read_bytes())
    check.validate(obj)
    graph = obj["inputs"]["workflow"]["rules"]
    validator(json.loads((ROOT / "schemas/claim-v3.schema.json").read_bytes())).validate(graph)
    obj["inputs"]["workflow"]["table"] = "../after.tsv"
    assert not check.is_valid(obj)
    obj["inputs"]["workflow"]["table"] = "after.tsv"
    del obj["artifacts"]["baseline"]
    assert not check.is_valid(obj)
    lock.write_bytes(json_bytes(obj))
    run(capsys, "claim", "--locked", lock, "--out", tmp_path / "proof", code=2)
    assert not (tmp_path / "proof").exists()
    study.init_pair(tmp_path / "study")
    paper = tmp_path / "study/paper.md"
    paper.write_text("VCV000598618\n")
    run(capsys, "lock", paper.parent, "--paper", paper, "--bind", "reviewed", "1", "VCV000598618", "plot")
    other = json.loads((paper.parent / "biomount.lock").read_bytes())
    check.validate(other)
    assert other["artifacts"] == {} and other["bindings"]["bindings"][0]["output"] == "plot"
    assert run(capsys, "watch", "--locked", paper.parent / "biomount.lock")["summary"]["now_false"] == 1
