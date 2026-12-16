"""Local research notes are committed as separate, always-unverified material."""

import json
from hashlib import sha256
import shutil
import subprocess

import pytest

from benchmarks import report_adversarial as demo
from biomount import claim_v3, claims, execution, report, report_browser
from biomount.brief_cli import main
from biomount.config import CONFIG
from biomount.projects import json_bytes


@pytest.fixture
def app(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    baseline = demo.hybrid(tmp_path)
    return report.ReportCompiler(demo.RULES, baseline=baseline, current=baseline)


@pytest.mark.parametrize("graph", [False, True])
def test_memo_binds_exact_unsigned_ledger_separately(tmp_path, app, graph):
    baseline = app.snapshots["baseline"].root
    rules = demo.RULES
    if graph:
        rules = tmp_path / "graph.json"
        rules.write_bytes(json_bytes(claim_v3.migrate(demo.RULES.read_bytes())))
        app = report.ReportCompiler(rules, baseline=baseline, current=baseline)
    prose = "\r\n## Discussion\r\nFigure 1 mentions APP. CDK4 was not tested. <script>unsafe()</script>"
    text = app.anchored_table() + demo.PAPER
    strict, ledger = app.render(text)
    meta, files = app.render(text, narrative=prose)
    assert meta["verified_evidence_sha256"] == strict["report_id"]
    assert meta["profile"] == "annotated_memo" and meta["scope"] == "verified_evidence_only"
    assert meta["machine_grounded"] is meta["human_endorsed"] is meta["narrative_verified"] is False
    assert meta["guarded_symbols"] == ["APP"]
    assert files["narrative.txt"] == prose.encode() and sha256(prose.encode()).hexdigest() == meta["narrative_sha256"]
    assert "narrative.txt" not in ledger
    for name in ledger.keys() - {"report.html", "proof.json"}:
        assert ledger[name] == files[name]
    other, _ = app.render(text, narrative="Another discussion.")
    assert other["report_id"] != meta["report_id"] and other["narrative_sha256"] != meta["narrative_sha256"]
    assert other["verified_evidence_sha256"] == strict["report_id"]
    folder = tmp_path / "memo"
    claims.publish(files, folder, None)
    view = tmp_path / "review.html"
    assert main(["report", "build", str(folder), "--out", str(view), "--rules", str(rules),
                 "--baseline", str(baseline), "--current", str(baseline), "--expect", meta["report_id"]]) == 0
    for html in (files["report.html"].decode(), view.read_text(encoding="utf-8")):
        assert 'id="narrative"' in html and "UNVERIFIED PROSE" in html and meta["narrative_sha256"] in html
        assert "<script>unsafe()" not in html and "&lt;script&gt;unsafe()" in html
        assert "CDK4" in html and "Figure 1" in html


def test_guard_cannot_be_used_to_downgrade_strict_evidence(app):
    note = "Figure 1 does not cover CDK4."
    assert app.render(app.anchored_table(), narrative=note)
    assert app.render(app.anchored_table(), narrative="An earlier workshop took place in 2019.")
    assert app.render(app.anchored_table(), narrative="图1 未覆盖 CDK4。")
    with pytest.raises(report.Refusal, match="incomplete_scope"):
        app.render(demo.AF, narrative=note)
    with pytest.raises(report.Refusal, match="invalid_report_mode"):
        app.render(app.table(), anchored=False, narrative=note)
    for value in (False, "", "  ", "文" * 22000, "unseen\u202e", demo.AF):
        with pytest.raises(report.Refusal):
            app.render(app.anchored_table(), narrative=value)
    assert app.call({"template": app.anchored_table(), "narrative": note})["isError"]
    assert app.call({"template": app.anchored_table(), "profile": "annotated_memo"})["isError"]


def test_bound_conflicts_and_manual_values_refuse_without_echo(app, capsys):
    for raw in ("APP is benign.", "APP is **Benign**.", "ＡＰＰ 为良性", "APP 发生下调",
                "A_P_P is benign.", "VCV000018088.62 is likely benign.", "VCV18088\nrose to 4★",
                "APP had four stars.", "APP is not pathogenic.", "APP has ২ stars.",
                "APP 由二星升至四星。", "gnomAD.AF = 0.77", "Review stars 4", "AF 4e-5",
                "APP\n\n***Upregulated***", "21-25891784-C-T is benign", "Figure 1. APP ４"):
        with pytest.raises(report.Refusal, match="contradiction_in_narrative") as failure:
            app.render(app.anchored_table(), narrative="SECRET " + raw)
        assert "SECRET" not in str(failure.value.issue)
    assert not capsys.readouterr().out


def test_selected_citation_and_allele_spellings_are_bound(app):
    text = app.anchored_table() + demo.PAPER
    for note in ("PMID:1671712 was retracted.", "PMID1671712 已撤回", "PMID 1671712 was reinstated.",
                 "Variation ID: 18088 is benign.", "VCV#000018088.62 is pathogenic.",
                 "chr21:25891784 C>T is benign.", "21:25891784:C:T 為良性。"):
        with pytest.raises(report.Refusal, match="contradiction_in_narrative"):
            app.render(text, narrative=note)
    assert app.render(text, narrative="PMID:123456 has been retracted.")


def test_note_bytes_and_evidence_have_independent_commitments(app):
    template = app.anchored_table()
    strict, _ = app.render(template)
    first, _ = app.render(template, narrative="Figure 1 covers APP.\n")
    second, _ = app.render(template, narrative="Figure 1 covers APP.\r\n")
    third, _ = app.render(template + demo.PAPER, narrative="Figure 1 covers APP.\n")
    assert strict["report_id"] == first["verified_evidence_sha256"] == second["verified_evidence_sha256"]
    assert first["verified_evidence_sha256"] != third["verified_evidence_sha256"]
    assert first["narrative_sha256"] == third["narrative_sha256"] != second["narrative_sha256"]
    assert len({p["report_id"] for p in (first, second, third)}) == 3


def test_distinct_entity_and_field_labels_survive_without_gene_dictionary():
    from biomount import report_memo
    binding = {"claim_id": "transcript", "predicate": {"field": "gene.symbol", "record": "gene/TP53/record.json"}}

    def check(text):
        return report_memo.check(text, [binding], [], report.FIELD_LABELS, report.Refusal)

    check("TP53 and CDK4 are not discussed in Figure 1.")
    check("The unbound sample was benign.")
    for note in ("TP53 is benign.", "TP53 下调", "TP53 is pathogenic.", "TP53 2.4"):
        with pytest.raises(report.Refusal, match="contradiction_in_narrative"):
            check(note)


def test_viewer_rejects_rehashed_tampering_without_snapshot(app, tmp_path):
    folder = tmp_path / "report"
    meta, files = app.render(app.anchored_table(), narrative="APP needs a second review.")
    claims.publish(files, folder, None)
    assert report_browser.command(["build", str(folder), "--out", str(tmp_path / "ok.html")]) == 0
    for override in ({"verified_evidence_sha256": "0"*64}, {"narrative_sha256": "0"*64},
                     {"profile": "strict_ledger"}, {"machine_grounded": True}, {"narrative_verified": True},
                     {"human_endorsed": True}, {"guarded_symbols": ["bad!"]}, {"scope": "machine_grounded_fields"}):
        forged = dict(meta, **override)
        del forged["report_id"]
        forged["report_id"] = execution.digest(forged)
        (folder / "proof.json").write_bytes(json_bytes(forged))
        assert report_browser.command(["build", str(folder), "--out", str(tmp_path / "bad.html")]) == 2
    note = b"APP is benign."
    html = files["report.html"].replace(files["narrative.txt"], note).replace(
        meta["narrative_sha256"].encode(), sha256(note).hexdigest().encode())
    for name, payload in (("narrative.txt", note), ("report.html", html)):
        (folder / name).write_bytes(payload)
        meta["files"][name] = sha256(payload).hexdigest()
    meta["narrative_sha256"] = meta["files"]["narrative.txt"]
    del meta["report_id"]
    meta["report_id"] = execution.digest(meta)
    (folder / "proof.json").write_bytes(json_bytes(meta))
    assert report_browser.command(["build", str(folder), "--out", str(tmp_path / "bad.html")]) == 2
    assert not (tmp_path / "bad.html").exists()


@pytest.mark.skipif(not shutil.which("ssh-keygen"), reason="OpenSSH unavailable")
def test_cli_signature_and_replay_bind_both_parts(tmp_path, app, capsys):
    key = tmp_path / "sign"
    signer = tmp_path / "trust"
    subprocess.run(["ssh-keygen", "-t", "ed25519", "-q", "-N", "", "-f", str(key)], check=True)
    signer.write_text("tester " + key.with_suffix(".pub").read_text())
    note = tmp_path / "memo.md"
    note.write_text("Figure 1 describes APP. Clinical impact was not assessed.")
    base = str(app.snapshots["baseline"].root)
    args = ["report", "verify", "--rules", str(demo.RULES), "--baseline", base, "--current", base, "--identity", "tester"]
    folder = tmp_path / "report"
    assert main([*args, "--memo", str(note), "--key", str(key), "--out", str(folder)]) == 0
    info = json.loads(capsys.readouterr().out)
    assert info["verified_evidence_sha256"] == app.render(app.anchored_table())[0]["report_id"]
    replay = [*args, "--allowed-signers", str(signer), "--verify", str(folder)]
    assert main(replay) == 2
    assert main([*replay, "--memo", str(note), "--expect", info["report_id"]]) == 0
    assert main(["report", "build", str(folder), "--identity", "tester", "--allowed-signers", str(signer),
                 "--out", str(tmp_path / "web.html")]) == 0
    note.write_text("Different prose.")
    assert main([*replay, "--memo", str(note)]) == 2
    note.write_text("SECRET APP is benign.")
    assert main([*replay, "--memo", str(note)]) == 2
    assert "SECRET" not in capsys.readouterr().err
