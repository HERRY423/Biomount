"""Offline, generated and malformed artifacts for the portable proof browser."""

import base64
from hashlib import sha256
import json
from pathlib import Path
import re
import shutil
import socket
import subprocess
import tarfile

import pytest

from biomount import claim_signing, claims, execution, report, snapshots
from biomount.brief_cli import main
from biomount.config import CONFIG
from biomount.projects import json_bytes

SAMPLE = Path(__file__).resolve().parents[1] / "examples/hybrid-discovery"
RULES = SAMPLE / "claims.json"


@pytest.fixture(autouse=True)
def isolated(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    monkeypatch.setattr(socket.socket, "connect", lambda *_: pytest.fail("outbound call"))


@pytest.fixture
def sample(tmp_path):
    with tarfile.open(SAMPLE / "baseline.tar.gz") as archive:
        for member in archive:
            if member.isfile():
                path = snapshots.safe_path(tmp_path, member.name)
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(archive.extractfile(member).read())
    source = tmp_path / (SAMPLE / "baseline.id").read_text().strip()
    return report.ReportCompiler(RULES, baseline=source, current=source), [
        "--rules", str(RULES), "--baseline", str(source), "--current", str(source)]


def build(folder, out, *args):
    return main(["report", "build", str(folder), "--out", str(out), *args])


def test_watch_integrity_and_csp(tmp_path, capsys):
    source, target = tmp_path / "audit", tmp_path / "review.html"
    assert main(["watch", "--demo", "--out", str(source)]) == 0
    capsys.readouterr()
    audit = json.loads((source / "audit.json").read_bytes())
    assert build(source, target, "--expect", audit["audit_id"]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["sha256"] == sha256(target.read_bytes()).hexdigest()
    assert result["pinned"] and result["items"] == 3 and not result["replayed"]
    assert result["signature"] == "unsigned"
    text = target.read_text()
    assert "Historical exercise" in text and "Advisory · Old" in text and "Uncovered fields" in text
    assert "connect-src 'none'" in text and "unsafe-inline" not in text
    for tag in ("style", "script"):
        block, = re.findall(f"<{tag}>(.*?)</{tag}>", text, re.S)
        assert "sha256-" + base64.b64encode(sha256(block.encode()).digest()).decode() in text
    archive = json.loads(re.search('<div hidden id="archive">(.*?)</div>', text)[1])
    assert sha256(base64.b64decode(archive["preimage"])).hexdigest() == audit["audit_id"]
    assert base64.b64decode(archive["files"]["audit.json"]) == (source / "audit.json").read_bytes()
    assert build(source, target) == 2
    assert build(source, source / "in.html") == 2
    assert build(source, tmp_path / "wrong.html", "--expect", "0" * 64) == 2
    audit["summary"]["matches"] = 0
    (source / "audit.json").write_bytes(json_bytes(audit))
    assert build(source, tmp_path / "edit.html") == 2
    del audit["audit_id"]
    audit["audit_id"] = execution.digest(audit)
    (source / "audit.json").write_bytes(json_bytes(audit))
    assert build(source, tmp_path / "rehashed.html") == 2


@pytest.mark.parametrize("anchored", [False, True])
def test_replay_and_changed_or_linked_input(tmp_path, sample, capsys, anchored):
    compiler, args = sample
    info, files = compiler.render(compiler.anchored_table() if anchored else compiler.table(), anchored=anchored)
    source, target = tmp_path / "bundle", tmp_path / "viewer.html"
    claims.publish(files, source, None)
    assert build(source, target, *args, "--table", "--expect", info["report_id"]) == 0
    summary = json.loads(capsys.readouterr().out)
    assert summary["replayed"] and summary["items"] == 1
    text = target.read_text()
    assert "gnomad.af" in text and "Baseline" in text and "Current" in text and "Field proof" in text
    assert str(tmp_path) not in text and "payload_sha256" in text
    for name in files:
        path = source / name
        path.write_bytes(files[name] + b"x")
        assert build(source, tmp_path / "bad.html") == 2
        path.write_bytes(files[name])
    original = source / "claims.json"
    original.rename(tmp_path / "outside")
    original.symlink_to(tmp_path / "outside")
    assert build(source, tmp_path / "bad.html") == 2
    assert not (tmp_path / "bad.html").exists()


def test_escaped_untrusted_content_and_forged_comparison(tmp_path, sample):
    compiler, _ = sample
    info, files = compiler.render("<script>attack()</script> {{bio:app-review-and-frequency:status}}", anchored=False)
    source = tmp_path / "bundle"
    claims.publish(files, source, None)
    assert build(source, tmp_path / "safe.html") == 0
    html = (tmp_path / "safe.html").read_text()
    assert "<script>attack()" not in html and "&lt;script&gt;attack()" in html
    assert "innerHTML" not in html
    data = json.loads(files["claims.json"])
    data["claims"][0]["premises"][0]["current"]["pass"] = False
    del data["evaluation_id"]
    data["evaluation_id"] = info["evaluation_id"] = execution.digest(data)
    content = json_bytes(data)
    info["files"]["claims.json"] = sha256(content).hexdigest()
    del info["report_id"]
    info["report_id"] = execution.digest(info)
    (source / "proof.json").write_bytes(json_bytes(info))
    (source / "claims.json").write_bytes(content)
    assert build(source, tmp_path / "forged.html") == 2


@pytest.mark.skipif(not shutil.which("ssh-keygen"), reason="OpenSSH unavailable")
def test_signed_report_requires_external_identity(tmp_path, sample, capsys):
    compiler, _ = sample
    key = tmp_path / "test-key"
    trust = tmp_path / "trusted"
    subprocess.run(["ssh-keygen", "-q", "-t", "ed25519", "-f", str(key), "-N", ""], check=True)
    trust.write_text("reviewer " + key.with_suffix(".pub").read_text())
    _, files = compiler.render(compiler.table(), signer="reviewer", anchored=False)
    files["proof.sig"] = claim_signing.sign("report", files["proof.json"], "reviewer", key)
    source = tmp_path / "signed"
    claims.publish(files, source, None)
    assert build(source, tmp_path / "unchecked.html") == 0
    assert json.loads(capsys.readouterr().out)["signature"] == "unchecked"
    assert build(source, tmp_path / "verified.html", "--identity", "reviewer", "--allowed-signers", str(trust)) == 0
    assert json.loads(capsys.readouterr().out)["signature"] == "verified"
    assert "crypto.subtle.verify" in (tmp_path / "verified.html").read_text()
    assert build(source, tmp_path / "wrong.html", "--identity", "other", "--allowed-signers", str(trust)) == 2
    (source / "proof.sig").write_bytes(b"bad signature")
    assert build(source, tmp_path / "bad.html", "--identity", "reviewer", "--allowed-signers", str(trust)) == 2


def test_shared_claim_graph_and_replay(tmp_path, sample):
    from biomount import claim_v3

    compiler, args = sample
    spec = claim_v3.migrate(RULES.read_bytes())
    rules = tmp_path / "rules-v3.json"
    rules.write_bytes(json_bytes(spec))
    args[1] = str(rules)
    summary, files = claim_v3.evaluate(compiler.snapshots, compiler.comparison, spec)
    folder, page = tmp_path / "graph", tmp_path / "graph.html"
    claims.publish(files, folder, None)
    assert build(folder, page, *args, "--expect", summary["evaluation_id"]) == 0
    html = page.read_text()
    assert "Claim graph" in html and "Decision branches" in html and "Operator · all" in html
    obj = json.loads(files["claims.json"])
    obj["claims"][0]["witness"]["current"] = []
    del obj["evaluation_id"]
    obj["evaluation_id"] = execution.digest(obj)
    (folder / "claims.json").write_bytes(json_bytes(obj))
    assert build(folder, tmp_path / "bad-graph.html") == 2


@pytest.mark.parametrize("prefix", ["\n", "\n\n", "\r\n"])
def test_html5_pre_preserves_initial_line_breaks(tmp_path, sample, prefix):
    compiler, _ = sample
    _, files = compiler.render(prefix + "Test & <note> {{bio:app-review-and-frequency:status}}", anchored=False)
    claims.publish(files, tmp_path / "bundle", None)
    assert build(tmp_path / "bundle", tmp_path / "view.html") == 0
    html = (tmp_path / "view.html").read_text()
    assert "<pre><code>" + prefix.replace("\r\n", "\n").replace("\r", "\n") + "Test &amp; &lt;note&gt;" in html
    assert files["report.txt"].startswith(prefix.encode())


@pytest.mark.skipif(not shutil.which("ssh-keygen"), reason="OpenSSH unavailable")
@pytest.mark.parametrize("kind,stem", [("watch", "audit"), ("claim-v3", "claims")])
def test_standalone_signature_binds_purpose_and_raw_bytes(tmp_path, sample, capsys, kind, stem):
    from biomount import claim_v3

    key, allowed = tmp_path / "key", tmp_path / "allowed"
    subprocess.run(["ssh-keygen", "-q", "-t", "ed25519", "-f", str(key), "-N", ""], check=True)
    allowed.write_text("analyst " + key.with_suffix(".pub").read_text())
    folder = tmp_path / "source"
    if kind == "watch":
        assert main(["watch", "--demo", "--out", str(folder)]) == 0
    else:
        compiler, _ = sample
        _, files = claim_v3.evaluate(compiler.snapshots, compiler.comparison, claim_v3.migrate(RULES.read_bytes()))
        claims.publish(files, folder, None)
    capsys.readouterr()
    page = tmp_path / "signed.html"
    assert build(folder, page, "--identity", "analyst", "--key", str(key)) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["source"] == kind and result["signature"] == "created"
    assert "PRIVATE KEY" not in page.read_text()
    archive = json.loads(re.search('<div hidden id="archive">(.*?)</div>', page.read_text())[1])
    sig = folder / (stem + ".sig")
    assert not sig.exists()
    sig.write_bytes(base64.b64decode(archive["files"][sig.name]))
    trust = ["--identity", "analyst", "--allowed-signers", str(allowed)]
    assert build(folder, tmp_path / "verified.html", *trust) == 0
    assert json.loads(capsys.readouterr().out)["signature"] == "verified"
    raw = (folder / (stem + ".json")).read_bytes()
    for purpose, data in (("report", raw), (kind, raw + b" ")):
        sig.write_bytes(claim_signing.sign(purpose, data, "analyst", key))
        assert build(folder, tmp_path / "bad.html", *trust) == 2
    assert build(folder, tmp_path / "replace.html", "--identity", "analyst", "--key", str(key)) == 2


@pytest.mark.parametrize("nested", [False, True])
def test_complete_report_scope_and_changed_bindings(tmp_path, sample, nested):
    from biomount import claim_v3

    compiler, args = sample
    if nested:
        graph = tmp_path / "v3.json"
        graph.write_bytes(json_bytes(claim_v3.migrate(RULES.read_bytes())))
        args[1] = str(graph)
        compiler = report.ReportCompiler(graph, baseline=args[3], current=args[5])
    text = compiler.anchored_table() + "{{bio:app-review-and-frequency#1:clinvar.review_status:pmid:1671712}}"
    info, files = compiler.render(text)
    folder = tmp_path / "bundle"
    claims.publish(files, folder, None)
    assert build(folder, tmp_path / "auto.html", *args) == 0
    assert build(folder, tmp_path / "offline.html") == 0
    html = (tmp_path / "offline.html").read_text()
    assert "Complete declared scope" in html and "Operator · all" in html
    assert "dependencies.json" in files and "review.tsv" not in files
    for mutate in (lambda x: x["coverage"].clear(), lambda x: x["bindings"].pop(),
                   lambda x: x["bindings"][0].update(rendered="invented"),
                   lambda x: x["bindings"][1]["evidence"]["current"].clear(),
                   lambda x: x["bindings"][-1]["association"].clear()):
        edited = json.loads(files["proof.json"])
        mutate(edited)
        del edited["report_id"]
        edited["report_id"] = execution.digest(edited)
        (folder / "proof.json").write_bytes(json_bytes(edited))
        assert build(folder, tmp_path / "bad.html") == 2


def test_paged_review_bounds_the_initial_dom(tmp_path):
    folder = tmp_path / "source"
    assert main(["watch", "--demo", "--out", str(folder)]) == 0
    path, page = folder / "audit.json", tmp_path / "many.html"
    doc = json.loads(path.read_bytes())
    doc.pop("audit_id")
    doc["findings"] *= 1000
    doc["summary"]["matches"] *= 1000
    doc["audit_id"] = execution.digest(doc)
    path.write_bytes(json_bytes(doc))
    assert build(folder, page) == 0
    html = page.read_text()
    assert 'id="pager"' in html and "replaceChildren" in html
    assert "<article" not in html and "innerHTML" not in html


def test_memo_view_reconstructs_the_original_unsigned_ledger(tmp_path, sample):
    compiler, replay = sample
    text = compiler.anchored_table()
    strict, ledger = compiler.render(text)
    memo, files = compiler.render(text, narrative="Figure 1. Independent notes.\r\n")
    folder, out = tmp_path / "memo", tmp_path / "memo.html"
    claims.publish(files, folder, None)
    assert build(folder, out, *replay) == 0
    html = out.read_text(encoding="utf-8")
    assert html.index('id="memo-ledger"') < html.index("UNVERIFIED PROSE")
    assert f'id="evidence-id">{strict["report_id"]}</code>' in html
    archive = json.loads(re.search('<div hidden id="archive">(.*?)</div>', html)[1])
    canonical = base64.b64decode(archive["strict"]["preimage"], validate=True)
    assert sha256(canonical).hexdigest() == strict["report_id"] == memo["verified_evidence_sha256"]
    assert json.loads(canonical) == {k: v for k, v in strict.items() if k != "report_id"}
    assert base64.b64decode(archive["strict"]["html"], validate=True) == ledger["report.html"]
    for name in ("narrative.txt", "report.txt"):
        assert base64.b64decode(archive["files"][name], validate=True) == files[name]
