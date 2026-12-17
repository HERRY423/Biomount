"""The signed sample pairs a real archived APP change with an artificial paper notice."""

from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

import pytest

from benchmarks.report_adversarial import hybrid, retracted_derivative
from biomount import claim_signing, observatory, watch_lock
from examples.observatory.demo import inputs
from scripts import living_paper, public_feed


def signed(root, archive=None):
    pytest.importorskip("pyarrow")
    if not shutil.which("ssh-keygen"):
        pytest.skip("OpenSSH required")
    inputs(root)
    current = root / "current"
    if archive:
        shutil.copyfile(archive, current / "clinvar.xml.gz")
    with (current / "retractions.csv").open("a", encoding="ascii") as stream:
        stream.write("999,10.1000/fixture,1671712,Retraction,2019-03-01\n")
    dest = root / "release"
    today = datetime.now(timezone.utc).date().isoformat()
    release = observatory.build(root / "baseline", current, today, dest)
    key, sig, trust = (root / item for item in ("key", "manifest.sig", "trust"))
    subprocess.run(["ssh-keygen", "-q", "-t", "ed25519", "-N", "", "-f", key], check=True)
    trust.write_text("practice " + key.with_suffix(".pub").read_text())
    sig.write_bytes(claim_signing.sign("observatory", (dest / "manifest.json").read_bytes(), "practice", key))
    return ["--expect", release["release_id"], "--release", str(dest), "--signature", str(sig),
            "--identity", "practice", "--allowed-signers", str(trust), "--exercise"]


def test_oci_review(upstream, tmp_path):
    args = signed(tmp_path, upstream("VCV000018088.62.xml.gz"))
    out = tmp_path / "package"
    run = ["pack", "--out", str(out)]
    with pytest.raises(ValueError, match="full-scope"):
        public_feed.main([*run, *args[:-1]])
    with pytest.raises(ValueError, match="signature policy"):
        public_feed.main([*run, *args[:4], "--exercise"])
    assert not out.exists()
    assert public_feed.main([*run, *args]) == 0
    deposit = json.loads((out / "deposit-draft.json").read_bytes())
    assert deposit["doi"] is None and not deposit["published"]
    layout = out / "layout"

    def get(desc):
        sha = desc["digest"].split(":")[1]
        raw = (layout / "blobs/sha256" / sha).read_bytes()
        assert hashlib.sha256(raw).hexdigest() == sha and len(raw) == desc["size"]
        return raw

    root, = json.loads((layout / "index.json").read_bytes())["manifests"]
    assert root["digest"] == deposit["oci_digest"]
    manifest = json.loads(get(root))
    assert get(manifest["config"]) == b"{}"
    for layer in manifest["layers"]:
        name = layer["annotations"]["org.opencontainers.image.title"]
        folder = tmp_path if name == "manifest.sig" else tmp_path / "release"
        assert get(layer) == (folder / name).read_bytes()
    bad = tmp_path / "invalid"
    run = ["pack", "--out", str(bad), *args]
    (tmp_path / "manifest.sig").write_bytes(b"invalid")
    with pytest.raises(ValueError, match="signature"):
        public_feed.main(run)
    assert not bad.exists()


def test_signed_issue_needs_two_matching_leads_and_pinned_replay(tmp_path, capsys):
    args = signed(tmp_path)
    before = hybrid(tmp_path)
    after = retracted_derivative(before, tmp_path / "artificial")
    rules, paper, lock = [tmp_path / item for item in ("proof.claim", "paper.md", "biomount.lock")]
    rules.write_text("claim paper: literature.retraction(pmid=1671712) == false.\n"
                     "claim control: literature.retraction(pmid=1671712) == true.\n"
                     "claim unrelated: literature.retraction(pmid=1671712) == false.\n")
    paper.write_text("PMID:1671712 VCV000018088\n")
    watch_lock.command([str(paper), "--bind", "paper", "1", "PMID:1671712", "Figure-1",
                        "--bind", "paper", "1", "PMID:1671712", "Figure-2",
                        "--bind", "control", "1", "PMID:1671712", "Figure-3",
                        "--bind", "unrelated", "1", "VCV000018088", "Figure-4", "--out", str(lock)])
    pin = json.loads(capsys.readouterr().out)["lock_id"]
    _, _, doc, _ = living_paper.replay(before, after, rules, None)
    run = ["issues", *args, "--baseline", str(before), "--current", str(after), "--rules", str(rules),
           "--paper", str(paper), "--lock", str(lock), "--expect-lock", pin, "--expect-evaluation", doc["evaluation_id"]]
    outputs = [tmp_path / item for item in ("one", "retry")]
    for out in outputs:
        assert public_feed.main([*run, "--out", str(out)]) == 0
        draft, = out.iterdir()
        data = json.loads(draft.read_bytes())
        assert "mermaid" in data["body"] and data["state"] == "draft" and data["key"] == draft.stem
        assert {x[2] for x in data["trace"]} == {"Figure-1", "Figure-2"}
        assert (outputs[0] / draft.name).read_bytes() == draft.read_bytes()
    refused = tmp_path / "refused"
    with pytest.raises(ValueError, match="evaluation"):
        public_feed.main([*run[:-1], "0" * 64, "--out", str(refused)])
    paper.write_text("PMID:1671712 VCV000018088 changed\n")
    with pytest.raises(ValueError, match="lock"):
        public_feed.main([*run, "--out", str(refused)])
    assert not refused.exists()


def test_new_providers_are_local_only_and_require_all_three_pins(tmp_path):
    from integrations.observatory.intake import LOCAL, check
    files = {"source": b"private row", "schema.json": b'{"type":"object","properties":{"id":{"type":"string"}}}',
             "terms.txt": b"private terms"}
    pins = {}
    for name, data in files.items():
        (tmp_path / name).write_bytes(data)
        pins[name] = hashlib.sha256(data).hexdigest()
    assert len(LOCAL) == 11
    for name in LOCAL:
        record = check(name, "2025-01", tmp_path, pins)
        assert record["scope"] == "local_only" and not record["redistribution_approved"]
        assert not record["content_validated"] and "private" not in json.dumps(record)
    with pytest.raises(ValueError, match="provider"):
        check("clinvar", "1", tmp_path, pins)
    for name in files:
        with pytest.raises(ValueError, match="fingerprint"):
            check("gnomad", "1", tmp_path, dict(pins, **{name: "0" * 64}))
    (tmp_path / "schema.json").write_bytes(b"{}")
    pins["schema.json"] = hashlib.sha256(b"{}").hexdigest()
    with pytest.raises(ValueError, match="schema"):
        check("cpic", "1", tmp_path, pins)
