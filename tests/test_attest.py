import json
import os
from pathlib import Path
import shutil
import subprocess

import pytest

from biomount import policy, snapshots, workspace
from biomount.__main__ import main
from biomount.config import CONFIG
from biomount.projects import json_bytes


@pytest.fixture
def keys(tmp_path):
    if not shutil.which("ssh-keygen"):
        pytest.skip("OpenSSH signing tools not installed")
    key = tmp_path / "ed25519"
    subprocess.run(["ssh-keygen", "-q", "-t", "ed25519", "-N", "", "-f", key], check=True)
    trusted = tmp_path / "publishers"
    trusted.write_text("review@example.org " + key.with_suffix(".pub").read_text())
    return ["--identity", "review@example.org", "--key", str(key)], [
        "--identity",
        "review@example.org",
        "--allowed-signers",
        str(trusted),
    ]


@pytest.fixture
def snapshot(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "ledger"))
    with policy.mount("offline"):
        yield Path(snapshots.freeze(tmp_path / "store", ["TP53"])["directory"])


def test_openssh_windows_newlines_only_normalize_at_creation(keys, monkeypatch):
    from biomount import claim_signing

    signing, verifying = keys
    identity, key, trusted = signing[1], signing[-1], verifying[-1]
    run = subprocess.run

    def windows_armor(argv, **kwargs):
        result = run(argv, **kwargs)
        if argv[:3] == ["ssh-keygen", "-Y", "sign"]:
            result.stdout = result.stdout.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n")
        return result

    monkeypatch.setattr(subprocess, "run", windows_armor)
    data = b"first\r\nsecond\n"
    signature = claim_signing.sign("watch", data, identity, key)
    assert b"\r" not in signature
    claim_signing.verify("watch", data, identity, trusted, signature)
    with pytest.raises(ValueError, match="untrusted"):
        claim_signing.verify("watch", data.replace(b"\r\n", b"\n"), identity, trusted, signature)
    with pytest.raises(ValueError, match="invalid claim artifact signature"):
        claim_signing.verify("watch", data, identity, trusted, signature.replace(b"\n", b"\r\n"))


def test_standalone_workspace_reuses_only_internal_payloads(tmp_path, snapshot):
    target = tmp_path / "work"
    workspace.build(snapshot, snapshot, target)
    big = [p for p in snapshot.rglob("*") if p.is_file() and p.stat().st_size >= 4096]
    assert big
    for path in big:
        a, b = (target / "snapshots" / s / path.relative_to(snapshot) for s in workspace.SIDES)
        assert not path.samefile(a)
        if os.name == "posix":
            assert a.samefile(b) and a.stat().st_mode & 0o222 == 0
    workspace.Workspace(target).verify(replay=True)


@pytest.mark.parametrize("kind", ["snapshot", "workspace"])
def test_pinned_identity_manifest_and_files(tmp_path, snapshot, keys, capsys, kind):
    base = snapshot
    if kind == "workspace":
        base = tmp_path / "work"
        workspace.build(snapshot, snapshot, base)
    receipt = tmp_path / "attestation.json"
    sign = ["attest", "sign", str(base), *keys[0], "--out", str(receipt)]
    verify = ["attest", "verify", str(base), *keys[1], "--receipt", str(receipt)]
    assert main(sign) == 0
    capsys.readouterr()
    assert main(verify) == 0
    info = json.loads(capsys.readouterr().out)
    assert info["kind"] == kind and info["identity"] == "review@example.org"
    assert info["timestamp_verified"] is False
    assert main(verify + ["--expect", "a" * 64]) != 0
    assert main(sign) != 0
    assert main(sign[:-1] + [str(base / "sig")]) != 0
    assert not (base / "sig").exists()
    assert main(verify[:4] + ["other@example.org"] + verify[5:]) != 0
    trusted = Path(keys[1][-1])
    data = trusted.read_text()
    trusted.write_text(data.replace("review@", "unrelated@"))
    assert main(verify) != 0
    trusted.write_text(data)
    original = receipt.read_bytes()
    altered = json.loads(original)
    altered["statement"]["predicate"]["signed_at"] = "2021-01-01T00:00:00+00:00"
    receipt.write_bytes(json_bytes(altered))
    assert main(verify) != 0
    receipt.write_bytes(original)
    assert main(verify) == 0
    other = Path(snapshots.freeze(tmp_path / "store", ["HBB"])["directory"])
    assert main(verify[:2] + [str(other)] + verify[3:]) != 0
    file = base / ("project.json" if kind == "snapshot" else "diff/report.md")
    file.write_bytes(b"tamper")
    assert main(verify) != 0


def test_validating_timestamps_requires_the_exact_receipt_and_trusted_ca(tmp_path, snapshot, keys):
    if not shutil.which("openssl"):
        pytest.skip("OpenSSL not installed")
    receipt = tmp_path / "proof.json"
    assert main(["attest", "sign", str(snapshot), *keys[0], "--out", str(receipt)]) == 0
    verify = ["attest", "verify", str(snapshot), *keys[1], "--receipt", str(receipt)]

    def openssl(*args):
        subprocess.run(["openssl", *args], cwd=tmp_path, check=True, capture_output=True)

    openssl(
        "req",
        "-x509",
        "-newkey",
        "rsa:2048",
        "-nodes",
        "-subj",
        "/CN=Test-local-TSA",
        "-addext",
        "extendedKeyUsage=critical,timeStamping",
        "-keyout",
        "tsa.key",
        "-out",
        "tsa.pem",
    )
    (tmp_path / "serial").write_text("01\n")
    (tmp_path / "tsa.conf").write_text("""[tsa]
default_tsa=local
[local]
serial=serial
signer_cert=tsa.pem
signer_key=tsa.key
signer_digest=sha256
default_policy=1.2.3.4.1
digests=sha256
ess_cert_id_alg=sha256
""")
    for source in ("proof.json", "serial"):
        openssl("ts", "-query", "-data", source, "-sha256", "-cert", "-out", "request.tsq")
        openssl("ts", "-reply", "-config", "tsa.conf", "-queryfile", "request.tsq", "-out", "stamp.tsr")
        result = main(verify + ["--timestamp", str(tmp_path / "stamp.tsr"), "--tsa-ca", str(tmp_path / "tsa.pem")])
        assert (result == 0) == (source == "proof.json")


def test_signed_bundle_trace_has_no_unsigned_fallback(snapshot, tmp_path, keys, capsys, monkeypatch):
    from biomount import impact, impact_bundle
    from biomount.local import updates

    # An empty activation history is still a complete handoff with a registered baseline.
    impact.register("signed", snapshot=snapshot)
    dest = tmp_path / "transfer"
    info = impact_bundle.export("signed", dest)
    monkeypatch.setattr(updates, "history", lambda: pytest.fail("local registry consulted"))
    proof = tmp_path / "signed.json"
    assert main(["attest", "sign", str(dest), *keys[0], "--out", str(proof)]) == 0
    capsys.readouterr()
    trace = ["impact", "trace", "--bundle", str(dest), "--claim", "result", "--receipt", str(proof)]
    assert main(trace) != 0
    assert main(trace + keys[1] + ["--expect", info["bundle_id"]]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["attestation"]["id"] == info["bundle_id"] == result["bundle_id"]
    assert result["attestation"]["identity"] == "review@example.org"
    assert main(trace + keys[1] + ["--expect", "1" * 64]) != 0
    assert main(["impact", "verify", "--name", "signed", *keys[1]]) != 0
    (dest / "README.md").write_text("edited")
    assert main(trace + keys[1]) != 0
