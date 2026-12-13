"""Offline contract tests. The cosign process is replaced, never the Biomount validation path."""

import hashlib
import json
from pathlib import Path
import subprocess

import pytest

from biomount import advisory, advisory_store as store, feed_signature
from biomount.__main__ import main
from biomount.config import CONFIG
from biomount.projects import json_bytes


@pytest.fixture
def candidate(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "db")
    feed = advisory._envelope(
        "clinvar", "2026-12-08", "1" * 64, "2" * 64, "3" * 64, "4" * 64,
        [{"field": "clinvar.review_status", "keys": ["VCV000000002"],
          "scope": {"assembly": "GRCh38"}, "value_sha256": None}],
    )
    folder, bundle, root = (tmp_path / name for name in ("feed", "sigstore.json", "root.json"))
    store.publish(folder, feed)
    bundle.write_bytes(json_bytes({
        "messageSignature": {"signature": "test"},
        "verificationMaterial": {"tlogEntries": [{"inclusionProof": {"checkpoint": {"envelope": "test"}}}]},
    }))
    root.write_bytes(b"independent receiver root")
    return folder, feed, bundle, root


def test_cosign_verifies_exact_import_with_pinned_identity(candidate, monkeypatch, capsys):
    folder, feed, bundle, root = candidate
    monkeypatch.setenv("COSIGN_INSECURE_IGNORE_TLOG", "true")
    checked = []

    def run(cmd, *, cwd, env, **kwargs):
        assert cmd[:2] == ["cosign", "verify-blob"] and "--offline" in cmd
        assert cmd[cmd.index("--certificate-identity") + 1] == (
            "https://github.com/HERRY423/Biomount/.github/workflows/publish-advisory.yml@refs/heads/main"
        )
        assert cmd[cmd.index("--certificate-oidc-issuer") + 1] == "https://token.actions.githubusercontent.com"
        assert not any("insecure" in arg or "regexp" in arg for arg in cmd)
        assert "COSIGN_INSECURE_IGNORE_TLOG" not in env
        assert (Path(cwd) / cmd[cmd.index("--trusted-root") + 1]).read_bytes() == root.read_bytes()
        assert (Path(cwd) / cmd[cmd.index("--bundle") + 1]).read_bytes() == bundle.read_bytes()
        assert (Path(cwd) / cmd[-1]).read_bytes() == json_bytes(feed)
        checked.append(cmd)
        if len(checked) == 2:
            (folder / "feed.json").write_bytes(b"changed after validation")
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(subprocess, "run", run)
    args = [str(folder), "--sigstore-bundle", str(bundle), "--trusted-root", str(root)]
    assert main(["advisory", "verify", *args]) == 0
    info = json.loads(capsys.readouterr().out)
    assert info["trust"]["sigstore"]["bundle_sha256"] == hashlib.sha256(bundle.read_bytes()).hexdigest()
    assert info["trust"]["sigstore"]["trusted_root_sha256"] == hashlib.sha256(root.read_bytes()).hexdigest()
    assert not store.catalog()["streams"]
    assert main(["advisory", "install", *args, "--stream", "clinvar"]) == 0
    assert len(checked) == 2
    assert store.load("clinvar") == feed
    assert store.resolve("clinvar")["trust"] == info["trust"]


def test_no_silent_downgrade_even_with_matching_digest(candidate, monkeypatch):
    folder, feed, bundle, root = candidate
    pin = feed["feed_id"]
    opts = {"sigstore_bundle": bundle, "trusted_root": root}
    monkeypatch.setattr(subprocess, "run", lambda *a, **kw: pytest.fail("invalid material sent to cosign"))
    for bad in ({"sigstore_bundle": bundle}, {"trusted_root": root}, {**opts, "identity": "other"}):
        with pytest.raises(ValueError):
            store.install(folder, "clinvar", expected=pin, **bad)
    with pytest.raises(ValueError, match="digest"):
        store.verify(folder, "0" * 64, **opts)
    bundle.write_bytes(b'{"messageSignature":true,"verificationMaterial":{"tlogEntries":[]}}')
    with pytest.raises(ValueError, match="Rekor"):
        store.install(folder, "clinvar", expected=pin, **opts)
    assert not store.catalog()["streams"]


@pytest.mark.parametrize("failure", [False, FileNotFoundError(), subprocess.TimeoutExpired("cosign", 30)])
def test_verifier_failure_cannot_import(candidate, monkeypatch, failure):
    def fail(cmd, **kwargs):
        if failure:
            raise failure
        return subprocess.CompletedProcess(cmd, 1)

    monkeypatch.setattr(subprocess, "run", fail)
    folder, feed, bundle, root = candidate
    with pytest.raises(ValueError, match="Sigstore"):
        store.install(folder, "clinvar", expected=feed["feed_id"], sigstore_bundle=bundle, trusted_root=root)
    assert not store.catalog()["streams"]


def test_signature_can_be_checked_after_pin_without_advancing_stream(candidate, monkeypatch):
    folder, feed, bundle, root = candidate
    store.install(folder, "clinvar", expected=feed["feed_id"])
    monkeypatch.setattr(subprocess, "run", lambda cmd, **kw: subprocess.CompletedProcess(cmd, 0))
    store.install(folder, "clinvar", sigstore_bundle=bundle, trusted_root=root)
    (entry,) = store.catalog()["streams"]["clinvar"]
    assert entry["trust"]["pinned"] and entry["trust"]["sigstore"]["certificate_identity"] == feed_signature.IDENTITY
