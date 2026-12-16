"""Run publishing logic against local fixtures. No remote Git, registry or signing calls."""

import hashlib
import io
import json
from pathlib import Path
import shutil
import stat
import subprocess
import zipfile

import pytest

from biomount import feed_signature as sig
from biomount import observatory
from biomount.execution import digest
from biomount.projects import json_bytes
from scripts import publish_observatory as publish

RELEASE = "a" * 64
SHARD = "objects/" + "b" * 64 + ".parquet"
PROOF = json_bytes({
    "messageSignature": {"signature": "example"},
    "verificationMaterial": {"tlogEntries": [{"inclusionProof": {"checkpoint": {"envelope": "test"}}}]},
})


def test_keyless_manifest_has_its_own_pinned_identity(tmp_path, monkeypatch):
    bundle, root = tmp_path / "proof", tmp_path / "trusted"
    bundle.write_bytes(PROOF)
    root.write_bytes(b"local trust material")
    manifest = {"format": "biomount.observatory.v1", "release_id": RELEASE}

    def check(cmd, *, cwd, **kwargs):
        assert cmd[:3] == ["cosign", "verify-blob", "--offline"]
        assert cmd[cmd.index("--certificate-identity") + 1] == (
            "https://github.com/HERRY423/Biomount/.github/workflows/publish-observatory.yml@refs/heads/main"
        )
        assert cmd[cmd.index("--certificate-oidc-issuer") + 1] == "https://token.actions.githubusercontent.com"
        assert cmd[-1] == "manifest.json" and (Path(cwd) / cmd[-1]).read_bytes() == json_bytes(manifest)
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(subprocess, "run", check)
    trust = sig.verify_observatory(manifest, bundle, root)
    assert trust["sigstore"]["certificate_identity"] != sig.IDENTITY
    with pytest.raises(ValueError, match="supply both"):
        sig.verify_observatory(manifest, bundle, None)


def test_only_approved_successful_main_run_is_accepted():
    meta = {"name": "observatory-42-2", "workflow_run": {"id": 42, "head_sha": "a"},
            "size_in_bytes": 100, "expired": False}
    run = {"id": 42, "run_attempt": 2, "path": ".github/workflows/observatory.yml", "event": "schedule",
           "head_branch": "main", "head_repository": {"full_name": publish.REPO}, "status": "completed",
           "conclusion": "success", "head_sha": "a"}
    publish.candidate_origin(meta, run)
    for name, invalid in (("path", "other"), ("event", "pull_request"), ("head_branch", "work"),
                          ("head_sha", "b"), ("run_attempt", 3), ("conclusion", "failure"),
                          ("head_repository", {"full_name": "fork/biomount"})):
        with pytest.raises(ValueError):
            publish.candidate_origin(meta, {**run, name: invalid})


def archive(*entries):
    data = io.BytesIO()
    with zipfile.ZipFile(data, "w") as z:
        z.writestr("manifest.json", b"{}")
        for entry in entries:
            z.writestr(entry, b"payload")
    return data


def test_only_public_manifest_and_named_shards_in_artifact(tmp_path):
    symlink = zipfile.ZipInfo(SHARD)
    symlink.external_attr = stat.S_IFLNK << 16
    for i, bad in enumerate(("../data", "private.tsv", publish.SIGNATURE, "objects/x.parquet", symlink)):
        with pytest.raises(ValueError):
            publish.unpack(archive(bad), tmp_path / str(i))
    publish.unpack(archive(SHARD), tmp_path / "ok")
    assert (tmp_path / "ok" / SHARD).read_bytes() == b"payload"
    publish.unpack(archive(), tmp_path / "empty")
    assert publish.files(tmp_path / "empty") == ["manifest.json"]


def test_archived_empty_delta_runs_real_offline_cli_before_signing(tmp_path, monkeypatch):
    manifest = {"format": observatory.FORMAT, "observed": "2026-12-08", "scope": "full", "sources": {}}
    for name, floor in observatory.FLOORS.items():
        info = {"sha256": "a" * 64, "bytes": 123, "rows": floor}
        manifest["sources"][name] = {
            "baseline": info, "current": info, "objects": [],
            "counts": {"unchanged": floor, "changed": 0, "baseline_only": 0, "current_only": 0},
        }
    manifest["release_id"] = digest(manifest)
    original = publish.command

    def local(*args, **kw):
        if args[0] != "gh":
            assert args[1:8] == ("-m", "biomount.brief_cli", "--mode", "offline", "data", "observatory", "verify")
            return original(*args, **kw)
        if args[-1].endswith("/zip"):
            with zipfile.ZipFile(kw["stdout"], "w") as z:
                z.writestr("manifest.json", json_bytes(manifest))
            return
        if args[-1].endswith("/artifacts/1"):
            return json.dumps({"name": "observatory-42-1", "workflow_run": {"id": 42, "head_sha": RELEASE},
                               "size_in_bytes": 1000, "expired": False})
        if args[-1].endswith("/runs/42"):
            return json.dumps({"id": 42, "run_attempt": 1, "head_sha": RELEASE, "head_branch": "main",
                               "head_repository": {"full_name": publish.REPO}, "event": "workflow_dispatch",
                               "path": ".github/workflows/observatory.yml", "status": "completed", "conclusion": "success"})
        return '{"visibility":"public"}'

    monkeypatch.setattr(publish, "command", local)
    assert publish.download("1", manifest["release_id"], tmp_path / "good") == manifest["observed"]
    with pytest.raises(subprocess.CalledProcessError):
        publish.download("1", RELEASE, tmp_path / "bad")


@pytest.mark.skipif(not shutil.which("git"), reason="Git command line required")
def test_retry_reuses_signed_git_tree_and_rejects_new_bytes(tmp_path, monkeypatch):
    # Exercise real bare Git plumbing but intercept every remote operation.
    original = publish.command
    commits = []
    verified = []

    def local(*args, cwd=None, **kwargs):
        assert args[0] == "git"
        if args[1] == "-c":
            op = args[3]
            if op == "remote":
                return ""
            if op == "ls-remote":
                assert args[-1] == "refs/heads/observatory"
                return commits[-1] if commits else ""
            if op == "fetch":
                original("git", "fetch", "--quiet", str(tmp_path / "git1"), commits[-1], cwd=cwd)
                return ""
            if op == "push":
                commit, branch = args[-1].split(":")
                assert branch == "refs/heads/observatory"
                commits.append(commit)
                original("git", "update-ref", branch, commit, cwd=cwd)
                return ""
        return original(*args, cwd=cwd, **kwargs)

    def signer(target):
        marker = target / publish.SIGNATURE
        verified.append(marker.exists())
        if not marker.exists():
            marker.write_bytes(PROOF)
        assert marker.read_bytes() == PROOF

    monkeypatch.setattr(publish, "command", local)
    monkeypatch.setattr(publish, "sign_or_check", signer)
    for attempt in ("git1", "git2", "git3"):
        target = tmp_path / (attempt + "-candidate")
        publish.unpack(archive(SHARD), target)
        if attempt == "git3":
            (target / SHARD).write_bytes(b"conflicting content")
            with pytest.raises(ValueError, match="conflicting"):
                publish.publish_git(target, RELEASE, tmp_path / attempt)
        else:
            publish.publish_git(target, RELEASE, tmp_path / attempt)
    # A different candidate cannot move past the signed Git tree if GHCR
    # failed before the GitHub draft was created.
    other = tmp_path / "different-candidate"
    publish.unpack(archive(SHARD), other)
    with pytest.raises(ValueError, match="incomplete observatory publication"):
        publish.publish_git(other, "b" * 64, tmp_path / "git4", catalog={})
    assert verified == [False, True] and len(commits) == 1
    assert not original("git", "show-ref", cwd=tmp_path / "git1").strip().endswith("refs/heads/main")


@pytest.mark.parametrize("tags, remote, writes", [("", "a", 1), (RELEASE, "a", 0), (RELEASE, "b", 0)])
def test_registry_conflict_never_retags_a_release(tmp_path, monkeypatch, tags, remote, writes):
    target = tmp_path / "public"
    publish.unpack(archive(), target)
    (target / publish.SIGNATURE).write_bytes(PROOF)
    commands = []

    def local(*args, **kwargs):
        commands.append(args)
        if args[1] == "push":
            assert "--oci-layout" in args and "manifest.sigstore.json:application/json" in args
        if args[1] == "cp":
            assert args[-1] == publish.REGISTRY and "@sha256:" in args[-2]
        if args[1] == "resolve":
            return "sha256:" + ("a" if "--oci-layout" in args else remote) * 64
        if args[1:3] == ("repo", "tags"):
            return tags

    monkeypatch.setattr(publish, "command", local)
    args = (target, RELEASE, "2026-12-08", tmp_path / "oci")
    if remote == "b":
        with pytest.raises(ValueError, match="conflicting"):
            publish.publish_registry(*args)
    else:
        publish.publish_registry(*args)
        assert "--registry-config" in commands[-1]
    assert sum(cmd[1] == "tag" for cmd in commands) == writes


def action():
    import runpy
    path = Path(__file__).resolve().parents[1] / ".github/actions/biomount-watch/run.py"
    return runpy.run_path(str(path))


def test_action_and_publisher_exchange_only_named_objects(tmp_path):
    source = tmp_path / "candidate"
    publish.unpack(archive(SHARD), source)
    (source / publish.SIGNATURE).write_bytes(PROOF)
    (source / "private-study.vcf").write_bytes(b"never copied")
    for n in ("a", "b"):
        publish.release_archive(source, tmp_path / n)
    assert (tmp_path / "a").read_bytes() == (tmp_path / "b").read_bytes()
    unpack = action()["unpack"]
    result = tmp_path / "consumer"
    unpack(tmp_path / "a", result)
    assert (result / SHARD).read_bytes() == b"payload"
    assert not (result / "private-study.vcf").exists()
    for k, item in enumerate(("unexpected", "../sibling", "objects/../file", "objects/y.parquet")):
        with pytest.raises(ValueError):
            unpack(archive(publish.SIGNATURE, item), tmp_path / str(k))


def test_action_wrong_wheel_pin_stops_before_loading_software(tmp_path, monkeypatch):
    def no_command(*a, **kw):
        pytest.fail("must reject the wheel before executing anything")
    monkeypatch.setattr(subprocess, "run", no_command)
    wheel = tmp_path / "fake.whl"
    wheel.write_bytes(b"unexpected bytes")
    with pytest.raises(ValueError):
        action()["cli"](tmp_path, {}, False, wheel, None, False)


@pytest.mark.parametrize("sign", [False, True])
def test_action_summary_keeps_raw_vcf_and_local_outputs_private(tmp_path, monkeypatch, upstream, sign):
    env = {"BM_PATH": str(upstream("golden.postprocess_single_site_output.vcf.gz")),
           "BM_GATE": "incomplete", "BM_STREAM": "local", "BM_EXPECT": RELEASE, "BM_ASSEMBLY": "GRCh37",
           "GITHUB_STEP_SUMMARY": str(tmp_path / "summary"), "GITHUB_OUTPUT": str(tmp_path / "outputs"),
           "RUNNER_TEMP": str(tmp_path)}
    key = tmp_path / "local-identity"
    if sign:
        key.write_bytes(b"fixture")
        env.update(BM_REPORT_KEY=str(key), BM_REPORT_IDENTITY="reviewer@example.org")
    for k, v in env.items():
        monkeypatch.setenv(k, v)
    seen = []
    data = {"summary": {"matches": 0, "review": 1, "uncovered": 2, "unassessed_records": 3,
                        "unresolved_dependencies": 0}, "normalization": {"partial_records": 7},
            "audit_id": "b"*64, "private": "never print this"}

    def launch(argv, **kw):
        assert kw["env"]["UV_OFFLINE"] == "1" and "BM_PATH" not in kw["env"]
        assert "BM_REPORT_KEY" not in kw["env"]
        if argv[0] == "ssh-keygen":
            assert argv == ["ssh-keygen", "-y", "-f", str(key.resolve())]
            return subprocess.CompletedProcess(argv, 0, b"ssh-ed25519 fixture", b"")
        seen.append(argv)
        if "watch" in argv:
            assert str(key.resolve()) not in argv
            return subprocess.CompletedProcess(argv, 1, json.dumps(data).encode(), b"secret record")
        Path(argv[argv.index("--out") + 1]).write_text("<html/>")
        assert ("--key" in argv) == sign
        page = {"signature": "created" if sign else "unsigned", "id": data["audit_id"],
                "sha256": hashlib.sha256(b"<html/>").hexdigest()}
        return subprocess.CompletedProcess(argv, 0, json.dumps(page).encode(), b"")

    monkeypatch.setattr(subprocess, "run", launch)
    assert action()["main"]() == 1
    assert len(seen) == 2 and "report" in seen[1] and data["audit_id"] in seen[1]
    summary = (tmp_path / "summary").read_text()
    assert "review | 1" in summary and "reviewer@example.org" not in summary
    assert "partially assessed records | 7" in summary
    assert "report-signed=" + str(sign).lower() in (tmp_path / "outputs").read_text()
    assert not any(k in summary for k in ("private", "secret", "never print", ".vcf", str(tmp_path)))
