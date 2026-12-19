"""Mount argument safety, opt-in controls and compatibility with the static mount."""
import json
from unittest.mock import Mock

import pytest

from biomount import mount
from biomount.config import CONFIG


@pytest.fixture(autouse=True)
def isolated(tmp_path, monkeypatch):
    for key in ("BIOMOUNT_PROJECT", "BIOMOUNT_SNAPSHOT", "BIOMOUNT_DEADLINE", "MCPFS_REQUEST_MAX_MS", "MCPFS_REQUEST_IDLE_MS"):
        monkeypatch.delenv(key, raising=False)
    monkeypatch.setenv("MCPFS_FUSEFS", "/test/mcpfs")
    monkeypatch.setattr(mount, "_require_runtime", lambda binary, options: None)
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path)
    monkeypatch.setattr(mount.os, "execvpe", Mock(side_effect=SystemExit(0)))


def launch(path, *options):
    with pytest.raises(SystemExit) as exc:
        mount.run([str(path), *options], [])
    assert exc.value.code == 0
    _, cmd, env = mount.os.execvpe.call_args.args
    return cmd, env


def test_lazy_no_preload_and_no_inherited_ambient_authority(tmp_path, monkeypatch):
    catalog = tmp_path / "gene-catalog"
    catalog.mkdir()
    (catalog / "active.json").write_text("{}")
    keys = ("MCPFS_DYNAMIC", "MCPFS_OBSERVE", "MCPFS_BACKING_SOCKET", "MCPFS_BACKING_EXPECT",
            "MCPFS_BACKING_FILES", "MCPFS_CTL_SOCK")
    for key in keys:
        monkeypatch.setenv(key, "other-mount")
    cmd, env = launch(tmp_path / "m")
    assert cmd[-2:] == ["serve", "--classic"]
    assert not set(keys).intersection(env) and "--dynamic" not in cmd
    assert cmd[2:4] == ["--catalog-budget-mib", "256"]
    assert (env["MCPFS_REQUEST_IDLE_MS"], env["MCPFS_REQUEST_MAX_MS"]) == ("5000", "30000")
    assert env["BIOMOUNT_DEADLINE"] == "25"
    monkeypatch.setenv("MCPFS_REQUEST_IDLE_MS", "4000")
    cmd, env = launch(tmp_path / "m", "--dynamic", "--observe", "--mode", "open",
                      "--backing-socket", "/private/records", "--backing-expect", "a"*64,
                      "--ctl-sock", "/private/ctl", "--max-nodes", "2500")
    assert cmd[2:7] == ["--ctl-sock", "/private/ctl", "--max-nodes", "2500", "stdio://"]
    assert "--catalog-budget-mib" not in cmd and cmd[-5:] == ["--mode", "offline", "serve", "--classic", "--dynamic"]
    assert env["MCPFS_BACKING_EXPECT"] == "a"*64 and env["MCPFS_BACKING_SOCKET"] == "/private/records"
    assert env["MCPFS_OBSERVE"] == env["MCPFS_DYNAMIC"] == "1" and "MCPFS_CTL_SOCK" not in env
    assert env["MCPFS_REQUEST_IDLE_MS"] == "4000" and "MCPFS_REQUEST_MAX_MS" not in env


@pytest.mark.parametrize("args", [
    ["--fast-fail-s", "0"], ["--fast-fail-s", "121"],
    ["--dynamic", "--workspace", "."], ["--dynamic", "--snapshot", "."],
    ["--dynamic", "--with-biomcp"],
    ["--dynamic", "--resource", "file:///tmp"], ["--ctl-sock", "relative"],
    ["--ctl-sock", "/private/ctl", "--with-biomcp"], ["--backing-socket", "/private/records"],
    ["--backing-expect", "a"*64], ["--backing-socket", "/private/records", "--backing-expect", "oops"],
    ["--project", "not-loaded", "--backing-socket", "/private/records", "--backing-expect", "a"*64],
])
def test_refuse_before_mount(tmp_path, args):
    target = tmp_path / "m"
    with pytest.raises(ValueError):
        mount.run([str(target), *args], [])
    assert not target.exists()
    mount.os.execvpe.assert_not_called()


def test_managed_peers_with_dynamic_control_and_multiple_projections(tmp_path, monkeypatch):
    monkeypatch.setattr(mount, "_network_namespace", lambda: "/usr/bin/unshare")
    extra = ("--backing-add", "calls", "/private/b", "b" * 64)
    cmd, env = launch(tmp_path / "m", "--mode", "open", *extra)
    assert "offline" in cmd and "MCPFS_BACKING_SOCKET" not in env
    assert json.loads(env["MCPFS_BACKING_FILES"]) == [list(extra[1:])]
    cmd, env = launch(tmp_path / "m", "--dynamic", "--govern-peers", "--with-biomcp",
                      "--ctl-sock", "/private/ctl", "--backing-socket", "/private/a",
                      "--backing-expect", "a" * 64, *extra)
    assert [cmd[i + 1] for i, v in enumerate(cmd) if v == "--server"] == ["core", "wide"]
    assert cmd.count("offline") == 2 and cmd.count("--dynamic") == 1
    assert cmd[-6:] == ["biomount.peer_proxy", "offline", "wide", "/usr/bin/unshare", "biomcp", "serve"]
    assert env["MCPFS_BACKING_EXPECT"] == "a" * 64
    assert json.loads(env["MCPFS_BACKING_FILES"]) == [list(extra[1:])]


@pytest.mark.parametrize("args", [
    ["--backing-add", "../x", "/private/b", "b" * 64],
    ["--backing-add", "records", "/private/b", "b" * 64],
    ["--backing-add", "calls", "relative", "b" * 64],
    ["--backing-add", "calls", "/private/b", "B" * 64],
    ["--backing-add", "calls", "/private/a", "b" * 64],
    ["--backing-add", "calls", "/private/b", "b" * 64, "--ctl-sock", "/private/b"],
    ["--backing-add", "calls", "/private/b.token", "b" * 64, "--ctl-sock", "/private/b"],
    [v for i in range(8) for v in ("--backing-add", str(i), f"/private/{i}", "b" * 64)],
    ["--govern-peers", "--extra-server", "local", "example"],
    ["--dynamic", "--govern-peers", "--extra-server", "bio", "example"],
    ["--unsafe-unmanaged-peers", "--with-biomcp"],
])
def test_invalid_mixed_mount_fails_before_discovery(tmp_path, args, monkeypatch):
    monkeypatch.setattr(mount, "_network_namespace", Mock(side_effect=AssertionError))
    target = tmp_path / "m"
    with pytest.raises(ValueError):
        mount.run([str(target), "--backing-socket", "/private/a", "--backing-expect", "a" * 64, *args], [])
    assert not target.exists()
    mount.os.execvpe.assert_not_called()


def test_short_deadline_overrides_progress_but_keeps_explicit_server_limit(tmp_path, monkeypatch):
    monkeypatch.setenv("BIOMOUNT_DEADLINE", "0.25")
    _, env = launch(tmp_path / "m")
    assert env["BIOMOUNT_DEADLINE"] == "0.25"
    monkeypatch.setenv("MCPFS_REQUEST_MAX_MS", "50000")
    _, env = launch(tmp_path / "m", "--fast-fail-s", "4")
    assert env["MCPFS_REQUEST_MAX_MS"] == env["MCPFS_REQUEST_IDLE_MS"] == "4000"
    assert env["BIOMOUNT_DEADLINE"] == "0.25"


def test_socket_must_remain_reachable_across_mount(tmp_path):
    mountpoint = tmp_path / "mount"
    with pytest.raises(ValueError, match="outside"):
        mount.run([str(mountpoint), "--ctl-sock", str(mountpoint / "ctl")], [])
    path = str(tmp_path / "same")
    with pytest.raises(ValueError, match="distinct"):
        mount.run([str(mountpoint), "--ctl-sock", path, "--backing-socket", path, "--backing-expect", "a"*64], [])
    with pytest.raises(ValueError, match="distinct"):
        mount.run([str(mountpoint), "--ctl-sock", path, "--backing-socket", path + ".token",
                   "--backing-expect", "a"*64], [])
    assert not mountpoint.exists()

def test_backing_and_scoped_templates_share_only_one_offline_core(tmp_path):
    from biomount.projects import PROJECT_FORMAT

    project = tmp_path / "project.json"
    project.write_text(json.dumps({"format": PROJECT_FORMAT, "name": "panel", "assembly": "GRCh38", "genes": ["HBB"]}))
    bar = ("--dynamic", "--backing-socket", "/private/records", "--backing-expect", "1" * 64)
    for scope in (("--live",), ("--project", str(project), "--live")):
        cmd, env = launch(tmp_path / "m", *bar, *scope)
        assert "--live" in cmd and "offline" in cmd and env["MCPFS_DYNAMIC"] == "1"
        assert env["MCPFS_BACKING_EXPECT"] == "1" * 64
    for scope, name in (("--snapshot", "manifest.json"), ("--workspace", "workspace.json")):
        (tmp_path / name).write_text("{}")
        cmd, env = launch(tmp_path / "m", *bar, scope, str(tmp_path))
        assert cmd[-2:] == [scope, str(tmp_path)] and "offline" in cmd and "--dynamic" in cmd
        assert env["MCPFS_BACKING_SOCKET"] == "/private/records"
        with pytest.raises(ValueError, match="live"):
            mount.run([str(tmp_path / "bad"), *bar, scope, str(tmp_path), "--live"], [])
