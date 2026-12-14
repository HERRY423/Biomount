"""No KVM required. Fake the host processes, never claim a guest boot."""

import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys

import pytest

from biomount import sandbox


@pytest.fixture(scope="module")
def snapshot(tmp_path_factory):
    home = tmp_path_factory.mktemp("sandbox")
    env = {**sandbox._ENV, "HOME": str(home)}
    index = json.loads(subprocess.check_output(
        [sys.executable, "-m", "biomount", "freeze", "--store", str(home / "snapshots"), "--genes", "HBB"],
        env=env, timeout=30,
    ))
    return ["--snapshot", index["directory"], "--expect", index["snapshot_id"]]


linux = pytest.mark.skipif(sys.platform != "linux" or platform.machine() != "x86_64", reason="Linux KVM profile")


@pytest.fixture
def images(tmp_path):
    pins = []
    for name in ("kernel", "rootfs"):
        file = tmp_path / name
        file.write_bytes(name.encode())
        pins += ["--" + name, str(file), "--" + name + "-sha256", hashlib.sha256(file.read_bytes()).hexdigest()]
    return pins


def invoke(capsys, args, expected=0):
    assert sandbox.command(args) == expected
    output = capsys.readouterr()
    assert not output.err and "secret" not in output.out and "/tmp/" not in output.out
    result = json.loads(output.out)
    assert result["attested"] is False
    return result


def test_no_kvm_no_fallback(snapshot, images, capsys, monkeypatch):
    monkeypatch.setattr(sandbox, "_kvm", lambda: False)
    monkeypatch.setattr(subprocess, "Popen", lambda *a, **kw: pytest.fail("unexpected child process"))
    assert not invoke(capsys, ["doctor"], 2)["checks"]["kvm_api_12"]
    result = invoke(capsys, ["run", *snapshot, *images], 2)
    assert result["reason"] == "missing_prerequisites"


@linux
def test_plan_and_bad_pins_never_boot(snapshot, images, capsys, monkeypatch):
    monkeypatch.setattr(sandbox, "_kvm", lambda: False)
    monkeypatch.setattr(subprocess, "Popen", lambda *a, **kw: pytest.fail("unexpected child process"))
    plan = invoke(capsys, ["plan", *snapshot, *images])
    assert plan["status"] == "inputs_verified_only" and not plan["checks"]["kvm_api_12"]
    monkeypatch.setattr(sandbox, "_checks", lambda args: {"linux_x86_64": True})
    bad = "0" * 64
    assert invoke(capsys, ["probe", *snapshot[:-1], bad], 2)["reason"] == "input_or_runtime_error"
    for index, reason in ((3, "kernel_digest_mismatch"), (7, "rootfs_digest_mismatch")):
        altered = images.copy()
        altered[index] = bad
        assert invoke(capsys, ["run", *snapshot, *altered], 2)["reason"] == reason
    for args in (["--job", "check init=/bin/sh"], ["--timeout", "0"], ["--nic", "user"], ["--job", "abc,net"]):
        with pytest.raises(SystemExit):
            sandbox.command(["run", *snapshot, *images, *args])


@linux
def test_seals_and_regular_files(images, tmp_path):
    src = Path(images[1])
    with sandbox._image(src, "kernel", images[3], True) as fd:
        src.write_bytes(b"changed")
        assert os.pread(fd, 128, 0) == b"kernel"
        with pytest.raises(OSError):
            os.pwrite(fd, b"x", 0)
    path = tmp_path / "link"
    path.symlink_to(src)
    with pytest.raises(OSError):
        with sandbox._image(path, "kernel", images[3], True):
            pytest.fail("symlink accepted")


@linux
def test_payload_replaced_under_intact_manifest(snapshot, images, tmp_path, capsys):
    copy = shutil.copytree(snapshot[1], tmp_path / "copy")
    (copy / "evidence.json").write_bytes(b"{}")
    result = invoke(capsys, ["plan", "--snapshot", str(copy), *snapshot[2:], *images], 2)
    assert result["reason"] == "input_or_runtime_error" and "snapshot_id" not in result


def test_stdio_child_snapshot_only(snapshot, tmp_path):
    args = sandbox._arguments(["probe", *snapshot])
    command = sandbox._backend(args, tmp_path / "socket")
    server = command[command.index("--") + 1:]
    methods = ("initialize", "tools/list", "tools/call", "resources/list")
    wire = "".join(json.dumps({"jsonrpc": "2.0", "id": i, "method": method, "params": {}}) + "\n"
                   for i, method in enumerate(methods))
    response = subprocess.check_output(server, cwd=tmp_path, env={**sandbox._ENV, "HOME": str(tmp_path)},
                                       input=wire, text=True, timeout=10)
    replies = {row["id"]: row for row in map(json.loads, response.splitlines())}
    assert "tools" not in replies[0]["result"]["capabilities"]
    assert replies[1]["result"] == {"tools": []}
    assert replies[2]["error"]["code"] == -32601
    resources = replies[3]["result"]["resources"]
    assert any(row["uri"].startswith(f"bio://snapshot/{args.expect}/") for row in resources)


# Local doubles inspect the exact argv, descriptors, connection and environment.
_BACKEND = """
import os, socket, struct, sys
assert 'FAKE_SECRET' not in os.environ and os.environ['BIOMOUNT_MODE'] == 'offline'
assert sys.argv[7] == 'stdio://' and sys.argv[9] == '--'
os.umask(0o177)
with socket.socket(socket.AF_UNIX) as listener:
    listener.bind(sys.argv[8])
    listener.listen()
    peer, _ = listener.accept()
    with peer:
        request = peer.recv(12)
        if request:
            assert request == struct.pack('<III', 1, 1, 0)
            peer.sendall(struct.pack('<IIIQ', 1, 5, 8, 1 << 32))
"""

_QEMU = """
import os, socket, sys, time
def arg(name):
    return sys.argv[sys.argv.index(name)+1]
assert 'FAKE_SECRET' not in os.environ and 'PYTHONPATH' not in os.environ
assert 'accel=kvm' in arg('-machine') and arg('-nic') == 'none' and '-nodefaults' in sys.argv
assert arg('-monitor') == 'none' and arg('-display') == 'none' and '-no-user-config' in sys.argv
assert arg('-drive').endswith(',format=raw,if=virtio,readonly=on')
assert open(arg('-kernel'), 'rb').read() == b'kernel'
assert open(arg('-drive').split(',')[0][5:], 'rb').read() == b'rootfs'
assert all('snapshot' not in a for a in sys.argv)
with socket.socket(socket.AF_UNIX) as peer:
    peer.connect(arg('-chardev').split('path=')[1])
    job, digest = arg('-append').split()[-2:]
    print('secret')
    if job == 'sleep':
        time.sleep(20)
    if job == 'oversize':
        print('x' * 65537)
    if job != 'missing':
        print('BIOMOUNT_OK', job, digest)
    if job == 'fail':
        sys.exit(1)
"""


@pytest.fixture
def doubles(tmp_path, monkeypatch):
    monkeypatch.setenv("FAKE_SECRET", "secret")
    monkeypatch.setenv("PYTHONPATH", "secret")
    # Root CI hosts are allowed to execute only these test doubles.
    monkeypatch.setattr(sandbox, "_checks", lambda args: {"linux_x86_64": True})
    for name, script in (("backend", _BACKEND), ("qemu", _QEMU)):
        path = tmp_path / name
        path.write_text(f"#!{sys.executable}\n{script}")
        path.chmod(0o700)
    return ["--backend", str(tmp_path / "backend"), "--qemu", str(tmp_path / "qemu")]


@linux
def test_probe_does_not_use_qemu(snapshot, doubles, capsys):
    result = invoke(capsys, ["probe", *snapshot, *doubles[:2], "--timeout", "5"])
    assert result["status"] == "vhost_features_received" and result["features"] == 1 << 32


@linux
@pytest.mark.parametrize("before,after,reason", [("0o177", "0o022", "unsafe_backend_socket"),
                                                ("1 << 32", "0", "vhost_bad_features")])
def test_probe_rejects_unsafe_or_wrong_backend(snapshot, doubles, capsys, before, after, reason):
    backend = Path(doubles[1])
    backend.write_text(backend.read_text().replace(before, after))
    result = invoke(capsys, ["probe", *snapshot, *doubles[:2], "--timeout", "5"], 2)
    assert result["reason"] == reason


@linux
@pytest.mark.parametrize("job,reason", [("check", None), ("missing", "guest_completion_missing"),
                                        ("fail", "qemu_failed"), ("oversize", "guest_output_limit"),
                                        ("sleep", "timeout")])
def test_host_orchestration(snapshot, images, doubles, capsys, monkeypatch, job, reason):
    children = []
    launch = subprocess.Popen

    def record(*args, **kwargs):
        proc = launch(*args, **kwargs)
        children.append((proc, Path(kwargs["cwd"])))
        return proc

    monkeypatch.setattr(subprocess, "Popen", record)
    result = invoke(capsys, ["run", *snapshot, *images, *doubles, "--job", job, "--timeout",
                             "1" if job == "sleep" else "5"], 2 if reason else 0)
    assert len(children) == 2
    assert all(proc.poll() is not None and not cwd.exists() for proc, cwd in children)
    if reason:
        assert result["reason"] == reason
    else:
        assert result["status"] == "guest_reported_success" and result["qemu_exit"] == 0
