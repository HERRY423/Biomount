"""Opt-in, Linux x86-64 KVM runner for one fixed, read-only snapshot.

Image pins and the guest's success signal are not hardware attestation.
No live MCP server, tool invocation, inherited credential or host work share.
"""

import argparse
from contextlib import contextmanager, nullcontext
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import selectors
import signal
import socket
import stat
import struct
import subprocess
import sys
import tempfile
import threading
import time

from .snapshots import Snapshot

_PACKAGE = Path(__file__).resolve().parents[1]
_BACKEND = _PACKAGE / "third_party/mcpfs/target/release/mcpfs-virtiofs"
_ENV = {"PATH": "/usr/bin:/bin", "LANG": "C", "BIOMOUNT_MODE": "offline"}
# The same snapshot-only service as "serve --snapshot", with the host's
# expected ID checked again after the process boundary. No mutable selectors.
_SERVER = """import sys
sys.path.insert(0, sys.argv[1])
from biomount import policy, server, snapshots
with policy.mount("offline"):
    server.serve_stdio(snapshot=snapshots.Snapshot(sys.argv[2], sys.argv[3]))
"""


class Blocked(Exception):
    """Only disclose fixed reasons, never a path, subprocess log or guest text."""


def _kvm():
    import fcntl

    with open("/dev/kvm", "rb+", buffering=0) as device:
        return stat.S_ISCHR(os.fstat(device.fileno()).st_mode) and fcntl.ioctl(device, 0xAE00) == 12


def _executable(path):
    return path.is_absolute() and path.is_file() and os.access(path, os.X_OK)


def _checks(args):
    linux = sys.platform == "linux" and platform.machine() == "x86_64"
    checks = {"linux_x86_64": linux, "nonroot": linux and os.geteuid() != 0,
              "backend_executable": _executable(args.backend)}
    if args.action != "probe":
        try:
            checks["kvm_api_12"] = linux and _kvm()
        except OSError:
            checks["kvm_api_12"] = False
        checks["memfd"] = (linux and hasattr(os, "memfd_create") and hasattr(os, "MFD_ALLOW_SEALING")
                           and Path("/proc/self/fd").is_dir())
        checks["qemu_executable"] = _executable(args.qemu)
    return checks


@contextmanager
def _image(path, kind, expected, seal):
    # The host may replace or edit a source path between verification and
    # QEMU startup. Pass only immutable copies of the bytes that were hashed.
    with _image_target(kind, seal) as target:
        limit = (128 if kind == "kernel" else 2048) << 20
        digest = hashlib.sha256()

        def opener(p, flags):
            return os.open(p, flags | os.O_NOFOLLOW | os.O_NONBLOCK)

        with open(path, "rb", opener=opener) as source:
            meta = os.fstat(source.fileno())
            if not stat.S_ISREG(meta.st_mode) or not 0 < meta.st_size <= limit:
                raise Blocked(kind + "_size_or_type")
            while block := source.read(1 << 20):
                limit -= len(block)
                if limit < 0:
                    raise Blocked(kind + "_size_or_type")
                digest.update(block)
                if seal:
                    target.write(block)
        if digest.hexdigest() != expected:
            raise Blocked(kind + "_digest_mismatch")
        if seal:
            import fcntl

            target.flush()
            # Linux F_ADD_SEALS, F_GET_SEALS and SEAL | SHRINK | GROW | WRITE.
            # Some Linux Python builds do not expose the symbolic constants.
            fcntl.fcntl(target, 1033, 15)
            if fcntl.fcntl(target, 1034) & 15 != 15:
                raise Blocked("image_not_sealed")
            target.seek(0)
        yield target.fileno() if seal else None


def _image_target(kind, seal):
    if not seal:
        return nullcontext()
    return os.fdopen(os.memfd_create(kind, os.MFD_CLOEXEC | os.MFD_ALLOW_SEALING), "wb")


def _backend(args, sock):
    return [args.backend, "--guest-helper", "/usr/local/bin/mcpfs", "--uid", "1000", "--gid", "1000",
            "stdio://", sock, "--", sys.executable, "-I", "-B", "-c", _SERVER, _PACKAGE,
            args.snapshot.resolve(), args.expect]


def _qemu(args, sock, kernel, root):
    return [args.qemu, "-nodefaults", "-no-user-config", "-display", "none", "-monitor", "none",
            "-nic", "none", "-serial", "stdio", "-no-reboot",
            "-sandbox", "on,obsolete=deny,elevateprivileges=deny,spawn=deny,resourcecontrol=deny",
            "-machine", "q35,accel=kvm,memory-backend=ram", "-cpu", "host", "-m", "1024M",
            "-object", "memory-backend-memfd,id=ram,size=1024M,share=on",
            "-chardev", f"socket,id=vfs,path={sock}", "-device", "vhost-user-fs-pci,chardev=vfs,tag=mcpfs",
            "-drive", f"file=/proc/self/fd/{root},format=raw,if=virtio,readonly=on",
            "-kernel", f"/proc/self/fd/{kernel}",
            "-append", "root=/dev/vda ro rootfstype=squashfs,erofs console=ttyS0 quiet panic=1 "
                       f"init=/sbin/biomount-init -- {args.job} {args.expect}"]


def _remaining(deadline):
    seconds = deadline - time.monotonic()
    if seconds <= 0:
        raise Blocked("timeout")
    return seconds


@contextmanager
def _child(argv, cwd, *, fds=()):
    proc = subprocess.Popen(argv, cwd=cwd, env={**_ENV, "HOME": str(cwd)}, start_new_session=True,
                            close_fds=True, pass_fds=fds, stdin=subprocess.DEVNULL,
                            stdout=subprocess.PIPE if fds else subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    try:
        yield proc
    finally:
        if proc.stdout:
            proc.stdout.close()
        if proc.poll() is None:
            for sig in (signal.SIGTERM, signal.SIGKILL):
                try:
                    os.killpg(proc.pid, sig)
                    proc.wait(timeout=1)
                    break
                except ProcessLookupError:
                    proc.wait(timeout=1)
                    break
                except subprocess.TimeoutExpired:
                    if sig == signal.SIGKILL:
                        raise Blocked("child_cleanup_failed")


def _probe(sock, deadline):
    # Each backend accepts only one connection. Probe a dedicated instance.
    with socket.socket(socket.AF_UNIX) as peer:
        peer.settimeout(_remaining(deadline))
        peer.connect(str(sock))
        peer.sendall(struct.pack("<III", 1, 1, 0))  # VHOST_USER_GET_FEATURES
        reply = bytearray()
        while len(reply) < 20:
            peer.settimeout(_remaining(deadline))
            block = peer.recv(20 - len(reply))
            if not block:
                raise Blocked("vhost_reply_missing")
            reply.extend(block)
        op, flags, size, features = struct.unpack("<IIIQ", reply)
        if (op, flags, size) != (1, 5, 8) or not features & (1 << 32):
            raise Blocked("vhost_bad_features")
        return features


def _guest_status(proc, args, deadline):
    # Discard everything except a fixed marker. Never relay a guest-controlled
    # stream to a terminal, public receipt or persistent log.
    with selectors.DefaultSelector() as selector:
        selector.register(proc.stdout, selectors.EVENT_READ)
        raw = bytearray()
        while selector.select(_remaining(deadline)):
            block = os.read(proc.stdout.fileno(), 4096)
            if not block:
                break
            raw.extend(block)
            if len(raw) > 65536:
                raise Blocked("guest_output_limit")
        if proc.wait(timeout=_remaining(deadline)) != 0:
            raise Blocked("qemu_failed")
    marker = f"BIOMOUNT_OK {args.job} {args.expect}".encode("ascii")
    if raw.splitlines().count(marker) != 1:
        raise Blocked("guest_completion_missing")


@contextmanager
def _termination_guard():
    # The CLI must unwind child process groups even on a supervisor's SIGTERM.
    if threading.current_thread() is not threading.main_thread():
        yield
        return

    def stop(signum, frame):
        raise Blocked("interrupted")

    previous = signal.signal(signal.SIGTERM, stop)
    try:
        yield
    finally:
        signal.signal(signal.SIGTERM, previous)


def _launch(args, kernel=None, root=None):
    deadline = time.monotonic() + args.timeout
    # Use a fresh, mode-0700 directory and a short path free of QEMU options.
    with _termination_guard(), tempfile.TemporaryDirectory(prefix="bm-", dir="/tmp") as tmp:
        sock = Path(tmp) / "bio.sock"
        with _child(_backend(args, sock), tmp) as daemon:
            while not sock.is_socket():
                if daemon.poll() is not None:
                    raise Blocked("backend_failed")
                time.sleep(min(.025, _remaining(deadline)))
            info = sock.lstat()
            if not stat.S_ISSOCK(info.st_mode) or info.st_uid != os.geteuid() or info.st_mode & 0o077:
                raise Blocked("unsafe_backend_socket")
            if args.action == "probe":
                result = {"status": "vhost_features_received", "features": _probe(sock, deadline)}
            else:
                with _child(_qemu(args, sock, kernel, root), tmp, fds=(kernel, root)) as proc:
                    _guest_status(proc, args, deadline)
                result = {"status": "guest_reported_success", "qemu_exit": 0}
            if daemon.wait(timeout=_remaining(deadline)) != 0:
                raise Blocked("backend_failed")
            return result


def _digest(text):
    if not re.fullmatch("[0-9a-f]{64}", text):
        raise argparse.ArgumentTypeError("expected a lowercase SHA-256 pin")
    return text


def _arguments(argv):
    parser = argparse.ArgumentParser(prog="bm sandbox", description=__doc__, allow_abbrev=False)
    commands = parser.add_subparsers(dest="action", required=True)
    for action, help_text in (("doctor", "inspect host prerequisites"), ("probe", "check vhost-user without a VM"),
                              ("plan", "verify inputs without starting processes"), ("run", "run one pinned guest job")):
        cmd = commands.add_parser(action, help=help_text, allow_abbrev=False)
        cmd.add_argument("--backend", type=Path, default=_BACKEND, help="absolute path to trusted mcpfs-virtiofs")
        if action != "probe":
            cmd.add_argument("--qemu", type=Path, default=Path("/usr/bin/qemu-system-x86_64"))
        if action != "doctor":
            cmd.add_argument("--snapshot", type=Path, required=True)
            cmd.add_argument("--expect", required=True, type=_digest, help="trusted snapshot ID")
            cmd.add_argument("--timeout", type=int, default=120, help="launch budget in seconds, 1 to 3600")
        if action in ("plan", "run"):
            for name in ("kernel", "rootfs"):
                cmd.add_argument("--" + name, type=Path, required=True)
                cmd.add_argument("--" + name + "-sha256", type=_digest, required=True)
            cmd.add_argument("--job", default="check", help="one task name built into the pinned root image")
    args = parser.parse_args(argv)
    if not 1 <= getattr(args, "timeout", 1) <= 3600:
        parser.error("timeout must be 1 to 3600 seconds")
    if not re.fullmatch("[a-z][a-z0-9_-]{0,47}", getattr(args, "job", "check")):
        parser.error("invalid guest task identifier")
    return args


def _execute(args, result):
    checks = result["checks"] = _checks(args)
    if args.action == "doctor":
        return {"status": "prerequisites_present" if all(checks.values()) else "blocked"}
    if not checks["linux_x86_64"] or (args.action != "plan" and not all(checks.values())):
        raise Blocked("missing_prerequisites")
    snap = Snapshot(args.snapshot, args.expect)
    snap.verify()
    result.update(snapshot_id=snap.id, contains_sample_data=snap.contains_sample_data)
    if args.action == "probe":
        return _launch(args)
    start = args.action == "run"
    with _image(args.kernel, "kernel", args.kernel_sha256, start) as kernel, \
            _image(args.rootfs, "rootfs", args.rootfs_sha256, start) as root:
        result.update(kernel_sha256=args.kernel_sha256, rootfs_sha256=args.rootfs_sha256,
                      job=args.job, timeout_s=args.timeout, profile="kvm-no-nic-snapshot-ro-v1")
        return _launch(args, kernel, root) if start else {"status": "inputs_verified_only"}


def command(argv):
    args = _arguments(argv)
    result = {"format": "biomount.sandbox.v1", "action": args.action, "attested": False}
    try:
        result.update(_execute(args, result))
    except Blocked as exc:
        result.update(status="blocked", reason=str(exc))
    except KeyboardInterrupt:
        result.update(status="blocked", reason="interrupted")
    except (subprocess.TimeoutExpired, TimeoutError, socket.timeout):
        result.update(status="blocked", reason="timeout")
    except (OSError, ValueError, TypeError, KeyError, OverflowError, RecursionError):
        result.update(status="blocked", reason="input_or_runtime_error")
    print(json.dumps(result, sort_keys=True))
    return 2 if result["status"] == "blocked" else 0
