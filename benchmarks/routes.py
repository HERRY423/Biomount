"""Read the same snapshot through four public interfaces."""

import base64
import json
import os
import platform
import queue
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path

from biomount.snapshots import safe_path

ROOT = Path(__file__).resolve().parents[1]


class Unavailable(Exception):
    """The host lacks the capability to run this route."""


READ_ERRORS = (OSError, ValueError, LookupError, RuntimeError, subprocess.SubprocessError)


class CLI:
    def __init__(self, snapshot):
        self.snapshot = snapshot
        self.command = [sys.executable, "-m", "biomount"]

    def run(self, args):
        proc = subprocess.run(self.command + args, cwd=ROOT, capture_output=True, timeout=60)
        if proc.returncode:
            raise RuntimeError(proc.stderr.decode("utf-8", "replace")[-1500:])
        return proc.stdout

    def list(self):
        return [item["uri"][len(self.snapshot.prefix):] for item in
                json.loads(self.run(["list", "--snapshot", str(self.snapshot.root)]))]

    def read(self, path):
        return self.run(["read", "--snapshot", str(self.snapshot.root), path])

    def close(self):
        pass


class MCP:
    def __init__(self, snapshot):
        self.snapshot, self.serial = snapshot, 0
        self.proc = subprocess.Popen([sys.executable, "-m", "biomount", "serve", "--snapshot", str(snapshot.root)],
                                     stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, cwd=ROOT)
        self.replies = queue.Queue()
        def receive():
            for line in self.proc.stdout:
                self.replies.put(line)
            self.replies.put(None)
        self.thread = threading.Thread(target=receive, daemon=True)
        self.thread.start()
        try:
            self.rpc("initialize", {"protocolVersion": "2025-11-25", "capabilities": {},
                                    "clientInfo": {"name": "biomount-benchmark", "version": "1"}})
            self.send({"jsonrpc": "2.0", "method": "notifications/initialized"})
        except BaseException:
            self.close()
            raise

    def send(self, msg):
        self.proc.stdin.write(json.dumps(msg).encode() + b"\n")
        self.proc.stdin.flush()

    def rpc(self, method, params):
        self.serial += 1
        self.send({"jsonrpc": "2.0", "id": self.serial, "method": method, "params": params})
        try:
            line = self.replies.get(timeout=25)
        except queue.Empty:
            raise RuntimeError(f"MCP timeout: {method}") from None
        if line is None:
            raise RuntimeError(f"MCP closed before responding to {method}")
        reply = json.loads(line)
        if reply.get("id") != self.serial or "result" not in reply:
            raise RuntimeError(f"MCP response error: {reply.get('error')}")
        return reply["result"]

    def list(self):
        return [r["uri"][len(self.snapshot.prefix):] for r in self.rpc("resources/list", {})["resources"]]

    def read(self, path):
        item = self.rpc("resources/read", {"uri": self.snapshot.prefix + path})["contents"][0]
        return item["text"].encode("utf-8") if "text" in item else base64.b64decode(item["blob"], validate=True)

    def close(self):
        self.proc.stdin.close()
        try:
            self.proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            self.proc.kill()
            self.proc.wait()
        self.thread.join(timeout=5)
        self.proc.stdout.close()


class Directory:
    def __init__(self, root):
        self.root = root.resolve()

    def list(self):
        return sorted(p.relative_to(self.root).as_posix() for p in self.root.rglob("*") if p.is_file())

    def read(self, path):
        return safe_path(self.root, path).read_bytes()

    def close(self):
        pass


def export(snapshot, root):
    root.mkdir()
    cli = CLI(snapshot)
    for name in cli.list():
        dest = safe_path(root, name)
        dest.parent.mkdir(exist_ok=True, parents=True)
        dest.write_bytes(cli.read(name))
    return Directory(root)


class Mount(Directory):
    def __init__(self, snapshot, work):
        if platform.system() != "Linux":
            raise Unavailable("mcpfs FUSE requires Linux; this runner is " + platform.system())
        binary = os.environ.get("MCPFS_FUSEFS") or shutil.which("mcpfs-fusefs") or str(
            ROOT / "third_party/mcpfs/target/release/mcpfs-fusefs")
        self.unmount = shutil.which("fusermount3") or shutil.which("fusermount")
        if not (os.access(binary, os.X_OK) and Path("/dev/fuse").exists() and self.unmount):
            raise Unavailable("requires executable mcpfs-fusefs, /dev/fuse and fusermount3")
        self.mount = work / "mount"
        self.mount.mkdir()
        self.log = (work / "fuse.log").open("w+b")
        self.proc = subprocess.Popen([binary, "mount", "stdio://", str(self.mount), "--", sys.executable,
                                      "-m", "biomount", "serve", "--snapshot", str(snapshot.root)],
                                     cwd=ROOT, stdout=self.log, stderr=subprocess.STDOUT)
        tree = self.mount / "resources" / "bio" / "snapshot" / snapshot.id
        try:
            for _ in range(100):
                if os.path.ismount(self.mount) and (tree / "manifest.json").is_file():
                    super().__init__(tree)
                    return
                if self.proc.poll() is not None:
                    break
                time.sleep(.1)
            self.log.seek(0)
            raise RuntimeError("mount not ready: " + self.log.read().decode("utf-8", "replace")[-1200:])
        except BaseException:
            self.close()
            raise

    def close(self):
        if os.path.ismount(self.mount):
            subprocess.run([self.unmount, "-u", str(self.mount)], check=True, capture_output=True, timeout=15)
        if self.proc.poll() is None:
            self.proc.terminate()
            try:
                self.proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                self.proc.kill()
                self.proc.wait()
        self.log.close()
