"""One-shot Linux fd transfer of a pinned v2 projection to the local mcpfs host."""

import argparse
import array
from contextlib import ExitStack
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import socket
import stat
import struct
import sys
import time

from .. import columnar, columnar_blocks
from ..projects import json_bytes


def _open(stack, directory, name):
    # Open only the three specified regular files in the same anchored directory.
    flags = os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK | os.O_CLOEXEC
    fd = os.open(name, flags, dir_fd=directory)
    stack.callback(os.close, fd)
    if not stat.S_ISREG(os.fstat(fd).st_mode):
        raise ValueError("backing requires regular files")
    return fd


def _projection(stack, root, expect):
    if not re.fullmatch(r"[0-9a-f]{64}", expect):
        raise ValueError("expected a lowercase SHA-256 projection ID")
    directory = os.open(root, os.O_RDONLY | os.O_NOFOLLOW | os.O_DIRECTORY | os.O_CLOEXEC)
    stack.callback(os.close, directory)
    names = set(os.listdir(directory))
    if len(names) != 3 or not {"manifest.json", "records.merkle"} <= names:
        raise ValueError("expected a v2 columnar projection")
    manifest = _open(stack, directory, "manifest.json")
    raw = os.pread(manifest, (1 << 20) + 1, 0)
    if len(raw) > 1 << 20:
        raise ValueError("oversized columnar manifest")
    obj = json.loads(raw)
    if (not isinstance(obj, dict) or raw != json_bytes(obj) or obj.get("format") != columnar.FORMAT
            or obj.pop("projection_id", None) != expect):
        raise ValueError("expected a pinned v2 manifest")
    # This is the exact preimage of execution.digest(obj). The receiver checks
    # it independently before it interprets any field supplied by this process.
    metadata = json.dumps(obj, sort_keys=True, ensure_ascii=False, separators=(",", ":"), allow_nan=False).encode()
    if len(metadata) > 65536 or sha256(metadata).hexdigest() != expect:
        raise ValueError("backing projection digest mismatch or oversized metadata")
    table, source = obj.get("table"), obj.get("source")
    filename = "records.parquet"
    if "profile" in obj or "extension" in obj or obj.get("dataset") == "opaque":
        filename = columnar._opaque_meta(obj)
    elif (not isinstance(table, dict) or not isinstance(source, dict)
            or not isinstance(source.get("release"), str) or not source["release"]
            or len(source["release"].encode()) > 1024 or not source["release"].isprintable()
            or obj.get("assembly") not in ("GRCh37", "GRCh38")
            or type(table.get("rows")) is not int or table["rows"] < 0
            or any(not isinstance(table.get(k), str) or not re.fullmatch(r"[0-9a-f]{64}", table[k])
                   for k in ("sha256", "merkle_root"))):
        raise ValueError("invalid backing metadata")
    if filename not in names:
        raise ValueError("expected a v2 columnar projection")
    data = _open(stack, directory, filename)
    proof = _open(stack, directory, "records.merkle")
    end = list(columnar_blocks._layout(table.get("bytes")))[-1]
    if os.fstat(data).st_size != table["bytes"] or os.fstat(proof).st_size != sum(end):
        raise ValueError("invalid backing file sizes")
    return metadata, array.array("i", [data, proof])


def serve(directory, path, expect, timeout):
    if sys.platform != "linux":
        raise ValueError("backing requires Linux SO_PEERCRED and SCM_RIGHTS")
    if not 1 <= timeout <= 3600:
        raise ValueError("backing timeout must be between 1 and 3600 seconds")
    if (not path.is_absolute() or path.parent.resolve(strict=True) != path.parent
            or path.name in ("", ".", "..") or len(os.fsencode(path)) >= 108):
        raise ValueError("use an absolute, short socket path in a private directory without symlinks")
    with ExitStack() as stack:
        parent = os.open(path.parent, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW | os.O_CLOEXEC)
        stack.callback(os.close, parent)
        info = os.fstat(parent)
        if info.st_uid != os.geteuid() or stat.S_IMODE(info.st_mode) != 0o700:
            raise ValueError("backing socket needs an owned 0700 directory")
        metadata, fds = _projection(stack, directory, expect)
        server = stack.enter_context(socket.socket(socket.AF_UNIX, socket.SOCK_SEQPACKET))
        # Never replace or remove an existing endpoint.
        server.bind(os.fsencode(path))
        bound = os.stat(path.name, dir_fd=parent, follow_symlinks=False)
        try:
            os.chmod(path.name, 0o600, dir_fd=parent, follow_symlinks=False)
            server.listen(1)
            deadline = time.monotonic() + timeout
            server.settimeout(timeout)
            conn, _ = server.accept()
            with conn:
                creds = conn.getsockopt(socket.SOL_SOCKET, socket.SO_PEERCRED, struct.calcsize("iII"))
                if struct.unpack("iII", creds)[1] != os.geteuid():
                    raise ValueError("backing peer UID mismatch")
                conn.settimeout(max(0, deadline - time.monotonic()))
                if conn.recv(65) != expect.encode("ascii"):
                    raise ValueError("backing pin mismatch")
                conn.settimeout(max(0, deadline - time.monotonic()))
                sent = conn.sendmsg([metadata], [(socket.SOL_SOCKET, socket.SCM_RIGHTS, fds)])
                if sent != len(metadata):
                    raise ValueError("short backing transfer")
        finally:
            try:
                current = os.stat(path.name, dir_fd=parent, follow_symlinks=False)
                if os.path.samestat(bound, current):
                    os.unlink(path.name, dir_fd=parent)
            except FileNotFoundError:
                pass


def command(argv):
    parser = argparse.ArgumentParser(prog="biomount backing", description=__doc__, allow_abbrev=False)
    parser.add_argument("directory", type=Path, help="v2 Parquet or opaque byte projection")
    parser.add_argument("--socket", required=True, type=Path, help="new socket in a private 0700 directory")
    parser.add_argument("--expect", required=True, help="independently trusted projection ID")
    parser.add_argument("--timeout", type=int, default=30, help="one-shot connection budget in seconds")
    args = parser.parse_args(argv)
    serve(args.directory, args.socket, args.expect, args.timeout)
    print(json.dumps({"projection_id": args.expect, "descriptors_sent": 2}))
    return 0
