"""Authenticated local RPC for offline tools, resources and verified page reads."""

from __future__ import annotations

import argparse
import base64
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing, contextmanager, ExitStack
from contextvars import copy_context
from dataclasses import replace
from hashlib import sha256
import hmac
import json
import os
from pathlib import Path
import secrets
import socket
import stat
import struct
import sys
from threading import BoundedSemaphore, Event, Lock, get_ident
from time import monotonic

from . import policy, server
from .config import current_config, runtime
from .resources import DYNAMIC_GENE

REQUEST = 1 << 20
REPLY = 16 << 20
MAX_CALLS = 1024
WINDOWS = os.name == "nt"
METHODS = {"initialize", "ping", "tools/list", "tools/call", "resources/list",
           "resources/templates/list", "resources/read", "skills/list"}


def _bytes(obj):
    return json.dumps(obj, ensure_ascii=False, allow_nan=False, separators=(",", ":")).encode()


def _load(data):
    from .claims import _unique

    def invalid(_):
        raise ValueError("non-finite number")

    return json.loads(data.decode("utf-8"), object_pairs_hook=_unique, parse_constant=invalid)


def _windows_private(path, *, create=None):
    """Create an owner-only session entry or verify the stored owner and ACL."""
    import ctypes as c
    from ctypes import wintypes as w

    security = c.WinDLL("advapi32", use_last_error=True)
    kernel = c.WinDLL("kernel32", use_last_error=True)

    def check(result):
        if not result:
            raise c.WinError(c.get_last_error())

    token, used = w.HANDLE(), w.DWORD()
    # TOKEN_USER starts with a SID pointer. A Windows SID is at most 68 bytes.
    user = c.create_string_buffer(256)
    check(security.OpenProcessToken(w.HANDLE(-1), 8, c.byref(token)))  # TOKEN_QUERY
    try:
        check(security.GetTokenInformation(token, 1, user, c.sizeof(user), c.byref(used)))
    finally:
        kernel.CloseHandle(token)
    sid = w.LPVOID.from_buffer(user)
    descriptor = c.create_string_buffer(1024)
    name = w.LPCWSTR(str(path))
    if create:
        class Attributes(c.Structure):
            _fields_ = [("size", w.DWORD), ("descriptor", w.LPVOID), ("inherit", w.BOOL)]

        acl = c.create_string_buffer(128)
        check(security.InitializeAcl(acl, c.sizeof(acl), 2))
        # Elevated processes may default to the Administrators group as file owner.
        # Set the token user at creation for the directory AND each child file.
        inherit_flags = 3 if create == "directory" else 0
        check(security.AddAccessAllowedAceEx(acl, 2, inherit_flags, 0x1F01FF, sid))
        check(security.InitializeSecurityDescriptor(descriptor, 1))
        check(security.SetSecurityDescriptorOwner(descriptor, sid, False))
        check(security.SetSecurityDescriptorDacl(descriptor, True, acl, False))
        check(security.SetSecurityDescriptorControl(descriptor, 0x1000, 0x1000))  # SE_DACL_PROTECTED
        attrs = Attributes(c.sizeof(Attributes), c.addressof(descriptor), False)
        if create == "directory":
            check(kernel.CreateDirectoryW(name, c.byref(attrs)))
            return
        if create != "file":
            raise ValueError("unsupported session entry")
        import msvcrt
        # GENERIC_WRITE, FILE_SHARE_READ, CREATE_NEW, FILE_ATTRIBUTE_NORMAL.
        kernel.CreateFileW.restype = w.HANDLE
        handle = kernel.CreateFileW(name, 0x40000000, 1, c.byref(attrs), 1, 0x80, None)
        check(handle != w.HANDLE(-1).value)
        try:
            return msvcrt.open_osfhandle(handle, os.O_WRONLY | os.O_BINARY)
        except BaseException:
            kernel.CloseHandle(w.HANDLE(handle))
            raise
    # Verify the effective stored grants before publishing or reading a token.
    check(security.GetFileSecurityW(name, 5, descriptor, c.sizeof(descriptor), c.byref(used)))
    present, defaulted, acl, owner = w.BOOL(), w.BOOL(), w.LPVOID(), w.LPVOID()
    check(security.GetSecurityDescriptorOwner(descriptor, c.byref(owner), c.byref(defaulted)))
    if not owner or not security.EqualSid(owner, sid):
        raise PermissionError(f"unexpected session owner for {path.name}")
    check(security.GetSecurityDescriptorDacl(descriptor, c.byref(present), c.byref(acl), c.byref(defaulted)))
    if not present or not acl:
        raise PermissionError("missing session ACL")
    count = struct.unpack_from("<H", c.string_at(acl, 8), 4)[0]
    for index in range(count):
        ace = w.LPVOID()
        check(security.GetAce(acl, index, c.byref(ace)))
        kind, _, length = struct.unpack("<BBH", c.string_at(ace, 4))
        trustee = w.LPVOID(ace.value + 8)
        if (kind != 0 or length < 16 or
                not (security.EqualSid(trustee, sid) or security.IsWellKnownSid(trustee, 22))):  # LocalSystem
            raise PermissionError("unexpected session ACL")


def _protect(directory):
    if WINDOWS:
        _windows_private(directory, create="directory")
    else:
        directory.mkdir(mode=0o700)


def _new_file(path, *, buffering=-1):
    if WINDOWS:
        fd = _windows_private(path, create="file")
        return os.fdopen(fd, "wb", buffering=buffering)
    return path.open("xb", buffering=buffering)


def _private(path, directory=False):
    info = path.lstat()
    if not (stat.S_ISDIR(info.st_mode) if directory else stat.S_ISREG(info.st_mode) and info.st_nlink == 1):
        raise PermissionError("unexpected session entry")
    if WINDOWS:
        if info.st_file_attributes & stat.FILE_ATTRIBUTE_REPARSE_POINT:
            raise PermissionError("unexpected session link")
        _windows_private(path)
    elif (info.st_uid != os.geteuid() or stat.S_IMODE(info.st_mode) != (0o700 if directory else 0o600)):
        raise PermissionError("owner-only session required")


def _peer(conn):
    if WINDOWS:
        return
    if sys.platform == "darwin":
        import ctypes
        uid, gid = ctypes.c_uint(), ctypes.c_uint()
        if ctypes.CDLL(None).getpeereid(conn.fileno(), ctypes.byref(uid), ctypes.byref(gid)):
            raise PermissionError("cannot identify local peer")
        owner = uid.value
    elif hasattr(socket, "SO_PEERCRED"):
        _, owner, _ = struct.unpack("iII", conn.getsockopt(socket.SOL_SOCKET, socket.SO_PEERCRED, 12))
    else:
        raise PermissionError("peer credential checking unavailable")
    if owner != os.geteuid():
        raise PermissionError("wrong local peer")


def _mac(key, message):
    return hmac.digest(key, message, "sha256")


def _address(root, key):
    if WINDOWS:
        return "\\\\.\\pipe\\biomount-" + _mac(key, b"address").hex()
    return str(root / "rpc.sock")


def _connect(address):
    if WINDOWS:
        from multiprocessing.connection import Client
        return Client(address, family="AF_PIPE")
    conn = socket.socket(socket.AF_UNIX, socket.SOCK_STREAM)
    try:
        conn.settimeout(5)
        conn.connect(address)
        _peer(conn)
        return conn
    except BaseException:
        conn.close()
        raise


def _send(conn, data):
    if WINDOWS:
        if len(data) <= 1024:
            conn.send_bytes(data)
            return
        # Larger writes may stall on a client that never drains the pipe.
        import ctypes
        from threading import Timer
        cancel = ctypes.windll.kernel32.CancelIoEx
        timer = Timer(5, cancel, (ctypes.c_void_p(conn.fileno()), None))
        timer.start()
        try:
            conn.send_bytes(data)
        finally:
            timer.cancel()
            timer.join()
    else:
        conn.sendall(struct.pack("!I", len(data)) + data)


def _receive(conn, limit, timeout=5):
    if WINDOWS:
        if not conn.poll(timeout):
            raise TimeoutError("pipe read timed out")
        return conn.recv_bytes(maxlength=limit)  # Never unpickle client data.
    deadline = monotonic() + timeout

    def exact(n):
        buf = bytearray()
        while len(buf) < n:
            remaining = deadline - monotonic()
            if remaining <= 0:
                raise TimeoutError("local read deadline exceeded")
            conn.settimeout(remaining)
            chunk = conn.recv(n - len(buf))
            if not chunk:
                raise EOFError("short local frame")
            buf.extend(chunk)
        return bytes(buf)

    n, = struct.unpack("!I", exact(4))
    if n > limit:
        raise ValueError("local frame too large")
    return exact(n)


@contextmanager
def channel(directory):
    """Authenticate once for a bounded series of local calls from one thread."""
    root = Path(directory).absolute()
    _private(root, True)
    _private(root / "token")
    with (root / "token").open("rb") as f:
        key = f.read(33)
    if len(key) != 32:
        raise ValueError("invalid credential")
    with closing(_connect(_address(root.resolve(), key))) as conn:
        challenge = _receive(conn, 32)
        if challenge == b"busy":
            raise BlockingIOError("daemon busy, request not accepted")
        if len(challenge) != 32:
            raise PermissionError("invalid challenge")
        nonce = secrets.token_bytes(32)
        _send(conn, nonce + _mac(key, b"client" + challenge + nonce))
        if not hmac.compare_digest(_receive(conn, 32), _mac(key, b"server" + challenge + nonce)):
            raise PermissionError("invalid server proof")
        owner = os.getpid(), get_ident()
        remaining = MAX_CALLS

        def call(method, params=None):
            nonlocal remaining
            if not remaining or owner != (os.getpid(), get_ident()):
                raise RuntimeError("expired channel or wrong owner")
            payload = _bytes({"method": method, "params": {} if params is None else params})
            if len(payload) > REQUEST:
                raise ValueError("oversized request")
            # Never replay a call after a short frame, timeout or interrupted read.
            left, remaining = remaining - 1, 0
            if not WINDOWS:
                conn.settimeout(5)
            _send(conn, payload)
            reply = _load(_receive(conn, REPLY, timeout=130))
            if "error" in reply:
                remaining = left
                raise ValueError(reply["error"])
            result = reply["result"]
            remaining = 0 if method == "shutdown" else left
            return result

        try:
            yield call
        finally:
            remaining = 0


def request(directory, method, params=None):
    """One authenticated request. A busy response means the server did no work."""
    with channel(directory) as call:
        return call(method, params)


class _Pages:
    def __init__(self, stack, directory, expect):
        from . import columnar, columnar_blocks
        from .snapshots import safe_path
        root = Path(directory).resolve()
        if not safe_path(root, "manifest.json").is_file():
            raise ValueError("expected a regular projection manifest")
        manifest = columnar._manifest(root, expect, allow_opaque=True)
        filename = "records." + manifest.get("extension", "parquet")
        for name in (filename, "records.merkle"):
            if not safe_path(root, name).is_file():
                raise ValueError("expected regular projection files")
        if not expect or manifest["format"] != columnar.FORMAT:
            raise ValueError("expected a pinned v2 table")
        self.ident = expect
        self.size = manifest["table"]["bytes"]
        data, proof = (stack.enter_context(safe_path(root, name).open("rb", buffering=0))
                       for name in (filename, "records.merkle"))
        self.reader = stack.enter_context(columnar_blocks.VerifiedFile(data, proof, manifest["table"]))
        stack.callback(self.reader.reset)  # Only after the worker pool has drained.

    def read(self, params):
        if set(params) != {"offset", "length"}:
            raise ValueError("invalid page range")
        start = params["offset"]
        data = self.reader.read_at(start, params["length"])
        return {"projection_id": self.ident, "offset": start, "bytes": self.size,
                "sha256": sha256(data).hexdigest(), "base64": base64.b64encode(data).decode("ascii")}


class _Service:
    def __init__(self, root, stack, project, snapshot, pages):
        self.project, self.snapshot, self.pages = project, snapshot, pages
        self.key = secrets.token_bytes(32)
        self.address = _address(root, self.key)
        self.stop = Event()
        self.lock = Lock()
        self.seq = 0
        self.genes = OrderedDict()
        stack.callback(self.genes.clear)
        self.loading = {}
        self.cache_lock = Lock()
        self.wake = Lock()
        self.audit = stack.enter_context(_new_file(root / "audit.ndjson", buffering=0))
        if WINDOWS:
            _private(root / "audit.ndjson")
        else:
            os.fchmod(self.audit.fileno(), 0o600)

    def _rpc(self, method, params):
        # Only a successful, bounded unscoped gene resource has a reusable TTL.
        # Never memoize tool calls, private project policy, or Merkle verification.
        uri = params.get("uri")
        cacheable = (method == "resources/read" and self.project is None and self.snapshot is None
                     and len(params) == 1 and isinstance(uri, str) and DYNAMIC_GENE.fullmatch(uri))
        if not cacheable:
            return server.handle(method, params, [None], project=self.project, snapshot=self.snapshot, dynamic=True), False
        # One loader per URI in this session. Never hold the cache lock during
        # I/O. Waiters check expiry again and retry on a failed or uncached read.
        while True:
            with self.cache_lock:
                prior = self.genes.pop(uri, None)
                if prior:
                    expires, value = prior
                    remaining = int((expires - monotonic()) * 1000)
                    if remaining > 0:
                        self.genes[uri] = prior
                        return {**value, "ttlMs": remaining}, True
                pending = self.loading.get(uri)
                if pending is None:
                    self.loading[uri] = Event()
                    break
            pending.wait()
        try:
            value = server.handle(method, params, [None], project=None, snapshot=None, dynamic=True)
            ttl = value.get("ttlMs")
            if not value.get("isError") and type(ttl) is int and ttl > 0:
                value = {**value, "ttlMs": min(ttl, 5000)}
                if len(_bytes(value)) <= 32768:
                    expires = monotonic() + value["ttlMs"] / 1000
                    with self.cache_lock:
                        self.genes[uri] = expires, value
                        if len(self.genes) > 128:
                            self.genes.popitem(last=False)
            return value, False
        finally:
            with self.cache_lock:
                self.loading.pop(uri).set()

    def handle(self, payload):
        method = "invalid"
        hit = False
        try:
            req = _load(payload)
            if not isinstance(req, dict) or set(req) != {"method", "params"} or not isinstance(req["params"], dict):
                raise ValueError()
            name, params = req["method"], req["params"]
            if name in METHODS:
                method = name
                value, hit = self._rpc(method, params)
            elif name == "pages/read" and self.pages:
                method = name
                value = self.pages.read(params)
            elif name == "shutdown" and not params:
                method, value = name, {}
            else:
                raise ValueError()
            data = _bytes({"result": value})
            if len(data) > REPLY:
                raise ValueError()
            status = "error" if value.get("isError") else "ok"
        except (ValueError, OSError, TypeError, KeyError, OverflowError, RecursionError, server.RpcError):
            status = "error"
            data = _bytes({"error": "invalid request, unavailable resource or failed verification"})
        # The log records RPC outcomes. It cannot attest to delivery or to which
        # bytes a process used. Do not add RPC calls to a VFS coverage journal.
        # Hash potentially large replies before taking the audit ordering lock.
        input_hash, output_hash = sha256(payload).hexdigest(), sha256(data).hexdigest()
        with self.lock:
            self.seq += 1
            row = _bytes(dict(seq=self.seq, method=method, status=status, cache_hit=hit,
                              input_sha256=input_hash, output_sha256=output_hash)) + b"\n"
            if self.audit.write(row) != len(row):
                raise OSError("short audit write")
        return data, method == "shutdown"

    def respond(self, challenge, proof):
        if len(proof) != 64 or not hmac.compare_digest(
                proof[32:], _mac(self.key, b"client" + challenge + proof[:32])):
            return b"denied"
        return _mac(self.key, b"server" + challenge + proof[:32])

    def short(self, payload):
        # This is only a scheduling hint. handle still checks, executes and
        # audits the original bytes, including duplicate-key and size checks.
        if len(payload) > 4096:
            return False
        try:
            req = _load(payload)
            method, params = req["method"], req["params"]
            if method in ("ping", "shutdown"):
                return True
            if method == "pages/read":
                length = params.get("length")
                return type(length) is int and 0 <= length <= 65536
            if self.project is None and self.snapshot is None:
                if method == "tools/call":
                    return params.get("name") == "gene_lookup"
                if method == "resources/read":
                    return bool(DYNAMIC_GENE.fullmatch(params.get("uri", "")))
        except (ValueError, TypeError, AttributeError, KeyError, OverflowError, RecursionError):
            pass
        return False

    def dispatch(self, conn, gate):
        try:
            with closing(conn):
                _peer(conn)
                if not WINDOWS:
                    conn.settimeout(5)
                challenge = secrets.token_bytes(32)
                _send(conn, challenge)
                proof = _receive(conn, 64)
                response = self.respond(challenge, proof)
                _send(conn, response)
                if response == b"denied":
                    return
                for _ in range(MAX_CALLS):
                    payload = _receive(conn, REQUEST)
                    if self.stop.is_set():
                        return
                    reply, shutdown = self.handle(payload)
                    if not WINDOWS:
                        conn.settimeout(5)
                    _send(conn, reply)
                    if not shutdown:
                        continue
                    with self.wake:
                        if not self.stop.is_set():
                            self.stop.set()
                            if WINDOWS:
                                with closing(_connect(self.address)):
                                    pass  # Wake the blocking named-pipe accept.
                    return
        except (ValueError, OSError, EOFError):
            pass
        finally:
            gate.release()


def _cleanup(path, identity):
    try:
        info = path.lstat()
        if (info.st_dev, info.st_ino) == identity:
            path.unlink()
    except FileNotFoundError:
        pass


def _owned(stack, path):
    info = path.lstat()
    stack.callback(_cleanup, path, (info.st_dev, info.st_ino))


def _multiplex(svc, listener, workers, clients):
    """Serve short, local requests without a socket thread per connection."""
    import asyncio

    async def main():
        loop = asyncio.get_running_loop()
        listener.setblocking(False)
        active, reading = set(), set()
        owner = asyncio.current_task()

        async def frame(conn, limit):
            async def exact(size):
                data = bytearray()
                while len(data) < size:
                    chunk = await loop.sock_recv(conn, size - len(data))
                    if not chunk:
                        raise EOFError("short local frame")
                    data.extend(chunk)
                return bytes(data)

            size, = struct.unpack("!I", await exact(4))
            if size > limit:
                raise ValueError("local frame too large")
            return await exact(size)

        async def send(conn, data):
            await asyncio.wait_for(loop.sock_sendall(conn, struct.pack("!I", len(data)) + data), 5)

        async def receive(conn, limit):
            if svc.stop.is_set():
                raise EOFError("session closed")
            reading.add(conn)
            try:
                return await asyncio.wait_for(frame(conn, limit), 5)
            finally:
                reading.remove(conn)

        async def session(conn):
            try:
                with closing(conn):
                    _peer(conn)
                    challenge = secrets.token_bytes(32)
                    await send(conn, challenge)
                    proof = await receive(conn, 64)
                    response = svc.respond(challenge, proof)
                    await send(conn, response)
                    if response == b"denied":
                        return
                    for _ in range(MAX_CALLS):
                        if svc.stop.is_set():
                            return
                        payload = await receive(conn, REQUEST)
                        if svc.stop.is_set():
                            return
                        if svc.short(payload):
                            reply, shutdown = svc.handle(payload)
                        else:
                            reply, shutdown = await loop.run_in_executor(
                                workers, copy_context().run, svc.handle, payload)
                        await send(conn, reply)
                        if shutdown:
                            if not svc.stop.is_set():
                                svc.stop.set()
                                owner.cancel()  # Wake the outstanding accept exactly once.
                            return
                        await asyncio.sleep(0)  # Fairness even with pipelined requests.
            except (ValueError, OSError, EOFError, asyncio.TimeoutError):
                pass
            finally:
                active.discard(asyncio.current_task())

        while not svc.stop.is_set():
            try:
                conn, _ = await loop.sock_accept(listener)
            except asyncio.CancelledError:
                if not svc.stop.is_set():
                    raise
                break
            if len(active) < clients and not svc.stop.is_set():
                active.add(asyncio.create_task(session(conn)))
            else:
                with closing(conn):
                    try:
                        _send(conn, b"busy")
                    except OSError:
                        pass
        # Drop incomplete frames. Finish already accepted calls and replies.
        for conn in reading:
            try:
                conn.shutdown(socket.SHUT_RD)
            except OSError:
                pass
        await asyncio.gather(*active, return_exceptions=True)

    asyncio.run(main())



def serve(directory, *, multiplex=False, clients=8, projection=None, expect=None, project=None, snapshot=None, workspace=None):
    """Create a fresh session. Credentials never travel in argv, environment or requests."""
    from .local import pin_sources
    from .projects import Project
    from .snapshots import Snapshot
    from .workspace import Workspace

    if multiplex and WINDOWS:
        raise ValueError("--multiplex requires Unix stream sockets")
    if not 1 <= clients <= 64 or (projection is None) != (expect is None):
        raise ValueError("use 1–64 clients and pair --projection with --expect")
    config = current_config()
    if not any((project, snapshot, workspace)):
        project, snapshot = config.project, config.snapshot
    if sum(bool(item) for item in (project, snapshot, workspace)) > 1:
        raise ValueError("select one project, snapshot or workspace")
    root = Path(directory).absolute()
    with ExitStack() as stack:
        stack.enter_context(runtime(replace(config, mode="offline")))
        project = Project.load(project) if project else None
        snapshot = Snapshot(snapshot) if snapshot else Workspace(workspace) if workspace else None
        stack.enter_context(policy.mount("offline", project))
        server._check_dynamic(snapshot, project)
        if snapshot is None:
            stack.enter_context(pin_sources(("GRCh37", "GRCh38")))
        pages = _Pages(stack, projection, expect) if projection is not None else None
        _protect(root)
        _private(root, True)
        root = root.resolve()
        svc = _Service(root, stack, project, snapshot, pages)
        if WINDOWS:
            from multiprocessing.connection import Listener
            listener = stack.enter_context(Listener(svc.address, family="AF_PIPE"))
        else:
            listener = stack.enter_context(socket.socket(socket.AF_UNIX, socket.SOCK_STREAM))
            listener.bind(svc.address)
            _owned(stack, Path(svc.address))
            os.chmod(svc.address, 0o600)
            listener.listen(clients)
            listener.settimeout(0.25)
        token = root / "token"
        with _new_file(token) as f:
            _owned(stack, token)
            if WINDOWS:
                _private(token)
            else:
                os.fchmod(f.fileno(), 0o600)
            f.write(svc.key)
        print("Offline Biomount session ready", flush=True)
        gate = BoundedSemaphore(clients)
        with ThreadPoolExecutor(max_workers=clients, thread_name_prefix="biomountd") as workers:
            if multiplex:
                return _multiplex(svc, listener, workers, clients)
            while WINDOWS or not svc.stop.is_set():
                try:
                    accepted = listener.accept()
                except socket.timeout:
                    continue
                conn = accepted if WINDOWS else accepted[0]
                if svc.stop.is_set():
                    conn.close()
                    break
                if gate.acquire(blocking=False):
                    workers.submit(copy_context().run, svc.dispatch, conn, gate)
                else:
                    with closing(conn):
                        try:
                            _send(conn, b"busy")
                        except OSError:
                            pass


def main(argv=None):
    parser = argparse.ArgumentParser(prog="biomountd", description=__doc__, allow_abbrev=False)
    cmds = parser.add_subparsers(dest="action", required=True)
    run = cmds.add_parser("serve", allow_abbrev=False)
    run.add_argument("directory", type=Path, help="new private session directory")
    run.add_argument("--multiplex", action="store_true", help="share Unix socket polling for short local reads")
    run.add_argument("--clients", type=int, default=8)
    scope = run.add_mutually_exclusive_group()
    for key in ("project", "workspace", "snapshot"):
        scope.add_argument("--" + key, type=Path)
    run.add_argument("--projection", type=Path)
    run.add_argument("--expect")
    call = cmds.add_parser("request", allow_abbrev=False)
    call.add_argument("directory", type=Path)
    call.add_argument("method", help="MCP method, pages/read or shutdown")
    call.add_argument("params", nargs="?", default="{}", help="JSON object or - for stdin")
    args = vars(parser.parse_args(argv))
    try:
        if args.pop("action") == "serve":
            import signal
            previous = signal.signal(signal.SIGTERM, signal.default_int_handler)
            try:
                serve(**args)
            finally:
                signal.signal(signal.SIGTERM, previous)
        else:
            data = args.pop("params")
            raw = sys.stdin.buffer.read(REQUEST + 1) if data == "-" else data.encode()
            if len(raw) > REQUEST:
                raise ValueError("oversized request")
            params = _load(raw)
            print(json.dumps(request(params=params, **args), ensure_ascii=True, allow_nan=False))
    except KeyboardInterrupt:
        return 130
    except (EOFError, OSError, TypeError, ValueError, RecursionError) as exc:
        print(f"biomountd: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
