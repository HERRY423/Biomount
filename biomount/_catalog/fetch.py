"""HTTP access with a persistent cache and deadline-aware background completion.

mcpfs defaults to 5 s for reads and calls. Several public bioinformatics APIs
(Ensembl VEP, gnomAD GraphQL) routinely need longer. Every upstream request
therefore runs on an upstream-specific worker pool:

* the caller waits until its per-call deadline (``BIOMOUNT_DEADLINE``, default 4 s);
* if the request has not finished, the call fails with :class:`Pending`, but the
  request keeps running in the background and stores its result in the cache;
* re-running the same command a few seconds later is answered from the cache.

Identical concurrent requests share a single in-flight future.
"""

from __future__ import annotations

import hashlib
import json
import re
import sqlite3
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import OrderedDict
from concurrent.futures import CancelledError, Future, ThreadPoolExecutor
from contextvars import ContextVar
from concurrent.futures import TimeoutError as FutureTimeout
from dataclasses import dataclass, field, replace
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable

from . import __version__, ledger, policy
from .config import CONFIG, call_context as _ctx, runtime_resource, submit_runtime
from .sources import NCBI_HOST, PUBLIC_POST_FIELDS, allowed_query, ensembl_release, entrez_info, public_url
from .upstreams import UPSTREAMS

USER_AGENT = f"biomount/{__version__} (+https://github.com/openai/mcpfs; MCP bio database mount)"
PENDING_MARK = "BIOMOUNT_PENDING"
MCP_HTTP_VERSIONS = ("2025-11-25", "2025-06-18", "2025-03-26")


@dataclass(frozen=True)
class Secret:
    value: str = field(repr=False)


def _secret_forms(values):
    forms = set()
    for value in filter(None, values):
        if value.lower().startswith(("bearer ", "basic ")):
            forms.add(value.split(" ", 1)[1])
        forms.update((value, json.dumps(value, ensure_ascii=True)[1:-1]))
        for encoded in (urllib.parse.quote(value, safe=""), urllib.parse.quote_plus(value)):
            forms.update((encoded, re.sub(r"%[0-9A-F]{2}", lambda m: m[0].lower(), encoded)))
    forms.discard("")
    return forms


def _private_url_values(url):
    p = urllib.parse.urlsplit(url)
    return [p.username, p.password, p.fragment, *(v for k, v in urllib.parse.parse_qsl(p.query)
                                                if k not in allowed_query(url))]


def redact_credentials(text: str, values=()) -> str:
    for form in sorted(_secret_forms((CONFIG.ncbi_api_key, CONFIG.contact_email, *values)), key=len, reverse=True):
        text = text.replace(form, "[redacted]")
    return text


class UpstreamError(Exception):
    """An upstream service answered with an error or could not be reached."""


class NotFound(UpstreamError):
    """The upstream service reported that the requested record does not exist."""


class LocalMiss(UpstreamError):
    """Coverage gap in the local knowledge base, independent of biology."""

    def __init__(self, message="No local evidence covers this request.", *, coverage=None):
        self.coverage = coverage
        super().__init__("BIOMOUNT_LOCAL_MISS: " + message)


class Pending(Exception):
    """Upstream work is still running; the result will be cached for the next call."""

    def __init__(self, sources: list[str]):
        self.sources = sources
        self.retry_after_s = UPSTREAMS.retry_after(sources)
        super().__init__(
            f"{PENDING_MARK}: upstream still answering ({', '.join(sources)}). "
            "The request continues in the background and its result will be cached; "
            f"retry_after_s={self.retry_after_s}. Re-run the same command (or use scripts/bioretry)."
        )


# --------------------------------------------------------------------------- cache


class Cache:
    def __init__(self, path):
        path.parent.mkdir(parents=True, exist_ok=True)
        self._lock = threading.Lock()
        self._failures = OrderedDict()
        self._db = sqlite3.connect(str(path), check_same_thread=False, timeout=10)
        self._db.execute("PRAGMA journal_mode=WAL")
        self._db.execute("PRAGMA secure_delete=ON")
        self._db.execute(
            "CREATE TABLE IF NOT EXISTS http (key TEXT PRIMARY KEY, url TEXT, "
            "fetched REAL, body BLOB)"
        )
        self._db.execute("CREATE TABLE IF NOT EXISTS http_versions (key TEXT PRIMARY KEY, versions TEXT NOT NULL)")
        self._db.commit()
        self._redact_old_urls()

    def close(self):
        with self._lock:
            self._db.close()

    def _redact_old_urls(self) -> None:
        # Upgrade existing databases once. Unrecognised parameters have no public default.
        if self._db.execute("PRAGMA user_version").fetchone()[0] >= 1:
            return
        with self._db:
            self._db.execute("BEGIN IMMEDIATE")
            if self._db.execute("PRAGMA user_version").fetchone()[0] >= 1:
                return
            for key, url, body in self._db.execute("SELECT key, url, body FROM http"):
                private = _private_url_values(url) + [CONFIG.ncbi_api_key, CONFIG.contact_email]
                if any(v.encode() in body for v in _secret_forms(private)):
                    self._db.execute("DELETE FROM http WHERE key = ?", (key,))
                    continue
                safe = redact_credentials(public_url(url), private)
                if safe != url:
                    self._db.execute("UPDATE http SET url = ? WHERE key = ?", (safe, key))
            self._db.execute("PRAGMA user_version=1")
        self._db.execute("PRAGMA wal_checkpoint(TRUNCATE)")

    def get(self, key: str, ttl: float):
        with self._lock:
            row = self._db.execute(
                "SELECT fetched, body, versions FROM http LEFT JOIN http_versions USING (key) WHERE key = ?", (key,)
            ).fetchone()
        if row and time.time() - row[0] <= ttl:
            return row[0], row[1], json.loads(row[2]) if row[2] else {}
        return None

    def put(self, key: str, url: str, body: bytes, versions=None) -> float:
        now = time.time()
        with self._lock, self._db:
            self._db.execute(
                "INSERT OR REPLACE INTO http VALUES (?, ?, ?, ?)", (key, public_url(url), now, body)
            )
            if versions:
                self._db.execute("INSERT OR REPLACE INTO http_versions VALUES (?, ?)", (key, json.dumps(versions)))
            else:
                self._db.execute("DELETE FROM http_versions WHERE key = ?", (key,))
        return now

    def stats(self) -> dict:
        with self._lock:
            n, size = self._db.execute(
                "SELECT COUNT(*), COALESCE(SUM(LENGTH(body)), 0) FROM http"
            ).fetchone()
        return {"entries": n, "bytes": size}

    def remember_failure(self, key, exc):
        # A mounted caller may already have received PENDING. Keep the terminal
        # outcome long enough for its next retry without persisting error bodies.
        with self._lock:
            self._failures[key] = (time.monotonic() + 65, type(exc), str(exc))
            self._failures.move_to_end(key)
            if len(self._failures) > 256:
                self._failures.popitem(last=False)

    def check_failure(self, key):
        with self._lock:
            entry = self._failures.get(key)
            if entry:
                expires, error_type, message = entry
                if time.monotonic() < expires:
                    raise error_type(message)
                del self._failures[key]


# Explicit test/legacy overrides. Normal connections are scoped and path-bound.
_cache = _private_cache = None


def cache() -> Cache:
    private = CONFIG.restricted
    override = _private_cache if private else _cache
    if override is not None:
        return override
    root = CONFIG.cache_dir.resolve()
    directory = root / "private" if private else root

    def connect():
        if private:
            directory.mkdir(parents=True, exist_ok=True, mode=0o700)
            directory.chmod(0o700)
        return Cache(directory / "http-cache.sqlite")

    return runtime_resource(("http", private), directory, connect, close=Cache.close)


# --------------------------------------------------------------------- call context


# Request-local cancellation interrupts waiters, never a shared cached download.
request_cancelled = ContextVar("biomount_request_cancelled", default=None)


@dataclass
class CallContext:
    """Deadline and provenance for one tool call or resource read."""

    deadline: float | None  # monotonic; None = wait indefinitely (CLI / warm-up)
    sources: list[dict] = field(default_factory=list)
    capture: Callable[[str, bytes], None] | None = None
    data_versions: dict = field(default_factory=dict)

    tool: str = "resource"
    datasets: dict | None = None
    dataset_root: Path | None = None
    dataset_lock: threading.Lock = field(default_factory=threading.Lock, repr=False)
    source_lock: threading.Lock = field(default_factory=threading.Lock, repr=False)

    def wait(self, future):
        flag = request_cancelled.get()
        if flag is None:
            return future.result(timeout=self.remaining())
        while not flag.is_set():
            left = self.remaining()
            if left == 0:
                return future.result(timeout=0)
            try:
                return future.result(timeout=min(.05, left) if left is not None else .05)
            except FutureTimeout:
                if future.done():
                    return future.result()
        raise CancelledError()

    def remaining(self) -> float | None:
        if self.deadline is None:
            return None
        return max(0.0, self.deadline - time.monotonic())

    def provenance(self) -> dict:
        kinds = {s.get("backend", "local" if s.get("method") == "LOCAL" else "remote") for s in self.sources}
        return {
            "backend": next(iter(kinds)) if len(kinds) == 1 else ("mixed" if kinds else None),
            "server": f"biomount {__version__}",
            "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "sources": self.sources,
            "data_versions": dict(self.data_versions),
        }


def current() -> CallContext:
    ctx = _ctx.get()
    if ctx is None:
        ctx = CallContext(deadline=None)
        _ctx.set(ctx)
    return ctx


def start_call(deadline_s: float | None, capture=None, *, tool="resource") -> CallContext:
    ctx = CallContext(deadline=None if deadline_s is None else time.monotonic() + deadline_s, capture=capture, tool=tool)
    _ctx.set(ctx)
    return ctx


# ---------------------------------------------------------------------- requests

_inflight: dict[tuple, Future] = {}
_inflight_lock = threading.Lock()
_rate_lock = threading.Lock()
_last_ncbi = [0.0]


@dataclass
class Request:
    url: str = field(repr=False)
    source: str  # human-readable source name, e.g. "Ensembl REST"
    body: bytes | None = field(default=None, repr=False)
    headers: dict = field(default_factory=dict, repr=False)
    ttl: float | None = None  # seconds; None = CONFIG.cache_ttl_s
    parse: str = "json"  # json | text
    secrets: dict[str, Secret] = field(default_factory=dict, repr=False)
    secret_headers: dict[str, Secret] = field(default_factory=dict, repr=False)
    version: str | None = None  # release-dependent cache partition (e.g. ClinVar counts)

    # Old extension adapters default to free text until explicitly classified.
    input_class: str = "S3"
    audit_inputs: tuple = field(default=(), repr=False)
    allow_redirects: bool = True

    def __post_init__(self):
        if self.input_class not in policy.CLASSES:
            raise ValueError("unknown egress input class")
        parts = urllib.parse.urlsplit(self.url)
        if (self.secrets or self.secret_headers) and (parts.scheme != "https" or parts.username is not None):
            raise ValueError("secret injection requires an HTTPS origin without userinfo")
        public_headers = {"accept", "content-type"}
        if (self.source == "Biomount Radar" and self.input_class == "S2" and set(self.headers) == {"Range"}
                and re.fullmatch(r"bytes=[0-9]{1,12}-[0-9]{1,12}", self.headers.get("Range", ""))):
            public_headers.add("range")
        if self.source == "Inciteful" and all(v in MCP_HTTP_VERSIONS
                                             for k, v in self.headers.items() if k.lower() == "mcp-protocol-version"):
            public_headers.add("mcp-protocol-version")
        if any(k.lower() not in public_headers for k in self.headers):
            raise ValueError("use secret_headers for private HTTP headers")
        if any(not isinstance(v, Secret) for v in (*self.secrets.values(), *self.secret_headers.values())):
            raise TypeError("request credentials must be Secret values")

    def _credentials(self):
        # A request template can be reused. Resolve ambient credentials under
        # the sending runtime, never carry another caller's key on the object.
        parts = urllib.parse.urlsplit(self.url)
        if parts.scheme == "https" and parts.netloc == NCBI_HOST and not self.source.startswith("bulk:"):
            auth = {"api_key": CONFIG.ncbi_api_key, "email": CONFIG.contact_email}
            return {**{k: Secret(v) for k, v in auth.items() if v}, **self.secrets}
        return self.secrets

    def private_values(self):
        secrets = self._credentials()
        return [s.value for s in (*secrets.values(), *self.secret_headers.values())] + _private_url_values(self.url)

    def wire_url(self):
        secrets = self._credentials()
        if not secrets:
            return self.url
        parts = urllib.parse.urlsplit(self.url)
        pairs = [(k, v) for k, v in urllib.parse.parse_qsl(parts.query, keep_blank_values=True)
                 if k not in secrets]
        pairs.extend((name, secret.value) for name, secret in secrets.items())
        return parts._replace(query=urllib.parse.urlencode(pairs)).geturl()

    @property
    def recorded_url(self):
        url = public_url(self.url)
        if self.input_class in ("S1", "S2", "S3"):
            parts = urllib.parse.urlsplit(url)
            url = parts._replace(path="", query="", fragment="").geturl()
        return redact_credentials(url, self.private_values())

    def check_response(self, body):
        if any(v.encode() in body for v in _secret_forms([*self.private_values(), CONFIG.ncbi_api_key, CONFIG.contact_email])):
            raise UpstreamError(f"{self.source}: response contains private request data and cannot be archived")

    @property
    def key(self) -> str:
        h = hashlib.sha256()
        # Include every scientific parameter, even those excluded from public metadata.
        # Transport credentials are injected later and do not affect these public databases' responses.
        h.update(self.url.encode())
        h.update(b"\0")
        h.update(self.body or b"")
        h.update(b"\0")
        h.update(self.parse.encode())
        if self.version is not None:
            h.update(b"\0release\0" + self.version.encode())
        if self.headers:
            h.update(b"\0headers\0" + json.dumps(self.http_headers(public=True), sort_keys=True).encode())
        scoped = {k: v.value for k, v in self.secrets.items()
                  if not (urllib.parse.urlsplit(self.url).netloc == NCBI_HOST and k in ("api_key", "email"))}
        if scoped or self.secret_headers:
            # New authenticated providers may return different evidence for different credentials.
            h.update(b"\0scope\0" + json.dumps([scoped, {k.lower(): v.value for k, v in self.secret_headers.items()}],
                                                sort_keys=True).encode())
        return h.hexdigest()

    def provenance(self, fetched: float, cached: bool, body: bytes) -> dict:
        source = {
            "name": self.source,
            "url": self.recorded_url,
            "method": "POST" if self.body is not None else "GET",
            "retrieved_at": datetime.fromtimestamp(fetched, timezone.utc).isoformat(timespec="seconds"),
            "from_cache": cached,
            "response_sha256": hashlib.sha256(body).hexdigest(),
        }
        source["headers"] = self.http_headers(public=True)
        secrets = self._credentials()
        if secrets or self.secret_headers:
            source["credential_names"] = sorted(set(secrets) | set(self.secret_headers))
        source["input_class"] = self.input_class
        source["backend"] = "local" if policy.local_host(urllib.parse.urlsplit(self.url).hostname) else "remote"
        if self.input_class in ("S1", "S2", "S3"):
            source["payload_mac"] = ledger.request_mac(self)
        elif self.body is not None:
            # Only the protocols used by the registered POST adapters publish their request bodies.
            fields = PUBLIC_POST_FIELDS.get(self.source)
            source["request_sha256"] = hashlib.sha256(self.body).hexdigest()
            if fields:
                payload = json.loads(self.body)
                if isinstance(payload, dict) and payload.keys() <= fields:
                    source["body"] = redact_credentials(self.body.decode("utf-8"), self.private_values())
        if self.version is not None:
            source["release"] = self.version
        return source

    def http_headers(self, public=False) -> dict:
        headers = {"user-agent": USER_AGENT, "accept": "application/json"}
        headers.update({key.lower(): value for key, value in self.headers.items()})
        if self.body is not None:
            headers.setdefault("content-type", "application/json")
        if public:
            return {k: redact_credentials(v, self.private_values()) for k, v in headers.items()
                    if k in {"accept", "content-type", "mcp-protocol-version"}}
        return headers


def _throttle(url: str) -> None:
    # NCBI E-utilities: 3 requests/s without an API key, 10/s with one.
    if urllib.parse.urlsplit(url).hostname != NCBI_HOST:
        return
    interval = 0.11 if CONFIG.ncbi_api_key else 0.35
    with _rate_lock:
        wait = _last_ncbi[0] + interval - time.monotonic()
        if wait > 0:
            time.sleep(wait)
        _last_ncbi[0] = time.monotonic()


@dataclass
class HttpResponse:
    body: bytes
    versions: dict


def _open_request(req, wire):
    class Redirect(urllib.request.HTTPRedirectHandler):
        def redirect_request(self, original, fp, code, msg, headers, newurl):
            redirected = super().redirect_request(original, fp, code, msg, headers, newurl)
            if redirected is not None:
                target = replace(req, url=redirected.full_url, body=redirected.data, secrets={}, secret_headers={})
                different_origin = urllib.parse.urlsplit(req.url)[:2] != urllib.parse.urlsplit(newurl)[:2]
                policy.check(target, sending=True, redirected=not req.allow_redirects or CONFIG.restricted or
                             (different_origin and bool(req._credentials() or req.secret_headers)))
            return redirected

    handlers = [Redirect()]
    if CONFIG.restricted and policy.local_host(urllib.parse.urlsplit(req.url).hostname):
        handlers.append(urllib.request.ProxyHandler({}))
    return urllib.request.build_opener(*handlers).open(wire, timeout=CONFIG.http_timeout_s)


def open_stream(req):
    policy.check(req, sending=True)
    wire = urllib.request.Request(req.wire_url(), data=req.body, headers=req.http_headers())
    for name, secret in req.secret_headers.items():
        wire.add_unredirected_header(name, secret.value)
    return _open_request(req, wire)


def _http(req: Request) -> HttpResponse:
    last: Exception | None = None
    for attempt in range(3):
        _throttle(req.url)
        try:
            with open_stream(req) as resp:
                versions = {}
                if urllib.parse.urlsplit(req.url).hostname == "rest.uniprot.org":
                    release = resp.headers.get("X-UniProt-Release", "")
                    if re.fullmatch(r"\d{4}_\d{2}", release):
                        versions["uniprot_release"] = release
                return HttpResponse(resp.read(), versions)
        except urllib.error.HTTPError as exc:
            detail = redact_credentials(exc.read().decode("utf-8", "replace"), req.private_values())[:500]
            missing_ensembl_id = exc.code == 400 and req.source == "Ensembl REST" and "not found" in detail.lower()
            if exc.code == 404 or missing_ensembl_id:
                raise NotFound(f"{req.source}: HTTP {exc.code}: {detail.strip()}") from None
            if exc.code in (429, 500, 502, 503, 504) and attempt < 2:
                retry = exc.headers.get("Retry-After")
                time.sleep(min(float(retry), 5.0) if retry and retry.isdigit() else 1.0 + attempt)
                last = exc
                continue
            raise UpstreamError(f"{req.source}: HTTP {exc.code}: {detail.strip()}") from None
        except (urllib.error.URLError, TimeoutError, ConnectionError) as exc:
            last = exc
            if attempt < 2:
                time.sleep(1.0 + attempt)
                continue
    raise UpstreamError(f"{req.source}: {redact_credentials(str(last), req.private_values())}")


def _run(req: Request, work_key):
    local, _, key = work_key
    try:
        response = _http(req)
        body, versions = (response.body, response.versions) if isinstance(response, HttpResponse) else (response, {})
        req.check_response(body)
        if req.parse == "json":
            data = _decode(req, body)
            if req.source == "gnomAD GraphQL" and isinstance(data, dict) and data.get("errors"):
                messages = [e.get("message", "") for e in data["errors"]]
                missing = r"(?:variant|gene)(?: [\w.-]+)? not found(?: in selected subset)?\.?"
                if not all(re.fullmatch(missing, msg.strip(), re.I) for msg in messages):
                    raise UpstreamError("gnomAD: " + redact_credentials("; ".join(messages), req.private_values()))
        fetched = local.put(key, req.recorded_url, body, versions)
        return fetched, body, versions
    except UpstreamError as exc:
        local.remember_failure(key, exc)
        raise
    finally:
        with _inflight_lock:
            _inflight.pop(work_key, None)


def _decode(req: Request, body: bytes):
    if req.parse == "text":
        return body.decode("utf-8", "replace")
    try:
        return json.loads(body)
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise UpstreamError(f"{req.source}: invalid JSON ({exc})") from None


def submit(req: Request) -> Future | tuple:
    """Return the cached timestamp, raw response and versions, or an in-flight future."""
    policy.check(req)
    ttl = CONFIG.cache_ttl_s if req.ttl is None else req.ttl
    local, key = cache(), req.key
    hit = local.get(key, ttl)
    if hit is not None:
        return hit
    work_key = (local, policy.current(), key)
    with _inflight_lock:
        fut = _inflight.get(work_key)
        if fut is None:
            local.check_failure(key)
            # A worker may have populated the cache between our first read and this lock.
            hit = local.get(key, ttl)
            if hit is not None:
                return hit
            fut = UPSTREAMS.submit(req.source, _run, req, work_key)
            _inflight[work_key] = fut
        else:
            return fut

    def forget_cancelled(done):
        if done.cancelled():
            with _inflight_lock:
                if _inflight.get(work_key) is done:
                    del _inflight[work_key]

    fut.add_done_callback(forget_cancelled)
    return fut


def _fetch_many(reqs: list[Request]) -> list:
    """Fetch several requests in parallel within the current call's deadline."""
    ctx = current()
    flag = request_cancelled.get()
    if flag is not None and flag.is_set():
        raise CancelledError()
    handles = [submit(r) for r in reqs]
    results, pending = [], []
    for req, h in zip(reqs, handles):
        if isinstance(h, Future):
            try:
                fetched, body, versions = ctx.wait(h)
                cached = False
            except FutureTimeout:
                pending.append(req.source)
                results.append(None)
                continue
        else:
            (fetched, body, versions), cached = h, True
            req.check_response(body)
        source = req.provenance(fetched, cached, body)
        if versions:
            source["data_versions"] = versions
            for key, value in versions.items():
                # Preserve evidence of mixed releases across multiple projections.
                previous = ctx.data_versions.get(key)
                if previous is None or previous == value:
                    ctx.data_versions[key] = value
                else:
                    ctx.data_versions[key] = sorted(set(previous if isinstance(previous, list) else [previous]) | {value})
        if ctx.capture is not None:
            ctx.capture(source["response_sha256"], body)
        ctx.sources.append(source)
        results.append(_decode(req, body))
    if pending:
        raise Pending(sorted(set(pending)))
    return results


def _release_probe(req):
    parts = urllib.parse.urlsplit(req.url)
    if req.source in ("Ensembl REST", "Ensembl VEP"):
        for base in (CONFIG.ensembl_url, CONFIG.ensembl_grch37_url):
            if req.url.startswith(base + "/") and req.url != base + "/info/data":
                return "ensembl_release", Request(base + "/info/data", "Ensembl REST", input_class="S0", ttl=86400,
                                                   headers={"Content-Type": "application/json"})
    if parts.hostname == NCBI_HOST and not parts.path.endswith("/einfo.fcgi"):
        db = urllib.parse.parse_qs(parts.query).get("db", [None])[0]
        if db in ("clinvar", "pubmed"):
            return db + "_last_update", Request(ncbi("einfo.fcgi", db=db, retmode="json"),
                                                 f"NCBI {db}", input_class="S0", ttl=86400)
    return None


def _observed_release(key, req):
    try:
        data, = _fetch_many([req])
    except UpstreamError:
        return None
    if key == "ensembl_release":
        return ensembl_release(data)
    return entrez_info(data).get("lastupdate")


def fetch_many(reqs: list[Request]) -> list:
    # Validate the entire batch before a release probe, cache access or submission.
    for req in reqs:
        policy.check(req)
    ctx = current()
    resolved = []
    for req in reqs:
        probe = _release_probe(req)
        if probe is not None:
            key, metadata_req = probe
            if key not in ctx.data_versions:
                ctx.data_versions[key] = _observed_release(key, metadata_req)
            stamp = ctx.data_versions[key]
            if stamp is None:
                # Keep unstamped data out of known releases' partitions.
                req = replace(req, ttl=min(86400, CONFIG.cache_ttl_s if req.ttl is None else req.ttl))
            else:
                req = replace(req, version=str(stamp))
        resolved.append(req)
    return _fetch_many(resolved)


def fetch(req: Request):
    return fetch_many([req])[0]


def try_fetch(req: Request, default=None):
    """Like fetch() but maps NotFound to ``default`` (Pending still propagates)."""
    try:
        return fetch(req)
    except NotFound:
        return default


def parallel(*fns):
    """Run zero-argument callables concurrently inside the current call context.

    Each callable sees the same deadline/provenance. Exceptions other than Pending
    are returned in place of the result; if any callable is Pending, Pending is raised
    after all others finished (so their results are cached).
    """
    ctx = current()
    workers = CONFIG.workers
    pool = runtime_resource("tasks", workers,
                            lambda: ThreadPoolExecutor(max_workers=workers, thread_name_prefix="biomount-task"),
                            close=lambda p: p.shutdown(wait=False))
    futs = [submit_runtime(pool, fn) for fn in fns]
    out, pending = [], []
    for f in futs:
        try:
            out.append(ctx.wait(f))
        except CancelledError:
            raise
        except Pending as exc:
            pending += exc.sources
            out.append(None)
        except FutureTimeout:
            pending.append("resource aggregation")
            out.append(None)
        except Exception as exc:  # noqa: BLE001 - surfaced to caller as a value
            out.append(exc)
    if pending:
        raise Pending(sorted(set(pending)))
    return out


# ------------------------------------------------------------------- URL helpers


def q(base: str, **params) -> str:
    params = {k: v for k, v in params.items() if v is not None and v != ""}
    return f"{base}?{urllib.parse.urlencode(params, doseq=True)}" if params else base


def ncbi(endpoint: str, **params) -> str:
    params.setdefault("tool", "biomount")
    return q(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/{endpoint}", **params)


def path_quote(s: str) -> str:
    return urllib.parse.quote(s, safe="")
