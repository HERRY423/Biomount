"""HTTP access with a persistent cache and deadline-aware background completion.

mcpfs gives every MCP request a hard 5 s budget. Several public bioinformatics APIs
(Ensembl VEP, gnomAD GraphQL) routinely need longer. Every upstream request
therefore runs on a shared thread pool:

* the caller waits until its per-call deadline (``BIOMOUNT_DEADLINE``, default 4 s);
* if the request has not finished, the call fails with :class:`Pending`, but the
  request keeps running in the background and stores its result in the cache;
* re-running the same command a few seconds later is answered from the cache.

Identical concurrent requests share a single in-flight future.
"""

from __future__ import annotations

import hashlib
import json
import sqlite3
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import Future, ThreadPoolExecutor
from concurrent.futures import TimeoutError as FutureTimeout
from contextvars import ContextVar
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Callable

from . import __version__
from .config import CONFIG

USER_AGENT = f"biomount/{__version__} (+https://github.com/openai/mcpfs; MCP bio database mount)"
PENDING_MARK = "BIOMOUNT_PENDING"


def public_url(url: str) -> str:
    """Remove NCBI credentials and contact details from recorded URLs."""
    parts = urllib.parse.urlsplit(url)
    pairs = urllib.parse.parse_qsl(parts.query, keep_blank_values=True)
    safe = [(key, value) for key, value in pairs if key.lower() not in {"api_key", "email"}]
    if len(safe) == len(pairs) and parts.username is None:
        return url
    netloc = parts.netloc.rsplit("@", 1)[-1]
    return parts._replace(netloc=netloc, query=urllib.parse.urlencode(safe)).geturl()


def redact_credentials(text: str) -> str:
    for value in (CONFIG.ncbi_api_key, CONFIG.contact_email):
        if value:
            for form in {value, urllib.parse.quote(value, safe=""), urllib.parse.quote_plus(value)}:
                text = text.replace(form, "[redacted]")
    return text


class UpstreamError(Exception):
    """An upstream service answered with an error or could not be reached."""


class NotFound(UpstreamError):
    """The upstream service reported that the requested record does not exist."""


class Pending(Exception):
    """Upstream work is still running; the result will be cached for the next call."""

    def __init__(self, sources: list[str]):
        self.sources = sources
        super().__init__(
            f"{PENDING_MARK}: upstream still answering ({', '.join(sources)}). "
            "The request continues in the background and its result will be cached; "
            "re-run the same command in a few seconds (or use scripts/bioretry)."
        )


# --------------------------------------------------------------------------- cache


class Cache:
    def __init__(self, path):
        path.parent.mkdir(parents=True, exist_ok=True)
        self._lock = threading.Lock()
        self._db = sqlite3.connect(str(path), check_same_thread=False, timeout=10)
        self._db.execute("PRAGMA journal_mode=WAL")
        self._db.execute("PRAGMA secure_delete=ON")
        self._db.execute(
            "CREATE TABLE IF NOT EXISTS http (key TEXT PRIMARY KEY, url TEXT, "
            "fetched REAL, body BLOB)"
        )
        self._db.commit()
        self._redact_old_urls()

    def _redact_old_urls(self) -> None:
        with self._db:
            old = self._db.execute(
                "SELECT key, url FROM http WHERE lower(url) LIKE '%api_key=%' "
                "OR lower(url) LIKE '%email=%' OR url LIKE '%@%'"
            ).fetchall()
            updates = []
            for key, url in old:
                safe = public_url(url)
                if safe != url:
                    updates.append((safe, key))
            self._db.executemany("UPDATE http SET url = ? WHERE key = ?", updates)
        if updates:
            self._db.execute("PRAGMA wal_checkpoint(TRUNCATE)")

    def get(self, key: str, ttl: float):
        with self._lock:
            row = self._db.execute(
                "SELECT fetched, body FROM http WHERE key = ?", (key,)
            ).fetchone()
        if row and time.time() - row[0] <= ttl:
            return row[0], row[1]
        return None

    def put(self, key: str, url: str, body: bytes) -> float:
        now = time.time()
        with self._lock:
            self._db.execute(
                "INSERT OR REPLACE INTO http VALUES (?, ?, ?, ?)", (key, public_url(url), now, body)
            )
            self._db.commit()
        return now

    def stats(self) -> dict:
        with self._lock:
            n, size = self._db.execute(
                "SELECT COUNT(*), COALESCE(SUM(LENGTH(body)), 0) FROM http"
            ).fetchone()
        return {"entries": n, "bytes": size}


_cache: Cache | None = None
_cache_lock = threading.Lock()


def cache() -> Cache:
    global _cache
    with _cache_lock:
        if _cache is None:
            _cache = Cache(CONFIG.cache_dir / "http-cache.sqlite")
        return _cache


# --------------------------------------------------------------------- call context


@dataclass
class CallContext:
    """Deadline and provenance for one tool call or resource read."""

    deadline: float | None  # monotonic; None = wait indefinitely (CLI / warm-up)
    sources: list[dict] = field(default_factory=list)
    capture: Callable[[str, bytes], None] | None = None

    def remaining(self) -> float | None:
        if self.deadline is None:
            return None
        return max(0.0, self.deadline - time.monotonic())

    def provenance(self) -> dict:
        return {
            "server": f"biomount {__version__}",
            "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "sources": self.sources,
        }


_ctx: ContextVar[CallContext | None] = ContextVar("biomount_ctx", default=None)


def current() -> CallContext:
    ctx = _ctx.get()
    if ctx is None:
        ctx = CallContext(deadline=None)
        _ctx.set(ctx)
    return ctx


def start_call(deadline_s: float | None, capture=None) -> CallContext:
    ctx = CallContext(deadline=None if deadline_s is None else time.monotonic() + deadline_s, capture=capture)
    _ctx.set(ctx)
    return ctx


# ---------------------------------------------------------------------- requests

_pool = ThreadPoolExecutor(max_workers=CONFIG.workers, thread_name_prefix="biomount-http")
_inflight: dict[str, Future] = {}
_inflight_lock = threading.Lock()
_rate_lock = threading.Lock()
_last_ncbi = [0.0]


@dataclass
class Request:
    url: str
    source: str  # human-readable source name, e.g. "Ensembl REST"
    body: bytes | None = None
    headers: dict = field(default_factory=dict)
    ttl: float | None = None  # seconds; None = CONFIG.cache_ttl_s
    parse: str = "json"  # json | text

    @property
    def key(self) -> str:
        h = hashlib.sha256()
        h.update(public_url(self.url).encode())
        h.update(b"\0")
        h.update(self.body or b"")
        h.update(b"\0")
        h.update(self.parse.encode())
        return h.hexdigest()

    def provenance(self, fetched: float, cached: bool, body: bytes) -> dict:
        source = {
            "name": self.source,
            "url": public_url(self.url),
            "method": "POST" if self.body is not None else "GET",
            "retrieved_at": datetime.fromtimestamp(fetched, timezone.utc).isoformat(timespec="seconds"),
            "from_cache": cached,
            "response_sha256": hashlib.sha256(body).hexdigest(),
        }
        source["headers"] = {key: value for key, value in self.http_headers().items()
                             if key in {"accept", "content-type"}}
        if self.body is not None:
            source["body"] = redact_credentials(self.body.decode("utf-8"))
        return source

    def http_headers(self) -> dict:
        headers = {"user-agent": USER_AGENT, "accept": "application/json"}
        headers.update({key.lower(): value for key, value in self.headers.items()})
        if self.body is not None:
            headers.setdefault("content-type", "application/json")
        return headers


def _throttle(url: str) -> None:
    # NCBI E-utilities: 3 requests/s without an API key, 10/s with one.
    if "eutils.ncbi.nlm.nih.gov" not in url:
        return
    interval = 0.11 if CONFIG.ncbi_api_key else 0.35
    with _rate_lock:
        wait = _last_ncbi[0] + interval - time.monotonic()
        if wait > 0:
            time.sleep(wait)
        _last_ncbi[0] = time.monotonic()


def _http(req: Request) -> bytes:
    headers = req.http_headers()
    last: Exception | None = None
    for attempt in range(3):
        _throttle(req.url)
        r = urllib.request.Request(req.url, data=req.body, headers=headers)
        try:
            with urllib.request.urlopen(r, timeout=CONFIG.http_timeout_s) as resp:
                return resp.read()
        except urllib.error.HTTPError as exc:
            detail = redact_credentials(exc.read().decode("utf-8", "replace"))[:500]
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
    raise UpstreamError(f"{req.source}: {redact_credentials(str(last))}")


def _run(req: Request):
    try:
        body = _http(req)
        fetched = cache().put(req.key, req.url, body)
        return fetched, body
    finally:
        with _inflight_lock:
            _inflight.pop(req.key, None)


def _decode(req: Request, body: bytes):
    if req.parse == "text":
        return body.decode("utf-8", "replace")
    try:
        return json.loads(body)
    except json.JSONDecodeError as exc:
        raise UpstreamError(f"{req.source}: invalid JSON ({exc})") from None


def submit(req: Request) -> Future | tuple:
    """Return the cached (fetched, body) tuple, or an in-flight future."""
    ttl = CONFIG.cache_ttl_s if req.ttl is None else req.ttl
    hit = cache().get(req.key, ttl)
    if hit is not None:
        return hit
    with _inflight_lock:
        fut = _inflight.get(req.key)
        if fut is None:
            fut = _pool.submit(_run, req)
            _inflight[req.key] = fut
    return fut


def fetch_many(reqs: list[Request]) -> list:
    """Fetch several requests in parallel within the current call's deadline."""
    ctx = current()
    handles = [submit(r) for r in reqs]
    results, pending = [], []
    for req, h in zip(reqs, handles):
        if isinstance(h, Future):
            try:
                fetched, body = h.result(timeout=ctx.remaining())
                cached = False
            except FutureTimeout:
                pending.append(req.source)
                results.append(None)
                continue
        else:
            (fetched, body), cached = h, True
        source = req.provenance(fetched, cached, body)
        if ctx.capture is not None:
            ctx.capture(source["response_sha256"], body)
        ctx.sources.append(source)
        results.append(_decode(req, body))
    if pending:
        raise Pending(sorted(set(pending)))
    return results


def fetch(req: Request):
    return fetch_many([req])[0]


def try_fetch(req: Request, default=None):
    """Like fetch() but maps NotFound to ``default`` (Pending still propagates)."""
    try:
        return fetch(req)
    except NotFound:
        return default


_task_pool = ThreadPoolExecutor(max_workers=CONFIG.workers, thread_name_prefix="biomount-task")


def parallel(*fns):
    """Run zero-argument callables concurrently inside the current call context.

    Each callable sees the same deadline/provenance. Exceptions other than Pending
    are returned in place of the result; if any callable is Pending, Pending is raised
    after all others finished (so their results are cached).
    """
    import contextvars

    ctx = current()

    def runner(fn):
        _ctx.set(ctx)
        return fn()

    futs = [_task_pool.submit(contextvars.copy_context().run, runner, fn) for fn in fns]
    out, pending = [], []
    for f in futs:
        try:
            out.append(f.result())
        except Pending as exc:
            pending += exc.sources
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
    if CONFIG.contact_email:
        params.setdefault("email", CONFIG.contact_email)
    if CONFIG.ncbi_api_key:
        params.setdefault("api_key", CONFIG.ncbi_api_key)
    return q(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/{endpoint}", **params)


def path_quote(s: str) -> str:
    return urllib.parse.quote(s, safe="")
