"""Import reviewed public snapshots of drift. No project registry, URLs or network clients here."""

from contextlib import contextmanager
from contextvars import ContextVar
from datetime import date
import json
from pathlib import Path
import re
import tempfile

from . import advisory, attest, feed_signature, workflow
from .config import CONFIG
from .execution import digest
from .projects import json_bytes
from .recheck import _atomic, _safe_output
from .snapshots import safe_path
from .storage import locked

INDEX = "bio://drift/index.json"
PREFIX = "bio://drift/"
CATALOG = "biomount.drift-index.v1"
URI = re.compile(r"bio://drift/([a-z][a-z0-9-]{0,63})/(latest|[0-9]{4}-W[0-9]{2}|[0-9a-f]{64})\.json")
_pinned = ContextVar("pinned_advisory_catalog", default=None)


@contextmanager
def pin():
    token = _pinned.set(catalog())
    try:
        yield
    finally:
        _pinned.reset(token)


def _root():
    return safe_path(CONFIG.data_dir.resolve(), "drift")


def summary(feed):
    return {k: feed[k] for k in ("feed_id", "stream", "observed", "baseline", "current", "anchor_sha256")} | {
        "changes": len(feed["advisories"]),
        "unchanged": sum(row["value_sha256"] is not None for row in feed["coverage"]),
        "gaps": sum(row["value_sha256"] is None for row in feed["coverage"]),
    }


def publish(out, feed):
    out = Path(out).absolute()
    _safe_output(out.resolve())
    if out.exists() or out.is_symlink():
        raise ValueError("choose a new feed directory")
    out.parent.mkdir(mode=0o700, exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        staged = Path(tmp) / "public"
        staged.mkdir(mode=0o700)
        _atomic(staged / "feed.json", json_bytes(feed))
        advisory.verify(staged, feed["feed_id"])
        staged.rename(out)
    return summary(feed)


def _catalog(streams):
    return {"format": CATALOG, "streams": streams, "index_id": digest(streams)}


def catalog():
    if _pinned.get() is not None:
        return _pinned.get()
    path = safe_path(_root(), "index.json")
    if not path.exists():
        return _catalog({})
    data = json.loads(path.read_bytes())
    if not isinstance(data, dict) or not isinstance(data.get("streams"), dict) or data != _catalog(data["streams"]):
        raise ValueError("invalid local drift index")
    return data


def _week(entry):
    year, week, _ = date.fromisoformat(entry["observed"]).isocalendar()
    return f"{year:04d}-W{week:02d}"


def resolve(stream, revision="latest", index=None):
    history = (index or catalog())["streams"].get(workflow._step_id(stream), [])
    for entry in reversed(history):
        if revision in ("latest", entry["feed_id"], _week(entry)):
            return entry
    raise ValueError("unknown public stream or revision")


def load(stream, revision="latest", expected=None):
    entry = resolve(stream, revision)
    ident = entry["feed_id"]
    if not advisory.SHA.fullmatch(ident) or (expected is not None and expected != ident):
        raise ValueError("drift feed differs from the expected head")
    path = safe_path(_root(), ident + ".json")
    if not path.is_file() or path.stat().st_size > advisory.LIMIT:
        raise ValueError("missing or oversized drift feed")
    feed = advisory.decode(path.read_bytes(), ident)
    if feed["stream"] != stream or not summary(feed).items() <= entry.items():
        raise ValueError("feed does not match the local drift index")
    return feed


def _verified(source, expected, sigstore_bundle, trusted_root):
    feed = advisory.verify(Path(source).resolve(), expected)
    if sigstore_bundle is not None or trusted_root is not None:
        trust = feed_signature.verify(feed, sigstore_bundle, trusted_root)
        if not trust or "sigstore" not in trust:
            raise ValueError("missing Sigstore verification result")
        return feed, trust
    return feed, None


def verify(source, expected=None, *, sigstore_bundle=None, trusted_root=None):
    feed, trust = _verified(source, expected, sigstore_bundle, trusted_root)
    return {**summary(feed), "trust": trust} if trust else summary(feed)


def install(
    source, stream, *, expected=None, identity=None, allowed_signers=None, receipt=None, timestamp=None, tsa_ca=None,
    sigstore_bundle=None, trusted_root=None,
):
    if _pinned.get() is not None:
        raise ValueError("cannot import from a pinned session")
    source = Path(source).resolve()
    if any(arg is not None for arg in (identity, allowed_signers, receipt, timestamp, tsa_ca)):
        if sigstore_bundle is not None or trusted_root is not None:
            raise ValueError("choose either OpenSSH or Sigstore verification")
        info = attest.verify(source, identity, allowed_signers, receipt, expected, timestamp, tsa_ca)
        if info["kind"] != "drift-feed":
            raise ValueError("expected a signed drift feed")
        expected = info["id"]
        trust = {"receipt_sha256": info["receipt_sha256"]}
        feed = advisory.verify(source, expected)
    else:
        if expected is None and sigstore_bundle is None and trusted_root is None:
            raise ValueError("supply an independent --expect digest or a trusted signature")
        feed, trust = _verified(source, expected, sigstore_bundle, trusted_root)
        expected = feed["feed_id"]
        trust = trust or {"pinned": True}
    if stream != feed["stream"]:
        raise ValueError("unexpected public stream")
    root = _root()
    if root == source or source in root.parents:
        raise ValueError("keep the public feed separate from the local registry")
    _safe_output(root)
    with locked(safe_path(root, "import.lock")):
        streams = catalog()["streams"]
        history = streams.setdefault(stream, [])
        if history:
            head = load(stream)
            if head["feed_id"] == expected:
                if "sigstore" in trust and trust["sigstore"] != history[-1]["trust"].get("sigstore"):
                    history[-1]["trust"].update(trust)
                    _atomic(safe_path(root, "index.json"), json_bytes(_catalog(streams)))
                return history[-1]
            if feed["observed"] <= head["observed"]:
                raise ValueError("refusing a rollback or conflicting observation date")
            if feed["anchor_sha256"] != head["anchor_sha256"]:
                raise ValueError("changed public baseline requires a new stream")
        path = safe_path(root, expected + ".json")
        if path.exists():
            if path.read_bytes() != json_bytes(feed):
                raise ValueError("damaged local drift object")
        else:
            _atomic(path, json_bytes(feed))
        history.append({**summary(feed), "trust": trust})
        _atomic(safe_path(root, "index.json"), json_bytes(_catalog(streams)))
        return history[-1]


def resources():
    streams = catalog()["streams"]
    if not streams:
        return []
    rows = [{"uri": INDEX, "name": "Local public drift index", "mimeType": "application/json"}]
    for name, history in sorted(streams.items()):
        for rev in ["latest", *sorted({_week(e) for e in history}), *(e["feed_id"] for e in history)]:
            rows.append(
                {
                    "uri": f"{PREFIX}{name}/{rev}.json",
                    "name": f"Public evidence drift {name} {rev}",
                    "mimeType": "application/json",
                }
            )
    return rows


def read(uri):
    if uri == INDEX:
        return catalog()
    if match := URI.fullmatch(uri):
        return load(*match.groups())
    raise ValueError("invalid public drift URI")


def token(uri):
    index = catalog()
    if uri == INDEX:
        return index["index_id"]
    if match := URI.fullmatch(uri):
        return resolve(*match.groups(), index=index)["feed_id"]
    raise ValueError("invalid public drift URI")
