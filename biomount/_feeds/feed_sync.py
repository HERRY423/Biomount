"""Install signed weekly observatory ZIPs into a local, append-only release store."""

from datetime import date, datetime, timezone
import hashlib
from http.client import HTTPException
import json
from pathlib import Path
import re
import stat
import struct
import tempfile
import zipfile

from . import feed_signature, fetch, observatory, policy
from .advisory import SHA
from .config import CONFIG
from .projects import json_bytes
from .recheck import _atomic, _safe_output
from .snapshots import safe_path
from .storage import locked

MAX_PACK = 1536 << 20
MAX_FILES = 8192
MAX_HISTORY = 8192
MAX_ROLLING = 64
INDEX_LIMIT = 16 << 10
ASSETS = "https://github.com/HERRY423/Biomount/releases/download/observatory-"
ASSET = re.compile(re.escape(ASSETS) + r"([0-9]{4}-[0-9]{2}-[0-9]{2})/(observatory\.zip|rolling\.json)")
SIGNATURE = "manifest.sigstore.json"


def rolling_bytes(releases):
    """Canonical shared publisher/reader contract. Never accept paths or URLs from an index."""
    if not isinstance(releases, list) or not 1 <= len(releases) <= MAX_ROLLING:
        raise ValueError("expected 1 to 64 releases in the rolling index")
    seen = set()
    previous = None
    for entry in releases:
        if (not isinstance(entry, dict) or set(entry) != {"observed", "release_id"}
                or not isinstance(entry["release_id"], str) or not SHA.fullmatch(entry["release_id"])
                or entry["release_id"] in seen):
            raise ValueError("invalid or duplicate rolling index release")
        seen.add(entry["release_id"])
        observatory._date(entry["observed"])
        day = date.fromisoformat(entry["observed"])
        if previous and not 0 < (day - previous).days <= 7:
            raise ValueError("missing weekly observation or out-of-order rolling index")
        previous = day
    return json_bytes({"releases": releases})


def _download(url, archive, limit=None):
    if limit is None:
        limit = MAX_PACK
    fetch.start_call(None, tool="data feed sync")
    req = fetch.Request(url, "Biomount Observatory", input_class="S0", headers={"Accept": "application/octet-stream"})
    try:
        with fetch.open_stream(req) as response, archive.open("xb") as out:
            size = response.headers.get("Content-Length")
            if response.status != 200 or (size is not None and not 0 < int(size) <= limit):
                raise ValueError("unexpected or oversized observatory response")
            while block := response.read(min(1 << 20, limit + 1)):
                if out.tell() + len(block) > limit:
                    raise ValueError("oversized observatory download")
                out.write(block)
            if not out.tell() or (size is not None and out.tell() != int(size)):
                raise ValueError("incomplete observatory download")
    except (HTTPException, OSError, ValueError):
        # Redirects can carry temporary credentials. Never echo the URL.
        raise ValueError("could not download a complete, bounded observatory asset") from None


def _unpack(archive, target):
    """Accept the publisher's flat, uncompressed ZIP with no paths supplied by users."""
    observatory._regular(archive)
    sizes = {"manifest.json": observatory.MAX_MANIFEST, SIGNATURE: feed_signature.LIMIT}
    with archive.open("rb") as stream:
        size = stream.seek(0, 2)
        if not 42 <= size <= MAX_PACK:
            raise ValueError("empty, truncated or oversized observatory ZIP")
        # Bound the central directory before ZipFile loads it into memory. The
        # official asset needs neither ZIP64 nor archive comments.
        stream.seek(-42, 2)
        end = stream.read(42)
        magic, disk, start, count, total, length, offset, comment = struct.unpack("<4s4H2LH", end[20:])
        if (magic != b"PK\x05\x06" or disk or start or comment or end[:4] == b"PK\x06\x07"
                or not 1 <= count == total <= MAX_FILES or length > 128 * count or offset + length + 22 != size):
            raise ValueError("invalid observatory ZIP directory")
        with zipfile.ZipFile(stream) as bundle:
            names = set(bundle.namelist())
            if len(names) != count or len(bundle.infolist()) != count or not sizes.keys() <= names:
                raise ValueError("duplicate entries or missing manifest or signature")
            (target / "objects").mkdir(parents=True, mode=0o700)
            remaining = MAX_PACK
            for item in bundle.infolist():
                name = item.filename
                remaining -= item.file_size
                if (item.orig_filename != name or item.compress_type != zipfile.ZIP_STORED or item.flag_bits
                        or item.file_size != item.compress_size or remaining < 0
                        or stat.S_IFMT(item.external_attr >> 16) not in (0, stat.S_IFREG)
                        or not 0 < item.file_size <= sizes.get(name, observatory.MAX_SIZE)
                        or (name not in sizes and not re.fullmatch(r"objects/[a-f0-9]{64}\.parquet", name))):
                    raise ValueError("unexpected or oversized observatory ZIP entry")
                with bundle.open(item) as source, (target / name).open("xb") as dest:
                    while block := source.read(1 << 20):
                        dest.write(block)
                    if dest.tell() != item.file_size:
                        raise ValueError("incomplete observatory ZIP entry")


def _head(root):
    path = safe_path(root, "head.json")
    observatory._regular(path)
    with path.open("rb") as stream:
        raw = stream.read((1 << 20) + 1)
    if len(raw) > 1 << 20:
        raise ValueError("oversized feed history")
    try:
        head = json.loads(raw)
    except (ValueError, RecursionError) as exc:
        raise ValueError("invalid installed feed history") from exc
    entries = head.get("history") if isinstance(head, dict) else None
    if (not isinstance(entries, list) or not 1 <= len(entries) <= MAX_HISTORY
            or not all(isinstance(k, str) and SHA.fullmatch(k) for k in entries)
            or len(entries) != len(set(entries)) or head.get("release_id") != entries[-1]
            or set(head) != {"history", "release_id", "observed"} or json_bytes(head) != raw):
        raise ValueError("invalid installed feed history")
    active = safe_path(root, "releases/" + entries[-1])
    observatory._regular(active / SIGNATURE)
    manifest = observatory._manifest(active, entries[-1], require_full=True)
    if manifest["observed"] != head["observed"]:
        raise ValueError("installed feed date differs from its manifest")
    return entries


def history(root):
    """Installed paths oldest first. Readers must still verify every release they use."""
    if root.is_symlink():
        raise ValueError("unexpected feed store link")
    base = root.resolve()
    return [safe_path(base, "releases/" + ident) for ident in _head(base)]


def installed(root):
    """Resolve an installed head without changing direct, uninstalled bundle paths."""
    head = root / "head.json"
    return history(root)[-1] if head.exists() or head.is_symlink() else root


def _fresh(observed, max_age_days):
    age = datetime.now(timezone.utc).date() - date.fromisoformat(observed)
    if not 0 <= age.days <= max_age_days:
        raise ValueError("stale or future observatory release")


def _install(root, staged, expect, trusted_root, tag_date, max_age_days):
    with locked(safe_path(root, "sync.lock")), policy.mount("offline"):
        index = safe_path(root, "head.json")
        releases = safe_path(root, "releases")
        releases.mkdir(exist_ok=True, mode=0o700)
        entries = _head(root) if index.exists() else []
        target = safe_path(releases, expect)
        if not entries and any(path != target for path in releases.iterdir()):
            raise ValueError("refusing to reset a feed store with a missing head")
        latest = entries[-1] if entries else None
        if expect in entries and latest != expect:
            raise ValueError("refusing to roll back the installed feed")
        prior = {}
        if latest and latest != expect:
            prior = {"previous": safe_path(releases, latest), "previous_id": latest}
        info = observatory.verify(staged, expect=expect, trusted_root=trusted_root, require_full=True, weekly=True, **prior)
        if tag_date and info["observed"] != tag_date:
            raise ValueError("observation date differs from its release tag")
        _fresh(info["observed"], max_age_days)
        if latest != expect:
            if len(entries) >= MAX_HISTORY:
                raise ValueError("too many installed releases")
            entries.append(expect)
        if target.exists():
            # Recheck an idempotent retry, including any completed rename left by an interrupted sync.
            existing = observatory.verify(target, expect=expect, trusted_root=trusted_root, require_full=True)
            if existing["sigstore"] != info["sigstore"]:
                raise ValueError("conflicting installed signature")
        else:
            staged.rename(target)
        if latest != expect:
            _atomic(index, json_bytes({"history": entries, "release_id": expect, "observed": info["observed"]}))
        return {**info, "directory": str(target), "installed_releases": len(entries)}


def _rolling_index(path, pin, expect, tag_date, since, max_age_days):
    observatory._regular(path)
    with path.open("rb") as stream:
        raw = stream.read(INDEX_LIMIT + 1)
    if len(raw) > INDEX_LIMIT or hashlib.sha256(raw).hexdigest() != pin:
        raise ValueError("oversized rolling index or unexpected history SHA-256")
    document = json.loads(raw)
    rows = document.get("releases") if isinstance(document, dict) else None
    if raw != rolling_bytes(rows):
        raise ValueError("expected a canonical rolling index")
    latest = rows[-1]["observed"]
    if rows[-1]["release_id"] != expect or (tag_date and latest != tag_date):
        raise ValueError("rolling head differs from the expected release ID or tag")
    _fresh(latest, max_age_days)
    start = observatory.history_start(latest, since).isoformat()
    # Include the nearest observation on or before the first day as a witness.
    for i in range(len(rows) - 1, -1, -1):
        if rows[i]["observed"] <= start:
            return rows, i
    raise ValueError("insufficient verified history for --since")


def _merge(rows, start, entries, releases):
    """Keep older observations and fill holes without removing or reordering installed IDs."""
    pins = [row["release_id"] for row in rows]
    if not entries:
        return rows[start:], pins[start:]
    latest = entries[-1]
    if pins[-1] in entries and pins[-1] != latest:
        raise ValueError("refusing to roll back the installed feed")
    position = {ident: i for i, ident in enumerate(pins)}
    prefix, overlap = [], []
    for ident in entries:
        if ident in position:
            i = position[ident]
            if overlap and i <= overlap[-1]:
                raise ValueError("conflicting installed and rolling histories")
            overlap.append(i)
        elif overlap:
            raise ValueError("conflicting installed and rolling histories")
        else:
            prefix.append(ident)
    if prefix:
        # A missing ID is only allowed before the entire pinned interval.
        prior = observatory._manifest(safe_path(releases, prefix[-1]), prefix[-1], True)
        gap = date.fromisoformat(rows[0]["observed"]) - date.fromisoformat(prior["observed"])
        if gap.days <= 0:
            raise ValueError("conflicting installed and rolling histories")
        if not overlap or overlap[0] > 0:
            if gap.days > 7:
                raise ValueError("rolling index does not extend the installed feed")
            anchor = {"observed": prior["observed"], "release_id": prefix[-1]}
            return [anchor, *rows], prefix + pins
    # Two standalone ZIPs can have matching endpoints despite intervening
    # reversals. Recheck from the left edge of any hole, even on a short query.
    start = min(start, overlap[-1])
    for left, right in zip(overlap, overlap[1:]):
        if right > left + 1:
            start = min(start, left)
    return rows[start:], prefix + pins[min(start, overlap[0]):]


def _sync_series(root, folder, source, remote, expect, trusted_root, since, pin, max_age_days):
    index = Path(source)
    if remote:
        index = folder / "rolling.json"
        _download(source, index, INDEX_LIMIT)
    rows, start = _rolling_index(index, pin, expect, remote and remote[1], since, max_age_days)
    with locked(safe_path(root, "sync.lock")):
        head = safe_path(root, "head.json")
        releases = safe_path(root, "releases")
        releases.mkdir(exist_ok=True, mode=0o700)
        entries = _head(root) if head.exists() else []
        plan, final = _merge(rows, start, entries, releases)
        if len(set(final)) != len(final) or len(final) > MAX_HISTORY:
            raise ValueError("duplicate or excessive installed feed history")
        if not entries and any(path.name not in final for path in releases.iterdir()):
            raise ValueError("refusing to reset a feed store with a missing head")
        staged = []

        def candidates():
            for item in plan:
                ident, observed = item["release_id"], item["observed"]
                target = safe_path(releases, ident)
                if target.exists() or ident in entries:
                    # Includes completed renames left by an interrupted sync.
                    yield target, ident, observed
                    continue
                archive = index.with_name(f"observatory-{observed}.zip")
                if remote:
                    _download(ASSETS + observed + "/observatory.zip", archive)
                stage = folder / ident
                _unpack(archive, stage)
                if remote:
                    archive.unlink()
                staged.append((stage, target))
                yield stage, ident, observed

        info = observatory.verify_series(candidates(), trusted_root)
        _fresh(info["observed"], max_age_days)
        # No per-week activation. A failed check or interrupted rename cannot
        # change the selected release. Retry reauthenticates every orphan.
        for stage, target in staged:
            stage.rename(target)
        if entries != final:
            _atomic(head, json_bytes({"history": final, "release_id": expect, "observed": info["observed"]}))
        return {**info, "directory": str(releases / expect), "installed_releases": len(final),
                "history_sha256": pin, "since": since, "earliest_observation": rows[start]["observed"],
                "release_ids": [row["release_id"] for row in rows[start:]]}


def sync_release(source, out, expect, trusted_root, *, max_age_days=14, open_requested=False,
                 since=None, history_sha256=None):
    """Verify full scope, official signing identity, pinned ID and continuity before advancing the head."""
    source, out, trusted_root = str(source), Path(out), Path(trusted_root)
    if (not isinstance(expect, str) or not SHA.fullmatch(expect)
            or type(max_age_days) is not int or max_age_days < 0):
        raise ValueError("supply a 64-digit lowercase hex release ID and nonnegative maximum age")
    if since is not None or history_sha256 is not None:
        if (not isinstance(since, str) or not re.fullmatch("[0-9]{4}-(?:0[1-9]|1[0-2])", since)
                or not isinstance(history_sha256, str) or not SHA.fullmatch(history_sha256)):
            raise ValueError("supply both --since YYYY-MM and --history-sha256 for a rolling index")
    remote = ASSET.fullmatch(source)
    if remote:
        if not open_requested or policy.current().mode != "open":
            raise ValueError("remote sync requires explicit --mode open and an unrestricted context")
        observatory._date(remote[1])
        if (remote[2] == "rolling.json") != (since is not None):
            raise ValueError("--since and --history-sha256 require the dated rolling.json asset")
    elif "://" in source:
        raise ValueError("expected the official dated HTTPS asset URL or a local observatory.zip")
    root = out.resolve()
    _safe_output(root)
    if (out.is_symlink() or root.is_relative_to((CONFIG.data_dir / "drift").resolve())
            or trusted_root.resolve().is_relative_to(root)):
        raise ValueError("choose an independent, dedicated feed store and trust root")
    trust = feed_signature._read(trusted_root)
    root.mkdir(parents=True, exist_ok=True, mode=0o700)
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        folder = Path(tmp)
        key = folder / "trust.json"
        key.write_bytes(trust)
        try:
            if since is not None:
                return _sync_series(root, folder, source, remote, expect, key, since, history_sha256, max_age_days)
            archive = Path(source)
            if remote:
                archive = folder / "observatory.zip"
                _download(source, archive)
            staged = folder / "release"
            _unpack(archive, staged)
            return _install(root, staged, expect, key, remote and remote[1], max_age_days)
        except (zipfile.BadZipFile, NotImplementedError, struct.error, RecursionError, EOFError, OverflowError):
            raise ValueError("invalid or truncated observatory release") from None
