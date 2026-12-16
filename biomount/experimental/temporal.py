"""Local effective-time and transaction-time views of provider releases or project snapshots."""

from __future__ import annotations

import argparse
from contextlib import closing
from dataclasses import dataclass
from datetime import date, datetime, timedelta, timezone
import gzip
from itertools import chain
import json
from pathlib import Path
import re
import shutil
import sqlite3
import sys
import tempfile
import xml.etree.ElementTree as ET

from .. import advisory_store, execution, local, observatory_sources, policy
from . import clinvar_history
from ..projects import json_bytes
from ..readset import ReadSet
from ..recheck import _atomic, _safe_output
from ..snapshots import Snapshot, digest, safe_path
from ..storage import locked

FORMAT = "biomount.timeline.v1"
SOURCES = ("clinvar", clinvar_history.SOURCE, "mane", "hgnc", "retractions", "snapshot")
SHA = re.compile(r"[a-f0-9]{64}")


def _now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%S.%fZ")


def _day(text):
    if not isinstance(text, str) or date.fromisoformat(text).isoformat() != text:
        raise ValueError("expected an ISO date YYYY-MM-DD")
    return text


def _cutoff(value):
    if value is None:
        return _now()
    if not isinstance(value, str):
        raise ValueError("expected an ISO date or UTC timestamp ending in Z")
    if len(value) == 10:
        return _day(value) + "T23:59:59.999999Z"
    if not re.fullmatch(r"\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d(?:\.\d{1,6})?Z", value):
        raise ValueError("expected an ISO date or UTC timestamp ending in Z")
    return datetime.fromisoformat(value[:-1]).isoformat(timespec="microseconds") + "Z"


def _output(path):
    dest = Path(path).resolve()
    _safe_output(dest)
    if Path(path).is_symlink() or advisory_store._root() in (dest, *dest.parents):
        raise ValueError("choose a private local path outside the public store")
    return dest


@dataclass(frozen=True)
class Version:
    store: Path
    source: str
    effective: str
    until: str
    known: str
    release_id: str
    sha256: str
    index_sha256: str | None
    basis: str
    rows: int
    project: str | None
    assembly: str | None
    previous: str | None
    corrects: tuple[str, ...]

    @property
    def path(self):
        return safe_path(self.store, f"objects/{self.source}/{self.sha256}")

    @property
    def index(self):
        return safe_path(self.store, f"objects/{self.source}/{self.sha256}.sqlite")

    def check(self):
        if self.source == "snapshot":
            snap = Snapshot(self.path, self.sha256)
            snap.verify()
            if (self.project, self.assembly, self.rows) != (
                snap.manifest["project"], snap.manifest["assembly"], len(snap.manifest["evidence"])
            ):
                raise ValueError("project identity or count differs from snapshot")
        else:
            for path, expected in ((self.path, self.sha256), (self.index, self.index_sha256)):
                local._verified_index(path, "sha256:" + expected, local._stamp(path))

    def records(self):
        self.check()
        if self.source == "snapshot":
            snap = Snapshot(self.path, self.sha256)
            for name in sorted(snap.manifest["evidence"]):
                yield name, json.loads(snap.read(name)[1])
        else:
            with closing(sqlite3.connect(self.index.as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
                for key, raw in db.execute("SELECT k,v FROM records ORDER BY k"):
                    yield key, json.loads(raw)

    def lookup(self, key):
        self.check()
        if self.source == "snapshot":
            snap = Snapshot(self.path, self.sha256)
            if key in snap.manifest["evidence"]:
                return json.loads(snap.read(key)[1])
        else:
            with closing(sqlite3.connect(self.index.as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
                row = db.execute("SELECT v FROM records WHERE k=?", (key,)).fetchone()
            if row:
                return json.loads(row[0])
        return None


def _active(versions, source, cutoff):
    visible = [v for v in versions if v.source == source and v.known <= cutoff]
    replaced = {key for v in visible for key in v.corrects}
    return sorted((v for v in visible if v.release_id not in replaced), key=lambda v: v.effective)


def _validate(versions, item, root):
    if not isinstance(item, dict):
        raise ValueError("invalid timeline entry")
    data = dict(item)
    identifier = data.pop("release_id", None)
    if identifier != execution.digest(data) or data.get("previous") != (versions[-1].release_id if versions else None):
        raise ValueError("broken timeline digest chain")
    try:
        corrects = data.pop("corrects")
        v = Version(root, release_id=identifier, corrects=tuple(corrects), **data)
    except (KeyError, TypeError) as exc:
        raise ValueError("invalid timeline metadata") from exc
    if (v.source not in SOURCES or not isinstance(v.sha256, str) or not SHA.fullmatch(v.sha256)
            or _day(v.effective) >= _day(v.until) or _cutoff(v.known) != v.known
            or v.effective > v.known[:10] or v.known > _now() or versions and versions[-1].known >= v.known
            or type(v.rows) is not int or v.rows <= 0
            or v.basis not in ("declared", "clinvar-release-date", "clinvar-directory-released")
            or (v.basis == "clinvar-directory-released") != (v.source == clinvar_history.SOURCE)
            or v.source == clinvar_history.SOURCE and v.until != _next(v.effective)
            or v.basis == "clinvar-release-date" and v.source != "clinvar"):
        raise ValueError("invalid timeline interval, source or clock")
    if v.source == "snapshot":
        if (v.index_sha256 is not None or v.assembly not in ("GRCh37", "GRCh38")
                or not isinstance(v.project, str) or not re.fullmatch("[a-z0-9][a-z0-9-]*", v.project)
                or any((r.project, r.assembly) != (v.project, v.assembly) for r in versions if r.source == "snapshot")):
            raise ValueError("a timeline tracks one project and assembly")
    elif (not isinstance(v.index_sha256, str) or not SHA.fullmatch(v.index_sha256)
          or v.project is not None or v.assembly is not None):
        raise ValueError("invalid public source metadata")
    active = _active(versions, v.source, v.known)
    eligible = {r.release_id for r in active if r.effective == v.effective}
    if (not isinstance(corrects, list) or not all(isinstance(c, str) for c in corrects)
            or corrects != sorted(set(corrects)) or not set(corrects) <= eligible):
        raise ValueError("corrections must identify active releases of the same source and effective date")
    return v


def _load(store, *, creating=False):
    root = Path(store).resolve()
    path = safe_path(root, "timeline.json")
    if creating and not path.exists():
        return []
    raw = path.read_bytes()
    value = json.loads(raw)
    if (not isinstance(value, dict) or set(value) != {"format", "versions"} or value["format"] != FORMAT
            or not isinstance(value["versions"], list) or not value["versions"] or json_bytes(value) != raw):
        raise ValueError("invalid timeline manifest")
    versions = []
    for item in value["versions"]:
        versions.append(_validate(versions, item, root))
    return versions


def _entry(v):
    return {k: val for k, val in vars(v).items() if k != "store"}


def history(store, source, *, known_at=None):
    """Effective releases visible at a transaction cutoff. Never silently pick a conflicting revision."""
    if source not in SOURCES:
        raise ValueError("unknown timeline source")
    visible = _active(_load(store), source, _cutoff(known_at))
    if any(a.until > b.effective for a, b in zip(visible, visible[1:])):
        raise ValueError("conflicting timeline intervals")
    for version in visible:
        version.check()
    return visible


def _xml_date(path, effective):
    try:
        with path.open("rb") as raw:
            with gzip.GzipFile(fileobj=raw) if raw.peek(2)[:2] == b"\x1f\x8b" else raw as stream:
                events = ET.iterparse(stream, events=("start", "end"))
                first = next(events)
                if "ReleaseDate" in first[1].attrib:
                    return _day(first[1].get("ReleaseDate"))
                # EFetch slices carry no publication date. Never let a caller
                # relabel a current VCV as predating its own revision.
                for event, node in chain((first,), events):
                    if event == "end":
                        node.clear()
                    elif node.tag.rsplit("}", 1)[-1] == "VariationArchive":
                        for attribute in ("DateLastUpdated", "DateCreated", "MostRecentSubmission"):
                            if node.get(attribute) and _day(node.get(attribute)) > _day(effective):
                                raise ValueError("ClinVar revision postdates the declared effective date")
        return None
    except (ET.ParseError, EOFError, StopIteration) as exc:
        raise ValueError("invalid ClinVar XML release") from exc


def _rows(source, raw, effective):
    if source == clinvar_history.SOURCE:
        data = clinvar_history.read(raw)
        if data["archive"]["released"][:10] != effective:
            raise ValueError("effective date does not match the archive directory")
        for key, fields in clinvar_history.rows(data):
            yield key, json_bytes(fields)
        return
    for key, fields in observatory_sources.iter_records(source, raw):
        notice = fields.get("notice_date")
        if notice and not notice.startswith("sha256:") and notice > effective:
            raise ValueError("retraction notice postdates the declared release")
        yield key, json_bytes(fields)


def _index(source, raw, index, effective):
    try:
        with closing(sqlite3.connect(index)) as db:
            db.execute("CREATE TABLE records (k TEXT PRIMARY KEY, v BLOB NOT NULL) WITHOUT ROWID")
            count = db.executemany("INSERT INTO records VALUES (?,?)", _rows(source, raw, effective)).rowcount
            db.commit()
            return count
    except sqlite3.IntegrityError as exc:
        raise ValueError("duplicate key in timeline release") from exc


def _next(day):
    return (date.fromisoformat(_day(day)) + timedelta(days=1)).isoformat()


def ingest(store, source, path, effective=None, *, until=None, correct=(), sha256=None):
    """Append a verified release. Transaction time is sampled locally, never supplied by the caller."""
    root, path = _output(store), Path(path)
    if source not in SOURCES or path.is_symlink() or root.is_relative_to(path.resolve()):
        raise ValueError("invalid timeline input or destination")
    root.mkdir(mode=0o700, parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        raw, index = Path(tmp) / "payload", Path(tmp) / "index.sqlite"
        project = assembly = index_hash = None
        basis = "declared"
        if source == "snapshot":
            snap = Snapshot(path, sha256)
            fingerprint = snap.verify()
            project, assembly = snap.manifest["project"], snap.manifest["assembly"]
            rows = len(snap.manifest["evidence"])
            shutil.copytree(snap.root, raw, symlinks=True)
            Snapshot(raw, fingerprint).verify()
        else:
            if not path.is_file():
                raise ValueError("expected a local provider file")
            shutil.copyfile(path, raw)
            fingerprint = local._hash(raw)[7:]
            if sha256 is not None and fingerprint != sha256:
                raise ValueError("timeline input digest mismatch")
            release_date = _xml_date(raw, effective) if source == "clinvar" else None
            if release_date:
                if effective is not None and effective != release_date:
                    raise ValueError("effective date differs from ClinVar ReleaseDate")
                effective, basis = release_date, "clinvar-release-date"
            if source == clinvar_history.SOURCE:
                day = clinvar_history.read(raw)["archive"]["released"][:10]
                if effective not in (None, day) or until not in (None, _next(day)):
                    raise ValueError("summary panels cover the directory release day only")
                effective, basis = day, "clinvar-directory-released"
            rows = _index(source, raw, index, _day(effective))
            index_hash = local._hash(index)[7:]
        if until is None:
            until = _next(effective)
        with locked(safe_path(root, "timeline.lock")):
            versions = _load(root, creating=True)
            known = _now()
            if not correct:
                for prior in _active(versions, source, known):
                    if (prior.sha256, prior.effective, prior.until) == (fingerprint, effective, until):
                        prior.check()
                        return prior
            data = dict(source=source, effective=effective, until=until, basis=basis, known=known,
                        sha256=fingerprint, index_sha256=index_hash, rows=rows, project=project, assembly=assembly,
                        previous=versions[-1].release_id if versions else None, corrects=sorted(correct))
            v = _validate(versions, {**data, "release_id": execution.digest(data)}, root)
            v.path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
            if not v.path.exists():
                raw.rename(v.path)
            if index_hash and not v.index.exists():
                index.rename(v.index)
            v.check()
            _atomic(root / "timeline.json", json_bytes({"format": FORMAT, "versions": [_entry(x) for x in [*versions, v]]}))
            return v


def _select(versions, source, key, at, known_at):
    if source not in SOURCES or not isinstance(key, str) or _day(at) > _now()[:10]:
        raise ValueError("invalid source, key or future effective date")
    if source == "snapshot":
        safe_path(versions[0].store, key)
    elif not re.fullmatch({"clinvar": r"VCV[0-9]{9,12}", clinvar_history.SOURCE: r"A[1-9][0-9]{0,11}",
                           "mane": r"N[MR]_[0-9]{1,15}",
                           "hgnc": r"HGNC:[1-9][0-9]{0,11}", "retractions": r"[1-9][0-9]{0,11}"}[source], key):
        raise ValueError("invalid timeline record key")
    cutoff = _cutoff(known_at) if known_at is not None else versions[-1].known
    visible = _active(versions, source, cutoff)
    matches = [v for v in visible if v.effective <= at < v.until]
    result = {"source": source, "key": key, "effective_at": at, "known_at": cutoff}
    if not visible or known_at is not None and cutoff[:10] < at:
        return {**result, "status": "not_known"}, None
    if not matches:
        return {**result, "status": "gap"}, None
    if len(matches) > 1:
        return {**result, "status": "conflict", "candidates": [v.release_id for v in matches]}, None
    version, = matches
    value = version.lookup(key)
    status = "missing_record" if value is None else "observed"
    if source == clinvar_history.SOURCE:
        if value is None:
            status = "outside_panel"
        elif not value["records"]:
            status, value = "missing_record", None
        elif len(value["records"]) != 1:
            status = "ambiguous"
        else:
            value = {"allele_id": value["allele_id"], **value["records"][0]}
    result.update(status=status, fields=value, release=_entry(version))
    return result, version


def as_of(store, source, key, at, *, known_at=None):
    """A retrospective view unless explicitly clipped by a local transaction cutoff."""
    return _select(_load(store), source, key, at, known_at)[0]


def _difference(before, after):
    if before["status"] == after["status"] == "observed":
        state = "unchanged" if before["fields"] == after["fields"] else "changed"
        if before.get("source") == clinvar_history.SOURCE:
            a, b = (x["fields"]["variation_id"] for x in (before, after))
            if a is None or a != b:
                state = "undetermined"
    else:
        state = "undetermined"
    return {"status": state, "before": before, "after": after}


def _prefix(versions, head):
    for i, version in enumerate(versions):
        if version.release_id == head:
            return versions[:i+1]
    raise ValueError("unknown timeline head")


def _render(versions, source, key, at, known_at):
    days = sorted(_day(d) for d in at)
    if not days or len(set(days)) != len(days):
        raise ValueError("provide distinct effective dates")
    if source == "snapshot":
        project = next((v.project for v in versions if v.source == source), None)
        if not project:
            raise ValueError("no project snapshots in timeline")
        relative = f"project/{project}/{key}"
    else:
        relative = f"{source}/{key}/record.json"
    files = {}
    for label in ("@", "@known:"):
        last, previous = None, None
        for day in days:
            cutoff = known_at
            if label == "@known:":
                cutoff = min(_cutoff(day), _cutoff(known_at)) if known_at is not None else _cutoff(day)
            row, _ = _select(versions, source, key, day, cutoff)
            current = label + day
            files[f"{current}/{relative}"] = json_bytes(row)
            if last:
                files[f".diff/{last}..{current}/{relative}"] = json_bytes(_difference(previous, row))
            last, previous = current, row
    manifest = {"format": "biomount.timeline-view.v1", "head": versions[-1].release_id,
                "source": source, "key": key, "at": days, "known_at": known_at,
                "files": {path: digest(raw) for path, raw in files.items()}}
    manifest["view_id"] = execution.digest(manifest)
    files["view.json"] = json_bytes(manifest)
    return files, manifest["view_id"]


def _destination(store, path):
    out = _output(path)
    if out.exists() or out.is_relative_to(Path(store).resolve()):
        raise ValueError("choose a new private path outside the timeline")
    out.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    return out


def view(store, source, key, at, out, *, known_at=None):
    versions = _load(store)
    files, identifier = _render(versions, source, key, at, known_at)
    dest = _destination(store, out)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        tree = Path(tmp) / "view"
        tree.mkdir(mode=0o700)
        for name, raw in files.items():
            target = tree / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(raw)
        tree.rename(dest)
    return {"view_id": identifier, "head": versions[-1].release_id, "files": len(files) - 1}


def _readset(version, path):
    snap = Snapshot(version.path, version.sha256)
    private = json.loads(snap.read("project.json")[1]).get("privacy") == "private"
    return ReadSet(snap, path, private=private)


def deliver(store, source, key, at, receipt, send, *, known_at=None, boundary="client-accepted"):
    """Acknowledge actual record bytes only, never a generated view or an unknown state."""
    if boundary not in ("client-accepted", "stdout-flushed"):
        raise ValueError("unknown delivery boundary")
    dest = _destination(store, receipt)
    versions = _load(store)
    result, version = _select(versions, source, key, at, known_at)
    if result["status"] != "observed":
        raise ValueError("cannot deliver timeline state " + result["status"])
    block = json_bytes(result["fields"])
    reads = None
    if source == "snapshot":
        with tempfile.TemporaryDirectory() as tmp:
            readset = _readset(version, Path(tmp) / "reads.json")
            token = readset.deliver(key, send, boundary=boundary)
            reads = readset.verified()
            payload = reads["reads"][token]["selection"]["payload_sha256"]
    else:
        accepted = send(block)
        if type(accepted) is not int or accepted != len(block):
            raise ValueError("consumer did not acknowledge the full byte range")
        payload = digest(block)
    stamp = _now()
    if stamp < versions[-1].known:
        raise ValueError("local clock moved backwards during delivery")
    record = {"format": "biomount.timeline-read.v1", "head": versions[-1].release_id, "source": source,
              "key": key, "at": at, "known_at": known_at, "release_id": version.release_id,
              "delivered": stamp, "boundary": boundary, "payload_sha256": payload, "read_set": reads}
    record["receipt_id"] = execution.digest(record)
    _atomic(dest, json_bytes(record))
    return record["receipt_id"]


def _receipt(versions, path):
    raw = Path(path).read_bytes()
    item = json.loads(raw)
    if (not isinstance(item, dict) or json_bytes(item) != raw or item.get("format") != "biomount.timeline-read.v1"
            or set(item) != {"format", "head", "source", "key", "at", "known_at", "release_id", "delivered",
                             "boundary", "payload_sha256", "read_set", "receipt_id"}):
        raise ValueError("invalid timeline delivery receipt")
    receipt_id = item.pop("receipt_id")
    entries = _prefix(versions, item["head"])
    if (execution.digest(item) != receipt_id or item["boundary"] not in ("client-accepted", "stdout-flushed")
            or _cutoff(item["delivered"]) != item["delivered"]
            or not entries[-1].known <= item["delivered"] <= _now()):
        raise ValueError("invalid receipt digest or delivery time")
    row, v = _select(entries, item["source"], item["key"], item["at"], item["known_at"])
    if row["status"] != "observed" or v.release_id != item["release_id"]:
        raise ValueError("receipt does not refer to an observable release")
    reads = item["read_set"]
    if v.source == "snapshot":
        r = _readset(v, None)
        checked = r.verified(json_bytes(reads))
        if len(checked["reads"]) != 1 or checked["citations"]:
            raise ValueError("expected one delivered timeline read")
        entry, = checked["reads"].values()
        desc = entry["selection"]
        if (entry["fetched"] != 1 or entry["delivered"] != 1 or desc["boundary"] != item["boundary"]
                or r.snapshot.evidence_path(desc["path"]) != item["key"] or desc["pointer"] is not None
                or desc.get("selector") or not r.complete([desc])):
            raise ValueError("incomplete timeline read")
        payload = desc["payload_sha256"]
    else:
        if reads is not None:
            raise ValueError("unexpected snapshot read set")
        payload = digest(json_bytes(row["fields"]))
    if payload != item["payload_sha256"]:
        raise ValueError("delivered payload differs from frozen record")
    return receipt_id


def verify(store, *, expect=None, view=None, receipt=None, expect_view=None, expect_receipt=None):
    versions = _load(store)
    result = {"head": versions[-1].release_id, "versions": len(versions)}
    if expect is not None and expect != result["head"]:
        raise ValueError("unexpected timeline head")
    for v in versions:
        v.check()
        if v.source == "snapshot":
            continue
        if v.source == "clinvar":
            declared = _xml_date(v.path, v.effective)
            if (declared is not None) != (v.basis == "clinvar-release-date") or declared and declared != v.effective:
                raise ValueError("stored date differs from ClinVar ReleaseDate")
        with tempfile.TemporaryDirectory() as tmp:
            index = Path(tmp) / "replay.sqlite"
            if _index(v.source, v.path, index, v.effective) != v.rows or local._hash(index)[7:] != v.index_sha256:
                raise ValueError("timeline index differs from source replay")
    if view is not None:
        root = Path(view).resolve()
        data = json.loads(safe_path(root, "view.json").read_bytes())
        files, identifier = _render(_prefix(versions, data["head"]), data["source"], data["key"],
                                    data["at"], data["known_at"])
        actual = {p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file() or p.is_symlink()}
        if actual != set(files) or any((root / p).is_symlink() or (root / p).read_bytes() != raw for p, raw in files.items()):
            raise ValueError("timeline view differs from replay")
        result["view_id"] = identifier
    if receipt is not None:
        result["receipt_id"] = _receipt(versions, receipt)
    if expect_view is not None and result.get("view_id") != expect_view:
        raise ValueError("unexpected or missing timeline view")
    if expect_receipt is not None and result.get("receipt_id") != expect_receipt:
        raise ValueError("unexpected or missing timeline receipt")
    return result


def _stdout(block):
    n = sys.stdout.buffer.write(block)
    sys.stdout.buffer.flush()
    return n


def command(argv):
    parser = argparse.ArgumentParser(prog="bm exp timeline", description=__doc__, allow_abbrev=False,
                                     epilog="See bm exp timeline project --help for ClinVar monthly archives")
    sub = parser.add_subparsers(dest="action", required=True)
    for action in ("ingest", "view", "read", "verify"):
        p = sub.add_parser(action, allow_abbrev=False)
        p.add_argument("--store", type=Path, required=True)
        if action != "verify":
            p.add_argument("--source", choices=SOURCES, required=True)
        if action == "ingest":
            p.add_argument("--input", type=Path, required=True)
            p.add_argument("--effective", help="upstream date, optional for dated ClinVar XML or summary projections")
            p.add_argument("--until", help="exclusive end, defaults to the following day")
            p.add_argument("--correct", action="append", default=[], help="active release ID to supersede")
            p.add_argument("--sha256", help="independent source SHA-256 or snapshot ID")
        elif action == "verify":
            p.add_argument("--expect", help="trusted current timeline head")
            p.add_argument("--view", type=Path)
            p.add_argument("--receipt", type=Path)
            p.add_argument("--expect-view", help="independent view ID pin")
            p.add_argument("--expect-receipt", help="independent delivery receipt ID pin")
        else:
            p.add_argument("--key", required=True, help="source key or snapshot evidence path")
            p.add_argument("--at", action="append" if action == "view" else "store", required=True)
            p.add_argument("--known-at", help="transaction cutoff, UTC day or timestamp ending in Z")
            if action == "view":
                p.add_argument("--out", required=True, type=Path)
            else:
                p.add_argument("--receipt", required=True, type=Path)
    try:
        with policy.mount("offline"):
            if argv and argv[0] == "project":
                return clinvar_history.command(argv[1:])
            args = vars(parser.parse_args(argv))
            action = args.pop("action")
            if action == "ingest":
                v = ingest(path=args.pop("input"), **args)
                result = {k: getattr(v, k) for k in ("release_id", "effective", "until", "known", "basis", "rows", "sha256")}
            elif action == "read":
                deliver(send=_stdout, boundary="stdout-flushed", **args)
                return 0
            elif action == "view":
                result = view(**args)
            else:
                result = verify(**args)
        print(json.dumps(result, indent=2))
        return 0
    except (OSError, ValueError, KeyError, TypeError, AttributeError, sqlite3.Error, OverflowError) as exc:
        print(f"timeline: {exc}", file=sys.stderr)
        return 2
