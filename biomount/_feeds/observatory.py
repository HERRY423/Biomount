"""Build or verify offline, content-addressed deltas between two public releases."""

import argparse
from collections import defaultdict
from contextlib import closing, contextmanager
from datetime import date
import hashlib
from itertools import zip_longest
import json
from pathlib import Path
import sqlite3
import tempfile

from . import claims, columnar, feed_signature, local, observatory_sources, policy
from .advisory import SHA
from .clinvar_delta import _pairs
from .config import CONFIG
from .execution import digest
from .projects import json_bytes
from .recheck import _safe_output

FORMAT = "biomount.observatory.v1"
INPUTS = {"clinvar": "clinvar.xml.gz", "mane": "mane.txt.gz", "hgnc": "hgnc.tsv", "retractions": "retractions.csv"}
# Gross truncation safeguards, not a proof of completeness or a source authentication mechanism.
FLOORS = {"clinvar": 1_000_000, "mane": 10_000, "hgnc": 30_000, "retractions": 10_000}
KINDS = ("changed", "current_only", "baseline_only", "unchanged")
MAX_ROWS = 32_768
TARGET = 12 * 1024**2
MAX_SIZE = 32 * 1024**2
MAX_MANIFEST = 4 * 1024**2


def _compact(fields):
    return json.dumps(fields, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)


def _check(condition, message):
    if not condition:
        raise ValueError(message)


def _regular(path):
    _check(not path.is_symlink() and path.is_file(), f"expected regular file {path.name}")


def _coverage(source, scope, rows):
    _check(scope in ("sample", "full"), "invalid observatory scope")
    minimum = FLOORS[source] if scope == "full" else 1
    _check(type(rows) is int and rows >= minimum, f"{source} below {scope} coverage floor ({minimum})")


def _load(db, side, source, directory, scope):
    path = directory / INPUTS[source]
    _regular(path)
    stamp = local._stamp(path)
    checksum = local._hash(path).removeprefix("sha256:")
    db.execute(f"CREATE TABLE {side} (k TEXT PRIMARY KEY, v TEXT NOT NULL) WITHOUT ROWID")
    records = observatory_sources.iter_records(source, path)
    try:
        cursor = db.executemany(f"INSERT INTO {side} VALUES (?, ?)", ((k, _compact(v)) for k, v in records))
    except sqlite3.IntegrityError as exc:
        raise ValueError(f"duplicate {source} key in {side}") from exc
    _check(local._stamp(path) == stamp, f"{source} changed during ingestion")
    _coverage(source, scope, cursor.rowcount)
    return {"rows": cursor.rowcount, "sha256": checksum, "bytes": stamp[2]}


@contextmanager
def _index():
    # Spill unsorted releases to disk, one data source at a time. This disposable
    # index is never published and never consulted after a failed transaction.
    with tempfile.TemporaryDirectory() as tmp, closing(sqlite3.connect(str(Path(tmp) / "sort.db"))) as db:
        db.execute("PRAGMA journal_mode=OFF")
        db.execute("PRAGMA cache_size=-32768")
        try:
            yield db
        except sqlite3.Error as exc:
            raise ValueError("could not build the temporary observation index") from exc


def inspect_inputs(directory, scope="full"):
    """Validate a first collection without inventing a comparison against itself."""
    result = {}
    for source in INPUTS:
        with _index() as db:
            result[source] = _load(db, "baseline", source, Path(directory), scope)
    return result


def _changes(db, source, counts):
    left = db.execute("SELECT k,v FROM baseline ORDER BY k")
    right = db.execute("SELECT k,v FROM current ORDER BY k")
    yield from _diff_rows(left, right, source, counts)


def _diff_rows(left, right, source, counts):
    for old, new in _pairs(left, right):
        if old == new:
            counts["unchanged"] += 1
            continue
        change = "current_only" if not old else "baseline_only" if not new else "changed"
        counts[change] += 1
        yield {"source": source, "key": (old or new)[0], "change": change,
               "before": old and old[1], "after": new and new[1]}


@contextmanager
def _comparison(source, baseline, current, scope):
    with _index() as db:
        info = {"baseline": _load(db, "baseline", source, baseline, scope),
                "current": _load(db, "current", source, current, scope),
                "counts": dict.fromkeys(KINDS, 0)}
        yield info, _changes(db, source, info["counts"])


def _batches(rows):
    batch, size = [], 0
    for row in rows:
        n = sum(len(x.encode("utf-8")) for x in row.values() if x)
        _check(n <= TARGET, "oversized observation")
        if batch and (len(batch) >= MAX_ROWS or size + n > TARGET):
            yield batch
            batch, size = [], 0
        batch.append(row)
        size += n
    if batch:
        yield batch


def _write_objects(directory, rows):
    for batch in _batches(rows):
        tmp = directory / "writing.parquet"
        obj = columnar.write_delta(tmp, batch)
        obj["bytes"] = tmp.stat().st_size
        _check(obj["bytes"] <= MAX_SIZE, "oversized observation shard")
        tmp.rename(directory / (obj["sha256"] + ".parquet"))
        yield obj


def build(baseline, current, observed, out, scope="sample"):
    return _build(baseline, current, observed, out, scope, _comparison)


def _build(baseline, current, observed, out, scope, comparison):
    _date(observed)
    columnar._arrow()
    dest = out.resolve()
    _safe_output(dest)
    _check(not out.is_symlink() and not dest.exists() and not any(
        dest.is_relative_to(p.resolve()) for p in (baseline, current, CONFIG.data_dir / "drift")),
        "choose a new directory outside both inputs and the feed store")
    _check(baseline.resolve() != current.resolve(), "supply two distinct collections")
    dest.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    manifest = {"format": FORMAT, "observed": observed, "scope": scope, "sources": {}}
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        stage = Path(tmp) / "candidate"
        objects = stage / "objects"
        objects.mkdir(parents=True, mode=0o700)
        for source in INPUTS:
            with comparison(source, baseline, current, scope) as (info, rows):
                info["objects"] = list(_write_objects(objects, rows))
                manifest["sources"][source] = info
        manifest["release_id"] = digest(manifest)
        (stage / "manifest.json").write_bytes(json_bytes(manifest))
        result = verify(stage, expect=manifest["release_id"])
        stage.rename(dest)
    return result


def _date(value):
    _check(isinstance(value, str) and date.fromisoformat(value).isoformat() == value, "invalid observation date")


def _keys(value, expected):
    _check(isinstance(value, dict) and set(value) == set(expected), "invalid observatory manifest fields")


def _file_meta(obj):
    _keys(obj, ("sha256", "bytes", "rows"))
    _check(isinstance(obj["sha256"], str) and SHA.fullmatch(obj["sha256"]) and
           all(type(obj[k]) is int and obj[k] > 0 for k in ("bytes", "rows")), "invalid observation metadata")


def _manifest(root, expect, require_full):
    path = root / "manifest.json"
    _regular(path)
    with path.open("rb") as stream:
        raw = stream.read(MAX_MANIFEST + 1)
    _check(len(raw) <= MAX_MANIFEST, "oversized manifest")
    manifest = json.loads(raw)
    _keys(manifest, ("format", "observed", "scope", "release_id", "sources"))
    _check(manifest["format"] == FORMAT and raw == json_bytes(manifest), "expected canonical observatory manifest")
    _date(manifest["observed"])
    _check(not require_full or manifest["scope"] == "full", "a full-scope candidate is required")
    release_id = digest({k: v for k, v in manifest.items() if k != "release_id"})
    _check(release_id == manifest["release_id"] and expect in (None, release_id), "unexpected release ID")
    _keys(manifest["sources"], INPUTS)
    names = set()
    for source, info in manifest["sources"].items():
        _keys(info, ("baseline", "current", "counts", "objects"))
        for side in ("baseline", "current"):
            _file_meta(info[side])
            _coverage(source, manifest["scope"], info[side]["rows"])
        counts = info["counts"]
        _keys(counts, KINDS)
        _check(all(type(x) is int and x >= 0 for x in counts.values()), "invalid delta counts")
        common = counts["unchanged"] + counts["changed"]
        _check(all(common + counts[side + "_only"] == info[side]["rows"] for side in ("baseline", "current")),
               "inconsistent observation totals")
        if info["baseline"]["sha256"] == info["current"]["sha256"]:
            _check(info["baseline"] == info["current"] and counts["unchanged"] == info["baseline"]["rows"],
                   "identical source files cannot yield changes")
        if manifest["scope"] == "full":
            _check(5 * common >= 4 * max(info[s]["rows"] for s in ("baseline", "current")),
                   f"{source} lost over 20% of shared keys, inspect inputs before publication")
        _check(isinstance(info["objects"], list), "invalid shard list")
        for obj in info["objects"]:
            _file_meta(obj)
            name = obj["sha256"] + ".parquet"
            _check(name not in names and obj["bytes"] <= MAX_SIZE and obj["rows"] <= MAX_ROWS,
                   "duplicate or oversized shard")
            names.add(name)
        _check(sum(o["rows"] for o in info["objects"]) == sum(counts.values()) - counts["unchanged"],
               "shard count does not match manifest")
    directory = root / "objects"
    if names or directory.exists() or directory.is_symlink():
        _check(directory.is_dir() and not directory.is_symlink() and {p.name for p in directory.iterdir()} == names,
               "unexpected or missing observation objects")
    return manifest


def _read_object(path, obj):
    pa, pq = columnar._arrow()
    _regular(path)
    with path.open("rb") as stream:
        data = stream.read(MAX_SIZE + 1)
    _check(len(data) == obj["bytes"] and hashlib.sha256(data).hexdigest() == obj["sha256"], "corrupt Parquet shard")
    parquet = pq.ParquetFile(pa.BufferReader(data), thrift_string_size_limit=MAX_SIZE, thrift_container_size_limit=65536)
    schema = pa.schema([(k, pa.string()) for k in columnar.DELTA])
    _check(schema.equals(parquet.schema_arrow, check_metadata=True) and parquet.metadata.num_rows == obj["rows"]
           and sum(parquet.metadata.row_group(i).total_byte_size for i in range(parquet.num_row_groups)) <= MAX_SIZE,
           "unexpected Parquet schema or size")
    for batch in parquet.iter_batches(batch_size=1024):
        yield from batch.to_pylist()


def _verified_rows(root, source, info, *, decode=False):
    previous = ""
    counts = dict.fromkeys(KINDS, 0)
    for obj in info["objects"]:
        for row in _read_object(root / "objects" / (obj["sha256"] + ".parquet"), obj):
            key, a, b = row["key"], row["before"], row["after"]
            _check(row["source"] == source and key and key > previous and a != b, "invalid or unordered observation")
            previous = key
            kind = "current_only" if a is None else "baseline_only" if b is None else "changed"
            _check(kind == row["change"], "wrong change type")
            for side, raw in (("before", a), ("after", b)):
                if raw is not None:
                    fields = json.loads(raw)
                    _check(isinstance(fields, dict) and raw == _compact(fields), "noncanonical observation")
                    observatory_sources.validate_record(source, key, fields)
                    if decode:
                        row[side] = fields
            counts[kind] += 1
            yield row
    counts["unchanged"] = info["counts"]["unchanged"]
    _check(counts == info["counts"], "delta counts do not match Parquet")


def _aliases(row):
    source, key = row["source"], row["key"]
    if source != "retractions":
        yield key
    for item in (row["before"], row["after"]):
        if item is None:
            continue
        if source == "hgnc":
            gene = item["ensembl_gene_id"]
            if gene and gene.startswith("ENSG"):
                yield gene.partition(".")[0]
        elif source == "mane":
            gene = item["hgnc_id"]
            if gene and gene.startswith("HGNC:"):
                yield gene
            yield item["ensembl_nuc"].partition(".")[0]
        elif source == "retractions":
            # Associate only the original work. A notice can describe a
            # correction or reinstatement and need not retract the cited work.
            pmid, doi = item["original_pmid"], item["original_doi"]
            if pmid and pmid.isascii() and pmid.isdecimal():
                yield "PMID:" + pmid
            if doi and doi.startswith("10."):
                yield "doi:" + doi.lower()


class _Leads:
    """A disposable index of verified public deltas. No private identifiers go into it."""

    def __init__(self, db, info):
        self.db, self.info = db, info

    def vcv_ids(self, limit=65536):
        """Exact negatives for numeric ClinVar VCFs. Never use a truncated set."""
        query = "SELECT alias FROM leads WHERE alias >= 'VCV' AND alias < 'VCW' LIMIT ?"
        ids = set()
        for i, (key,) in enumerate(self.db.execute(query, (limit + 1,))):
            if i == limit:
                return None
            ids.add(key[3:])
        return ids

    def get(self, key, default=()):
        if key.startswith("ga4gh:"):
            return default
        query = "SELECT source, record, kind, old, new FROM leads WHERE alias=? ORDER BY source, record"
        return [self._lead(*r) for r in self.db.execute(query, (key,))]

    def _lead(self, source, record, kind, old, new):
        before, after = json.loads(old), json.loads(new)
        field = {"clinvar": "clinvar.vcv", "mane": "mane.transcript", "hgnc": "gene.record",
                 "retractions": "literature.event"}[source]
        token = digest([self.info["release_id"], source, record])
        old_id, new_id = (item.get("vcv") if item else None for item in (before, after))
        return {"field": field, "keys": [record], "scope": {"stratum": kind},
                "before": before, "after": after, "severity": "review",
                "versions": {"from": {"release": old_id or "baseline"},
                             "to": {"release": new_id or "current"}}}, token


@contextmanager
def watch_index(root, *, expect=None, require_full=True, trusted_root=None, sigstore_bundle=None,
                signature=None, identity=None, allowed_signers=None, max_age_days=None):
    """Authenticate before decoding Parquet. Verify every shard before scanning a private input."""
    from . import claim_signing
    from datetime import datetime, timezone

    ssh = (signature, identity, allowed_signers)
    if any(x is not None for x in ssh):
        _check(all(ssh), "supply --signature, --identity and --allowed-signers together")
    _check(expect or trusted_root or signature, "pin --expect or provide a trusted observatory signature")
    manifest, info = _open_release(root, expect, require_full, trusted_root, sigstore_bundle)
    if signature:
        with signature.open("rb") as stream:
            proof = stream.read(65537)
        claim_signing.verify("observatory", json_bytes(manifest), identity, allowed_signers, proof)
        info["openssh_sha256"] = hashlib.sha256(proof).hexdigest()
    if max_age_days is not None:
        age = datetime.now(timezone.utc).date() - date.fromisoformat(info["observed"])
        _check(0 <= age.days <= max_age_days, "stale or future observatory release")
    info["pinned"] = expect is not None
    with _index() as db:
        db.execute("CREATE TABLE leads(alias TEXT, source TEXT, record TEXT, kind TEXT, old TEXT, new TEXT, "
                   "PRIMARY KEY(alias,source,record)) WITHOUT ROWID")
        for source, index in manifest["sources"].items():
            for row in _verified_rows(root, source, index, decode=True):
                entry = source, row["key"], row["change"], _compact(row["before"]), _compact(row["after"])
                db.executemany("INSERT INTO leads VALUES (?,?,?,?,?,?)", ((k, *entry) for k in set(_aliases(row))))
        yield _Leads(db, info)


def _dependencies(path):
    """An overlap can prioritize review. No claim is cleared or invalidated by a release alone."""
    watched = defaultdict(set)
    rules = claims.predicates(claims.read_rules(path.read_bytes()))
    for ordinal, terms in enumerate(rules.values(), 1):
        for term in terms:
            if "variation_id" in term:
                watched[f"VCV{term['variation_id']:09d}"].add(ordinal)
    return len(rules), watched


def _open_release(root, expect, require_full, trusted_root, sigstore_bundle=None):
    _check(root.is_dir() and not root.is_symlink() and
           {p.name for p in root.iterdir()} <= {"manifest.json", "manifest.sigstore.json", "objects"},
           "unexpected observation bundle contents")
    manifest = _manifest(root, expect, require_full)
    result = {k: manifest[k] for k in ("release_id", "scope", "observed")}
    embedded = root / "manifest.sigstore.json"
    if embedded.exists() or embedded.is_symlink():
        _regular(embedded)
        _check(not sigstore_bundle or sigstore_bundle.resolve() == embedded.resolve(),
               "an embedded Sigstore bundle must be verified")
        sigstore_bundle = embedded
    if sigstore_bundle or trusted_root:
        result.update(feed_signature.verify_observatory(manifest, sigstore_bundle, trusted_root))
    return manifest, result


def verify(root, *, expect=None, require_full=False, sigstore_bundle=None, trusted_root=None,
           baseline=None, current=None, rules=None, previous=None, previous_id=None):
    _check(bool(baseline) == bool(current), "replay requires both --baseline and --current")
    _check(not previous_id or previous, "--previous-id requires --previous")
    manifest, result = _open_release(root, expect, require_full, trusted_root, sigstore_bundle)
    if previous:
        prior, _ = _open_release(previous, previous_id, require_full, trusted_root)
        _check(prior["scope"] == manifest["scope"] and prior["observed"] < manifest["observed"],
               "previous observation must be earlier and have the same scope")
        for source, info in prior["sources"].items():
            _check(info["current"] == manifest["sources"][source]["baseline"],
                   f"{source} does not continue the previous observation")
            for _ in _verified_rows(previous, source, info):
                pass
        result["previous_release_id"] = prior["release_id"]
    total, watched = _dependencies(rules) if rules else (0, {})
    matches = set()

    def checked_rows(source, info):
        for row in _verified_rows(root, source, info):
            if source == "clinvar" and row["key"] in watched:
                matches.update(watched[row["key"]])
            yield row

    for source, info in manifest["sources"].items():
        rows = checked_rows(source, info)
        if baseline:
            with _comparison(source, baseline, current, manifest["scope"]) as (replay, expected):
                _check(all(a == b for a, b in zip_longest(rows, expected)) and
                       all(replay[k] == info[k] for k in replay), f"{source} differs from input replay")
        else:
            for _ in rows:
                pass
    if rules:
        result["local_review"] = {"rules": total, "watched_vcvs": len(watched),
                                  "candidate_rule_ordinals": sorted(matches)}
    result["replayed"] = bool(baseline)
    result["counts"] = {s: i["counts"] for s, i in manifest["sources"].items()}
    return result


def command(argv):
    parser = argparse.ArgumentParser(prog="bm data observatory", allow_abbrev=False, description=__doc__)
    sub = parser.add_subparsers(required=True)
    make = sub.add_parser("build", allow_abbrev=False, help="compare two public input directories offline")
    make.add_argument("--observed", required=True, metavar="YYYY-MM-DD")
    make.add_argument("--out", type=Path, required=True)
    make.add_argument("--scope", choices=("sample", "full"), default="sample")
    make.set_defaults(func=build)
    check = sub.add_parser("verify", allow_abbrev=False, help="verify a candidate and optionally replay both inputs")
    check.add_argument("root", type=Path)
    check.add_argument("--expect")
    check.add_argument("--require-full", action="store_true")
    check.add_argument("--previous", type=Path, help="check continuity against the previous verified bundle")
    check.add_argument("--previous-id", help="independent expected ID for --previous")
    check.add_argument("--rules", type=Path, help="locally list 1-based rule numbers watching changed VCVs")
    feed_signature.options(check)
    check.set_defaults(func=verify)
    for cmd in (make, check):
        cmd.add_argument("--baseline", required=cmd is make, type=Path)
        cmd.add_argument("--current", required=cmd is make, type=Path)
    args = vars(parser.parse_args(argv))
    with policy.mount("offline"):
        try:
            result = args.pop("func")(**args)
        except (RecursionError, EOFError, OverflowError) as exc:
            raise ValueError("malformed or truncated observation input") from exc
    print(json.dumps(result, indent=2))
    return 0
