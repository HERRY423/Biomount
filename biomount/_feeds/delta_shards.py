"""Read pinned, independently verifiable blocks of public changes by exact key."""

from bisect import bisect_right
from collections import OrderedDict, defaultdict
from contextlib import ExitStack
from datetime import date
from hashlib import sha256
from http.client import HTTPException
import io
import mmap
from pathlib import Path
import re
from struct import Struct
import tempfile
import zlib

from . import feed_signature, policy, radar_records
from .predicate_core import _decode
from .storage import json_bytes

BUNDLED = Path(__file__).resolve().parents[1] / "data" / "radar"
BUNDLED_PIN = "21dcd7be522da8e29e1d21d906d1ce4d3740d86ac288546a2cc16540605db715"
TRUST_ROOT = "6494e21ea73fa7ee769f85f57d5a3e6a08725eae1e38c755fc3517c9e6bc0b66"
DEMO_TABLE = "6a34dc13015c143aa885282024913917736c469e83984f44b867ea218c3c69a1"
DEMO_DIAGNOSTICS = "eb077d0aabe905ec7491baf8dc1dfd0018761331ef53b8073baece156941b517"
DEMO_FAMILY = "833e1255d6ac84bd011cfd3c5bcf1112b328691ac7e1531ce917163779e48f72"
U64 = Struct(">Q")
LIMIT = 8 << 20
INDEX_LIMIT = 256 << 20
SOURCES = {"clinvar", "hgnc", "mane", "retractions", "civic"}


def add_options(p):
    group = p.add_argument_group("radar and paper/live-shield catalogs")
    group.add_argument("--clinvar-from", metavar="YYYY-MM", help="earlier release (bundled 2020-12 or 2026-11)")
    group.add_argument("--shards", type=Path, help="external catalog with radar.json and radar.idx")
    group.add_argument("--public", metavar="YYYY-MM-DD", help="official signed catalog with --allow-remote-ranges")
    group.add_argument("--expect", help="independent SHA-256 of radar.json")
    group.add_argument("--signature", type=Path, help="detached Sigstore bundle from the official publisher")
    group.add_argument("--trusted-root", type=Path, help="independent Sigstore trust material")
    group.add_argument("--max-age-days", type=int, help="maximum age of the catalog observation")
    group.add_argument("--allow-remote-ranges", action="store_true",
                       help="open mode only, selected byte ranges may disclose access patterns to GitHub")


def options(args):
    values = dict(root=args.shards, expect=args.expect, signature=args.signature, trusted_root=args.trusted_root,
                  max_age_days=args.max_age_days, public=args.public, clinvar_from=args.clinvar_from)
    if args.allow_remote_ranges:
        values["remote"] = True
    return {k: v for k, v in values.items() if v is not None}


def _require(ok):
    if not ok:
        raise ValueError("invalid delta shard, index or manifest")


def fingerprint(key):
    return U64.unpack_from(sha256(key.encode()).digest())[0]


_SNV = re.compile(r"GRCh3([78]):([1-9]|1[0-9]|2[012]|X|Y|MT)-([1-9][0-9]{0,8})-([ACGT])-([ACGT])").fullmatch
_ACCESSION = re.compile(r"(VCV|HGNC:|NM_|NR_|ENST|pmid:|CIViC:EID)([0-9]{1,12})").fullmatch
_NUMERIC = ("HGNC:", "NM_", "NR_", "ENST", "pmid:", "CIViC:EID")
_SEX_MT = {"X": 23, "Y": 24, "MT": 25}


def ordered(key):
    """The bz2 layout groups nearby sites and accessions. Every hit still needs the full key."""
    name, month = key, 0
    if "|" in key:
        stamp, name = key.split("|", 1)
        if not re.fullmatch(r"[1-9][0-9]{3}-(0[1-9]|1[0-2])", stamp):
            raise ValueError("invalid comparison window")
        month = int(stamp[:4]) * 12 + int(stamp[5:])
    if hit := _SNV(name):
        # 17 month bits, 1 build, 5 chromosome, 30 position, 2 REF, 2 ALT.
        build, chrom, pos, ref, alt = hit.groups()
        return ((month << 40) | ((build == "8") << 39) | ((_SEX_MT.get(chrom) or int(chrom)) << 34)
                | (int(pos) << 4) | ("ACGT".index(ref) << 2) | "ACGT".index(alt))
    if hit := _ACCESSION(name):
        prefix, number = hit.groups()
        # Keep the digit count so that leading zeros cannot alias a different identifier.
        code = month if prefix == "VCV" else 131072 + _NUMERIC.index(prefix)
        return (1 << 62) | (code << 44) | (len(number) << 40) | int(number)
    return (1 << 63) | fingerprint(key)


def locator(codec):
    return ordered if codec == "bz2" else fingerprint


def _pin(raw, pin):
    if not isinstance(pin, str) or sha256(raw).hexdigest() != pin:
        raise ValueError("delta digest mismatch")


def _local(path, limit):
    if path.is_symlink() or not path.is_file():
        raise ValueError("expected local delta files")
    with path.open("rb") as stream:
        raw = stream.read(limit + 1)
    _require(0 < len(raw) <= limit)
    return raw


def de_control():
    """Independently fitted controls for the public nf-core test export only."""
    files = {"diagnostics": BUNDLED / "nf-core-diagnostics.tsv", "family": BUNDLED / "nf-core-family.txt"}
    _pin(_local(files["diagnostics"], 1 << 20), DEMO_DIAGNOSTICS)
    _pin(_local(files["family"], 1 << 20), DEMO_FAMILY)
    return files


def _remote(day, start, size, total):
    # The release date is the only variable URL component. Ranges disclose
    # access patterns. Require open mode and a deliberate host-side opt-in.
    from . import feed_sync, fetch
    if policy.current().mode != "open" or date.fromisoformat(day).isoformat() != day:
        raise ValueError("public range queries require open mode and a release date")
    url = feed_sync.ASSETS + day + "/radar.blocks"
    last = start + size - 1
    req = fetch.Request(url, "Biomount Radar", input_class="S2",
                        headers={"Range": f"bytes={start}-{last}"})
    try:
        with fetch.open_stream(req) as obj:
            if (obj.status != 206 or obj.headers.get("Content-Range") != f"bytes {start}-{last}/{total}"
                    or obj.headers.get("Content-Encoding", "identity") != "identity"
                    or obj.headers.get("Content-Length", str(size)) != str(size)):
                raise ValueError("server did not return the requested range")
            return obj.read(size + 1)
    except (OSError, HTTPException, policy.PolicyDenied) as exc:
        raise ValueError("public shard unavailable") from exc


def _catalog(day, folder, files):
    """Fetch fixed public assets. Ask for an index only after authenticating the catalog."""
    from . import feed_sync, fetch
    if policy.current().mode != "open" or date.fromisoformat(day).isoformat() != day:
        raise ValueError("public catalogs require open mode and a release date")
    for name, limit in files:
        req = fetch.Request(feed_sync.ASSETS + day + "/" + name, "Biomount Observatory", input_class="S0")
        try:
            with fetch.open_stream(req) as obj, (folder / name).open("xb") as dest:
                _require(obj.status == 200 and obj.headers.get("Content-Encoding", "identity") == "identity")
                size = obj.headers.get("Content-Length")
                _require(size is None or 0 < int(size) <= limit)
                while data := obj.read(1 << 18):
                    _require(dest.tell() + len(data) <= limit)
                    dest.write(data)
                _require(dest.tell() > 0 and (size is None or dest.tell() == int(size)))
        except (OSError, HTTPException, policy.PolicyDenied) as exc:
            raise ValueError("signed public radar catalog unavailable") from exc


def _page(data, codec, n, wanted=None):
    positions = range(n) if wanted is None else sorted(wanted)
    if codec in ("gzip", "bz2"):
        if codec == "bz2":
            try:
                import bz2
            except ImportError as exc:
                raise ValueError("the bundled catalog requires Python's standard bz2 module") from exc
            inflater = bz2.BZ2Decompressor()
        else:
            inflater = zlib.decompressobj(31)
        try:
            body = inflater.decompress(data, LIMIT + 1)
        except (zlib.error, OSError) as exc:
            raise ValueError("invalid compressed shard") from exc
        _require(inflater.eof and not inflater.unused_data and 0 < len(body) <= LIMIT)
        _require(body.startswith(b"[") and body.endswith(b"]"))
        chunks = body[1:-1].split(b",\n")
        if len(chunks) == n:
            return ((pos, _decode(chunks[pos])) for pos in positions)
        # Compact arrays without record separators also have an unambiguous order.
        rows = _decode(body)
        _require(isinstance(rows, list) and len(rows) == n)
        return ((pos, rows[pos]) for pos in positions)
    try:
        import pyarrow as pa
        from pyarrow import parquet as pq
    except ImportError as exc:
        raise ValueError("install biomount[columnar] for Parquet blocks") from exc
    # Only read the verified byte slice. No URL, file system or extension types from a study.
    f = pq.ParquetFile(io.BytesIO(data), thrift_string_size_limit=LIMIT, thrift_container_size_limit=4096)
    _require(f.metadata.num_rows == n and f.metadata.num_row_groups == 1
             and 0 < f.metadata.row_group(0).total_byte_size <= LIMIT
             and f.schema_arrow == pa.schema([("key", pa.string()), ("events", pa.binary())]))
    table = f.read(use_threads=False)
    keys, events = table["key"], table["events"]
    return ((pos, [keys[pos].as_py(), _decode(events[pos].as_py())]) for pos in positions)


def _find(buf, value):
    lo, hi = 0, len(buf) // 8
    while lo < hi:
        mid = (lo + hi) // 2
        item = U64.unpack_from(buf, mid * 8)[0]
        if item < value:
            lo = mid + 1
        elif item > value:
            hi = mid
        else:
            return mid
    return -1


def _native(path, codec):
    import ctypes as ct
    if not Path(path).is_file():
        raise ValueError("supply a trusted local kernel library")
    try:
        lib = ct.CDLL(str(Path(path).resolve()))
        find = lib.bm_radar_find
    except (AttributeError, OSError) as exc:
        raise ValueError("missing native radar lookup") from exc
    find.argtypes = [ct.c_void_p, ct.c_size_t, ct.c_uint64]
    find.restype = ct.c_int64

    def lookup(buf, value):
        # Retain the exported buffer across the call while ctypes releases the GIL.
        ref = ct.c_char.from_buffer(buf)
        result = find(ct.byref(ref), len(buf), value)
        _require(-1 <= result < len(buf) // 8)
        return result

    select = getattr(lib, "bm_radar_filter_v1", None)
    if select is None:
        return lookup, None
    select.argtypes = [ct.c_void_p, ct.c_size_t] * 4
    select.restype = ct.c_int64

    def candidates(buf, prefix, data, end, rows):
        # The mapping and read buffer stay borrowed throughout this call.
        # One triple per retained line. Limit output even for all-blank files.
        out = (ct.c_uint32 * (3 * min(rows, 32768)))()
        index, source = ct.c_char.from_buffer(buf), ct.c_char.from_buffer(data)
        if codec == "bz2":
            # The layout tag is outside the legacy prefix grammar. Older filters
            # return -1 and leave the entire block to the regular parser.
            prefix = b"\x01" + prefix
        n = select(ct.byref(index), len(buf), prefix, len(prefix), ct.byref(source), end, out, len(out))
        if n == -1:
            return None
        _require(0 <= 3 * n <= len(out))
        result = []
        for i in range(0, n * 3, 3):
            line, start, stop = out[i:i+3]
            _require(line < rows and start <= stop < end and data[stop] == 10
                     and (start == 0 or data[start-1] == 10)
                     and (not result or (line > result[-1][0] and start > result[-1][2])))
            result.append((line, start, stop))
        return result

    return lookup, candidates


class Shards:
    """Read the public index once. Verify each addressed page before decoding any result."""

    def __init__(self, root=None, *, expect=None, signature=None, trusted_root=None, remote=False,
                 max_age_days=None, native=None, public=None, clinvar_from=None):
        self.stack = ExitStack()
        with self.stack as stack:
            if public is not None:
                if root is not None or signature or not remote:
                    raise ValueError("a dated public catalog requires --allow-remote-ranges, without local shards")
                root = Path(stack.enter_context(tempfile.TemporaryDirectory()))
                _catalog(public, root, [("radar.json", LIMIT), ("radar.sigstore.json", feed_signature.LIMIT)])
                signature = root / "radar.sigstore.json"
            self._open(root, expect, signature, trusted_root, remote, max_age_days, native, public)
            self._select_window(clinvar_from)
            self.stack = stack.pop_all()

    def _select_window(self, baseline):
        clinical = self.report["coverage"].get("clinvar", {})
        dates = clinical.get("by_baseline", {})
        self.prefix = ""
        if not dates:
            if baseline is not None:
                raise ValueError("catalog has no selectable ClinVar baselines")
            return
        current, default = clinical.get("current"), clinical.get("default_baseline")
        _require(isinstance(dates, dict) and default in dates and isinstance(current, str)
                 and all(re.fullmatch(r"\d{4}-(0[1-9]|1[012])", d) for d in (*dates, current))
                 and all(d < current and type(n) is int and n > 0 for d, n in dates.items())
                 and sum(dates.values()) == clinical["records"])
        month = default if baseline is None else baseline
        if month not in dates:
            raise ValueError("choose a ClinVar baseline from " + ", ".join(sorted(dates)))
        self.prefix = "" if month == default else month + "|"
        self.report["clinvar_window"] = dict(baseline=month, current=current, records=dates[month])

    def _key(self, key):
        if "|" in key:
            raise ValueError("unexpected qualified radar key")
        return self.prefix + key if key.startswith(("VCV", "GRCh37:", "GRCh38:")) else key

    def possible_snv(self, pos):
        """The low 24 position bits are present in every ordered SNV index word."""
        if self.prefix_bits is None or self.codec != "bz2":
            return True
        tag = int(pos) & 0xFFFFFF
        return self.prefix_bits[tag >> 3] & (1 << (tag & 7))

    def contains(self, key):
        value = self.locate(self._key(key))
        # Large cohorts are mostly misses. A bit for each 24-bit bucket costs
        # 2 MiB and can only rule out misses. Every candidate still goes
        # through both the mapped index and the full key in its verified page.
        if self.prefix_bits is None:
            self.probes += 1
            if self.probes == 32768:
                bits = bytearray(1 << 21)
                for (item,) in U64.iter_unpack(self.buf):
                    tag = (item >> 4) & 0xFFFFFF
                    bits[tag >> 3] |= 1 << (tag & 7)
                self.prefix_bits = bits
        else:
            tag = (value >> 4) & 0xFFFFFF
            if not self.prefix_bits[tag >> 3] & (1 << (tag & 7)):
                return False
        return self.find(self.buf, value) >= 0

    def _open(self, root, expect, signature, trusted_root, remote, max_age_days, native, public):
        if root is None:
            if signature or trusted_root or expect is not None or remote:
                raise ValueError("supply a shard directory for external trust options")
            expect = BUNDLED_PIN
        folder = Path(root) if root is not None else BUNDLED
        if folder.is_symlink():
            raise ValueError("refusing linked shard directory")
        attached = folder / "radar.sigstore.json"
        if attached.exists() or attached.is_symlink():
            if attached.is_symlink() or signature and signature.resolve() != attached.resolve():
                raise ValueError("unexpected radar signature")
            signature = attached
        if (expect is None and not signature) or (trusted_root and not signature):
            raise ValueError("supply an independent manifest pin or signature")
        raw = _local(folder / "radar.json", LIMIT)
        if expect is not None:
            _pin(raw, expect)
        manifest = _decode(raw)
        _require(isinstance(manifest, dict) and raw == json_bytes(manifest))
        if signature:
            if trusted_root is None:
                trusted_root = BUNDLED / "trusted_root.json"
                _pin(_local(trusted_root, LIMIT), TRUST_ROOT)
            feed_signature.verify_observatory(manifest, signature, trusted_root)
        _require(set(manifest) == {"codec", "observed", "coverage", "inputs", "keys", "index_sha256", "blocks"}
                 and manifest["codec"] in ("gzip", "bz2", "parquet") and type(manifest["keys"]) is int
                 and 0 < manifest["keys"] <= INDEX_LIMIT // 8
                 and isinstance(manifest["inputs"], dict) and manifest["inputs"]
                 and isinstance(manifest["coverage"], dict) and manifest["coverage"]
                 and manifest["coverage"].keys() <= SOURCES
                 and all(isinstance(info, dict) and isinstance(info.get("scope"), str)
                         and info["scope"] and info["scope"].isprintable()
                         and type(info.get("records")) is int and info["records"] >= 0
                         for info in manifest["coverage"].values())
                 and isinstance(manifest["observed"], str))
        observed = date.fromisoformat(manifest["observed"])
        self.inputs = manifest["inputs"]
        self.temporary_removals = frozenset()
        notices = manifest["coverage"].get("retractions", {})
        contexts = [(info, field) for name, field in (("retractions.csv", "sha256"), ("observatory", "release_id"))
                    if isinstance(info := self.inputs.get(name), dict) and "temporary_removals" in info]
        if contexts or "temporary_removals" in notices:
            _require(len(contexts) == 1)
            source, field = contexts[0]
            ids = source["temporary_removals"]
            _require(isinstance(source.get(field), str) and re.fullmatch("[0-9a-f]{64}", source[field])
                     and isinstance(ids, list)
                     and all(isinstance(k, str) and re.fullmatch("[1-9][0-9]{0,11}", k) for k in ids)
                     and ids == sorted(set(ids)) and type(notices.get("temporary_removals")) is int
                     and len(ids) == notices["temporary_removals"])
            self.temporary_removals = frozenset(ids)
        self.publisher_date = None
        self.publisher_ids = False
        self.publisher_directions = False
        if "publisher_updates" in self.inputs:
            info = self.inputs["publisher_updates"]
            _require(isinstance(info, dict) and info.get("url") == "https://api.crossref.org/works"
                     and isinstance(info.get("sha256"), str) and re.fullmatch("[0-9a-f]{64}", info["sha256"])
                     and isinstance(info.get("observed"), str)
                     and date.fromisoformat(info["observed"]).isoformat() == info["observed"]
                     and date.fromisoformat(info["observed"]) <= observed)
            self.publisher_date = info["observed"]
            if "directions" in info:
                check = info["directions"]
                _require(isinstance(check, dict) and check.get("url") == info["url"]
                         and check.get("rule") == "publisher-direction-v1"
                         and isinstance(check.get("sha256"), str)
                         and re.fullmatch("[0-9a-f]{64}", check["sha256"]))
                self.publisher_directions = True
            if "identifiers" in info:
                mapping = info["identifiers"]
                _require(isinstance(mapping, dict)
                         and mapping.get("url") == "https://ftp.ncbi.nlm.nih.gov/pub/pmc/PMC-ids.csv.gz"
                         and all(isinstance(mapping.get(k), str) and re.fullmatch("[0-9a-f]{64}", mapping[k])
                                 for k in ("sha256", "archive_sha256")))
                self.publisher_ids = True
        clinical = manifest["coverage"].get("clinvar", {})
        self.months = clinical.get("history_months")
        if "history_months" in clinical:
            _require(radar_records.consecutive_months(self.months) and "by_baseline" not in clinical)
            for month in self.months:
                record = self.inputs.get(month)
                _require(isinstance(record, dict) and isinstance(record.get("archive_date"), str)
                         and record["archive_date"].startswith(month + "-")
                         and date.fromisoformat(record["archive_date"]).isoformat() == record["archive_date"]
                         and isinstance(record.get("sha256"), str)
                         and re.fullmatch("[0-9a-f]{64}", record["sha256"]))
            _require(self.inputs[self.months[-1]]["archive_date"] == manifest["observed"])
        _require(observed.isoformat() == manifest["observed"])
        if max_age_days is not None and not (type(max_age_days) is int
                                            and 0 <= (date.today() - observed).days <= max_age_days):
            raise ValueError("delta release is stale or future dated")
        self.blocks, self.ends = manifest["blocks"], []
        _require(isinstance(self.blocks, list) and 0 < len(self.blocks) <= 32768)
        total = count = 0
        for block in self.blocks:
            _require(isinstance(block, list) and len(block) == 4)
            offset, size, n, pin = block
            _require(all(type(x) is int for x in block[:3]) and offset == total and 0 < size <= LIMIT
                     and 0 < n <= 32768 and isinstance(pin, str) and re.fullmatch("[0-9a-f]{64}", pin))
            total += size
            count += n
            self.ends.append(count)
        _require(count == manifest["keys"])
        if public is not None:
            parent = self.inputs.get("observatory")
            if (manifest["observed"] != public or manifest["coverage"].keys() != SOURCES
                    or not isinstance(parent, dict) or parent.get("scope") != "full"
                    or parent.get("allele_projection") is not True or parent.get("current_events") is not True
                    or not re.fullmatch("[0-9a-f]{64}", str(parent.get("release_id")))):
                raise ValueError("wrong public radar observation or coverage")
            _catalog(public, folder, [("radar.idx", count * 8)])
        index = folder / "radar.idx"
        _require(not index.is_symlink() and index.is_file() and index.stat().st_size == count * 8)
        # Snapshot external mappings first. A later truncation of the source
        # cannot race binary search or invalidate a native buffer.
        self.buf = self.stack.enter_context(mmap.mmap(-1, count * 8))
        with index.open("rb") as f:
            _require(f.readinto(self.buf) == count * 8 and not f.read(1))
        _pin(self.buf, manifest["index_sha256"])
        previous = -1
        for (key,) in U64.iter_unpack(self.buf):
            _require(key > previous)
            previous = key
        self.codec = manifest["codec"]
        self.locate = locator(self.codec)
        self.find, self.candidates = _native(native, self.codec) if native else (_find, None)
        self.probes, self.prefix_bits = 0, None
        self.total, self.remote = total, remote
        if remote:
            if policy.current().mode != "open":
                raise ValueError("public range queries disabled in private and offline modes")
            # Multiple files in one scan may reference the same public page.
            # Never persist study access patterns or mix releases across scans.
            self.pages = OrderedDict()
            self.cached = 0
        else:
            path = folder / "radar.blocks"
            _require(not path.is_symlink() and path.is_file() and path.stat().st_size == total)
            self.file = self.stack.enter_context(path.open("rb"))
        self.report = dict(manifest_sha256=sha256(raw).hexdigest(), observed=manifest["observed"],
                           coverage=manifest["coverage"], trust="bundled" if root is None else
                           ("sigstore" if signature else "digest"), transport="range" if remote else "local",
                           index_bytes=count * 8, total_bytes=total, read_bytes=0, blocks_read=0,
                           blocks_total=len(self.blocks), codec=self.codec, native=bool(native))

    def _read(self, i, wanted=None):
        offset, size, count, pin = self.blocks[i]
        if self.remote and i in self.pages:
            raw = self.pages[i]
            self.pages.move_to_end(i)
        else:
            if self.remote:
                raw = _remote(self.report["observed"], offset, size, self.total)
            else:
                self.file.seek(offset)
                raw = self.file.read(size)
            _require(len(raw) == size)
            _pin(raw, pin)
            if self.remote:
                while self.cached + size > 16 << 20:
                    self.cached -= len(self.pages.popitem(last=False)[1])
                self.pages[i] = raw
                self.cached += size
            self.report["blocks_read"] += 1
            self.report["read_bytes"] += size
        rows = _page(raw, self.codec, count, wanted)
        start = self.ends[i] - count
        for pos, row in rows:
            _require(isinstance(row, list) and len(row) == 2)
            key, events = row
            _require(isinstance(key, str) and key.isprintable() and key and len(key) <= 1024
                     and self.locate(key) == U64.unpack_from(self.buf, (start + pos) * 8)[0]
                     and isinstance(events, list) and events)
            month, separator, suffix = key.partition("|")
            if separator:
                coverage = self.report["coverage"].get("clinvar", {})
                _require(month in coverage.get("by_baseline", {}) and month != coverage.get("default_baseline"))
            for item in events:
                _require(isinstance(item, dict) and item.get("source") in self.report["coverage"]
                         and (not separator or item["source"] == "clinvar")
                         and radar_records.valid_event(suffix if separator else key, item, self.months))
                if item.get("origin") == "crossref-publisher":
                    _require(self.publisher_date and item["date"] <= self.publisher_date)
                    _require("via" not in item or self.publisher_ids)
                    _require(item["kind"] != "notice_direction" or self.publisher_directions)
            yield key, events

    def lookup(self, keys):
        wanted, selected = {self._key(k): k for k in keys}, defaultdict(set)
        for key in wanted:
            i = self.find(self.buf, self.locate(key))
            if i >= 0:
                block = bisect_right(self.ends, i)
                selected[block].add(i - (self.ends[block - 1] if block else 0))
        # Even after an index hit, match the unabridged key before returning a record.
        return {wanted[k]: v for i in sorted(selected) for k, v in self._read(i, selected[i]) if k in wanted}

    def verify_all(self):
        previous = -1
        for i in range(len(self.blocks)):
            for key, _ in self._read(i):
                value = self.locate(key)
                _require(value > previous)
                previous = value
        return self.report

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.stack.close()
