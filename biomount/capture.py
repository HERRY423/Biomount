"""Draft explicit claims from local documents and a pinned snapshot. Never issue a citation."""

import argparse
from bisect import bisect_left
from collections import Counter
from contextlib import contextmanager
import csv
import hashlib
import io
from itertools import islice
import json
import math
import os
from pathlib import Path
import re
import tempfile

from . import claims, observations, readset, row_evidence
from .discovery import bounded
from .projects import json_bytes
from .recheck import _private_output
from .snapshots import Snapshot, digest

FORMAT = "biomount.claim-draft.v1"
OBSERVED = "biomount.observed.v1"
# Keep the event replay budget in sync with rust/mcpfs/vfs/src/observed.rs.
BASE_RANGES, SHARED_RANGES, HANDLE_RANGES = 32, 16384, 4096
HEX = re.compile("[a-f0-9]{64}")
ROW = re.compile(r"/clinvar_variants/rows/(0|[1-9][0-9]*)/([^/]+)")


def _invalid_number(_):
    raise ValueError("non-finite JSON number")


def _json(data):
    return json.loads(data, object_pairs_hook=claims._unique, parse_float=claims.parse_float,
                      parse_constant=_invalid_number)


def _publish(path, value):
    # Publish a completed file without replacing an existing input or following a link.
    path = Path(path)
    _private_output(path)
    path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        stage = Path(tmp) / "artifact"
        with stage.open("xb") as stream:
            stage.chmod(0o600)
            stream.write(json_bytes(value))
            stream.flush()
            os.fsync(stream.fileno())
        os.link(stage, path)


def _check_receipt(path, value):
    """Incoming receipts are comparison bytes only. Never act on their paths or commands."""
    if path.is_symlink() or not path.is_file():
        raise ValueError("supply a regular receipt file")
    raw = json_bytes(value)
    with path.open("rb") as stream:
        if stream.read(len(raw) + 1) != raw:
            raise ValueError("receipt differs from the full local replay")


def _events(raw):
    """Fold a pinned prefix of the VFS event stream into the existing observation view."""
    resources, tools = {}, []
    extra_ranges = 0
    if not raw.endswith(b"\n"):
        raise ValueError("incomplete VFS event")
    for seq, line in enumerate(io.BytesIO(raw)):
        item = _json(line)
        if (len(line) > 4096 or not isinstance(item, dict) or type(item.get("seq")) is not int
                or item.pop("seq") != seq):
            raise ValueError("missing or reordered VFS events")
        event = item.pop("event", None)
        if seq == 0:
            if event != "start" or item != {"format": OBSERVED, "scope": "vfs_calls_only"}:
                raise ValueError("invalid VFS event header")
        elif event == "open" and set(item) == {"resource"}:
            row = item["resource"]
            if (not isinstance(row, dict) or type(row.get("fh")) is not int or row["fh"] in resources
                    or row.get("state") != "open" or row.get("ranges") != [] or row.get("released") is not False
                    or type(row.get("size")) is not int):
                raise ValueError("invalid VFS open")
            resources[row["fh"]] = row
        elif event == "tool" and set(item) == {"tool"}:
            tools.append(item["tool"])
        elif event in ("read", "release"):
            handle = item.pop("fh", None)
            if type(handle) is not int or handle not in resources or resources[handle]["released"]:
                raise ValueError("unknown or released VFS handle")
            row = resources[handle]
            if event == "release" and not item:
                row["released"] = True
                continue
            start, length = item.get("offset"), item.get("length")
            if (event != "read" or set(item) != {"offset", "length"} or type(start) is not int
                    or type(length) is not int or start < 0 or not 0 < length <= row["size"] - start):
                raise ValueError("invalid VFS read")
            # The intervals are sorted and disjoint. Merge only those touched
            # by this read, including exact adjacency on either side.
            ranges, end = row["ranges"], start + length
            first = bisect_left(ranges, [start])
            if first and ranges[first - 1][1] >= start:
                first -= 1
            last = bisect_left(ranges, [end + 1], first)
            if first < last:
                start, end = min(start, ranges[first][0]), max(end, ranges[last - 1][1])
            extra_ranges -= max(0, len(ranges) - BASE_RANGES)
            ranges[first:last] = [[start, end]]
            extra_ranges += max(0, len(ranges) - BASE_RANGES)
            if len(ranges) > HANDLE_RANGES or extra_ranges > SHARED_RANGES:
                raise ValueError("VFS coverage overflow")
            row["state"] = "byte_complete" if ranges == [[0, row["size"]]] else "observed_partial"
        else:
            raise ValueError("unknown or truncated VFS event")
    return dict(format=OBSERVED, scope="vfs_calls_only", resources=[resources[k] for k in sorted(resources)],
                tools=tools, truncated=False, dropped_resources=0, dropped_tools=0)


def _journal(raw):
    log = _events(raw) if raw.startswith(b'{"event":"start",') else _json(raw)
    if isinstance(log, dict) and log.get("format") == "biomount.capture.v1":
        # A trace alone has no observation window. Never discard a truncation
        # flag or a missing side of the window while selecting the VFS fields.
        hashes = {"start_sha256", "observations_sha256"}
        required = hashes | {"format", "status", "resources", "tools", "artifacts"}
        if (not required <= log.keys() <= required | {"nextflow"} or log["status"] != "observed"
                or any(not isinstance(log[k], str) or not HEX.fullmatch(log[k]) for k in hashes)):
            raise ValueError("invalid observation window")
        log = dict(format=OBSERVED, scope="vfs_calls_only", resources=log["resources"], tools=log["tools"],
                   truncated=False, dropped_resources=0, dropped_tools=0)
    keys = {"format", "scope", "resources", "tools", "truncated", "dropped_resources", "dropped_tools"}
    if (not isinstance(log, dict) or set(log) != keys or log["format"] != OBSERVED
            or log["scope"] != "vfs_calls_only" or log["truncated"] is not False
            or any(type(log[k]) is not int or log[k] != 0 for k in ("dropped_resources", "dropped_tools"))
            or any(not isinstance(log[k], list) or len(log[k]) > 100000 for k in ("resources", "tools"))):
        raise ValueError("invalid or truncated VFS observations")
    handles = set()
    for group in ("resources", "tools"):
        for item in log[group]:
            if (not isinstance(item, dict) or type(item.get("fh")) is not int
                    or not 0 < item["fh"] < 2**64 or item["fh"] in handles):
                raise ValueError("invalid or duplicate resource handle")
            if group == "tools":
                # A tool descriptor may receive many RUN calls. Keep their order,
                # including identical requests, without merging the observations.
                hashes = {"name_sha256", "input_sha256", "output_sha256"}
                if set(item) != hashes | {"fh", "status"} or item["status"] not in ("json", "text", "error"):
                    raise ValueError("invalid tool observation")
            else:
                handles.add(item["fh"])
                fields = {"fh", "scope", "state", "size", "ranges", "released"}
                scope, size, ranges = item.get("scope"), item.get("size"), item.get("ranges")
                hashes = {"uri_sha256", "sha256"} if scope == "vfs_bytes" else {"projection_id"}
                if (set(item) != fields | hashes or scope not in ("vfs_bytes", "open_only", "paged_bytes")
                        or type(item["released"]) is not bool or type(size) is not int or not 0 <= size < 2**64
                        or not isinstance(ranges, list) or len(ranges) > 65536 or (scope == "open_only" and ranges)):
                    raise ValueError("invalid VFS resource")
                end = -1
                for span in ranges:
                    if (not isinstance(span, list) or len(span) != 2 or any(type(n) is not int for n in span)
                            or not end < span[0] < span[1] <= size):
                        raise ValueError("invalid VFS interval")
                    end = span[1]
                state = "open" if not ranges else "byte_complete" if ranges == [[0, size]] else "observed_partial"
                if item["state"] != state:
                    raise ValueError("inconsistent VFS coverage")
            if any(not isinstance(item.get(k), str) or not HEX.fullmatch(item[k]) for k in hashes):
                raise ValueError("invalid observation digest")
    return log


def _observed(snapshot, selected, path, expect):
    raw = bounded(path)
    if digest(raw) != expect:
        raise ValueError("observation export digest mismatch")
    log = _journal(raw)
    # Validate the whole exported resource set, including records other than the target.
    files = {digest(uri["uri"].encode()): uri["name"] for uri in snapshot.list_resources()}
    # A dynamic mount shortens gene URIs. A matching path is only a hint:
    # require the selected snapshot's exact length AND verified content hash.
    files.update({digest(("bio://" + name).encode()): name
                  for name in snapshot.files if name.startswith("gene/")})
    matching, partial, checked = [], [], {}
    for item in log["resources"]:
        if not item["released"]:
            raise ValueError("resource is still in use")
        if item["scope"] != "vfs_bytes":
            continue  # A projection ID alone cannot identify a particular snapshot record.
        name = files.get(item["uri_sha256"])
        if not name:
            raise ValueError("observation URI outside pinned snapshot")
        if name not in checked:
            data = snapshot.read(name)[1]
            checked[name] = len(data), digest(data)
        if checked[name] != (item["size"], item["sha256"]):
            raise ValueError("observation does not match frozen bytes")
        if name == selected and item["ranges"]:
            (matching if item["state"] == "byte_complete" else partial).append(item["fh"])
    if not matching and not partial:
        raise ValueError("no observed bytes for the selected resource")
    return {"observations_sha256": expect, "handles": matching, "partial_handles": partial,
            "scope": "vfs_bytes" if matching else "observed_partial"}


def _source(path):
    raw = bounded(path)
    if path.suffix.lower() == ".md":
        cells = [raw.decode("utf-8")]
    elif path.suffix.lower() == ".ipynb":
        book = _json(raw)
        if not isinstance(book, dict) or book.get("nbformat") != 4 or not isinstance(book.get("cells"), list):
            raise ValueError("expected a v4 notebook")
        cells = []
        for cell in book["cells"]:
            if not isinstance(cell, dict) or cell.get("cell_type") not in ("code", "markdown", "raw"):
                raise ValueError("invalid notebook cell")
            text = cell.get("source")
            if isinstance(text, list) and all(isinstance(s, str) for s in text):
                text = "".join(text)
            if not isinstance(text, str):
                raise ValueError("invalid notebook source")
            cells.append(text)
    else:
        raise ValueError("expected a local .md or .ipynb")
    return digest(raw), "\n".join(cells)


def _mentions(snapshot, text):
    # Tokenise source once. Never execute cells, follow links, or infer a threshold from prose.
    tokens = {m.group().rstrip(".:") for m in re.finditer(r"(?<![\w.:-])[A-Za-z0-9][A-Za-z0-9_:.-]*", text)}
    pmids = set(re.findall(r"\bPMID:\s*([1-9][0-9]*)\b", text))
    for path in snapshot.manifest["evidence"]:
        record = _json(snapshot.read(path)[1])
        gene = record.get("gene") or {}
        for name in ("symbol", "hgnc_id", "ensembl_gene_id"):
            if isinstance(gene, dict) and gene.get(name) in tokens:
                yield path, "/gene/" + name
        for n, row in enumerate((record.get("clinvar_variants") or {}).get("rows") or []):
            vid = row.get("variation_id")
            if type(vid) is int and vid > 0 and f"VCV{vid:09d}" in tokens:
                yield path, f"/clinvar_variants/rows/{n}/variation_id"
            if row.get("vcv") in tokens:
                yield path, f"/clinvar_variants/rows/{n}/vcv"
            if row.get("vrs_id") in tokens:
                yield path, f"/clinvar_variants/rows/{n}/vrs_id"
        for n, row in enumerate(record.get("results") or []):
            if isinstance(row, dict) and row.get("vrs_id") in tokens:
                yield path, f"/results/{n}/vrs_id"
        for n, paper in enumerate(record.get("papers") or []):
            if str(paper.get("pmid")) in pmids:
                yield path, f"/papers/{n}/pmid"


def _table_mentions(snapshot, text):
    """Recognise only a literal frozen table path with its complete key on one line."""
    for line in text.splitlines():
        fields = line.split()
        if (not fields or fields[0] not in snapshot.files or not fields[0].endswith(".tsv")
                or not fields[0].startswith(("transcriptome/", "spatial/"))):
            continue
        parts = [token.partition("=") for token in fields[1:]]
        if not parts or any(not sep for _, sep, _ in parts):
            continue
        keys = {key: value for key, _, value in parts}
        if len(keys) != len(parts):
            raise ValueError("duplicate table key")
        column = keys.pop("column", None)
        yield fields[0], keys, column


def _predicate(rule, value, selector):
    if (not isinstance(rule, dict) or set(rule) != {"op", "value"}
            or not isinstance(rule["op"], str) or rule["op"] not in claims.OPS):
        raise ValueError("predicate requires an explicit op and value")
    op, target = rule["op"], rule["value"]
    values = target if op == "in" else [target]
    if not isinstance(values, list) or not values:
        raise ValueError("expected a nonempty list for in")
    for expected in values:
        if type(value) in (int, float):
            if (type(expected) not in (int, float) or type(expected) is int and abs(expected) > 2**53
                    or not math.isfinite(expected)):
                raise ValueError("expected a numeric threshold")
        elif type(value) not in (bool, str) or type(value) is not type(expected) or op not in ("==", "!=", "in"):
            raise ValueError("predicate requires a comparable, present scalar field")
        if selector:
            row_evidence.predicate({"op": {"==": "eq", "!=": "ne", "<": "lt", "<=": "le",
                                          ">": "gt", ">=": "ge", "in": "eq"}[op],
                                    "column": selector["column"], "value": expected})


def _term(record, desc, rule, value):
    pointer, selector = desc["pointer"], desc.get("selector")
    clinical = ROW.fullmatch(pointer or "")
    freq = re.fullmatch("/population_frequency/(exome|genome|combined)/af", pointer or "")
    term = {"record": desc["path"], **rule}
    if clinical:
        rows = record["clinvar_variants"]["rows"]
        row = rows[int(clinical[1])]
        vid = row.get("variation_id")
        field = next((k for k, v in observations.CLINVAR_COLUMNS.items() if v == clinical[2]), None)
        if field not in claims.VALID:
            return
        if (not vid or sum(r.get("variation_id") == vid for r in rows) != 1
                or row.get("assembly") != desc["assembly"]):
            raise ValueError("ambiguous ClinVar key or mismatched assembly")
        term.update(field=field, variation_id=vid)
    elif freq:
        term.update(field=claims.AF, stratum="joint" if freq[1] == "combined" else freq[1])
    elif selector and selector["field"] == claims.RNA:
        field = next((k for k, v in claims.RNA_COLUMNS.items() if v == selector["column"]), None)
        design = record.get("design") or {}
        engine = design.get("engine")
        if not engine and design.get("test") == "two-sided label permutation":
            engine = "permutation"
        if not field or not engine or (selector["column"] == "delta_log2_cpm" and engine != "permutation"
                                       or selector["column"] == "log2_fold_change" and engine == "permutation"):
            return
        term.update(field=field, engine=engine, **selector["row"])
    else:
        return
    claims._validate(term)
    if not claims.VALID[term["field"]](value):
        raise ValueError("invalid measured field")
    return term


def _selection(snapshot, path, pointer, row, column, private):
    if row is not None and column and pointer is None:
        path, selector = row_evidence.from_path(path, row, column)
    elif pointer and row is None and column is None:
        path, selector = snapshot.evidence_path(path), None
    else:
        raise ValueError("select --pointer or an exact --row with --column")
    return readset.selection(snapshot, path, pointer, private=private, selector=selector)


def _matches(mentions, tables, path, parent, pointer, row, column):
    if row is not None:
        return any(p == path and keys == row and col in (None, column) for p, keys, col in tables)
    prefix = re.match(r"/(?:clinvar_variants/rows|papers|results)/[0-9]+/", pointer)
    return any(p == parent and (not prefix or key.startswith(prefix[0])) for p, key in mentions)


def draft(snapshot, *, source=None, path=None, pointer=None, row=None, column=None, claim=None,
          predicate=None, observed=None, expect_observed=None):
    snapshot.verify()
    private = snapshot.contains_sample_data or _json(snapshot.read("project.json")[1]).get("privacy") == "private"
    out = {"format": FORMAT, "status": "draft", "snapshot_id": snapshot.id, "contains_sample_data": private,
           "human_review_required": True, "human_endorsed": False, "machine_grounded": False, "candidates": []}
    mentions, tables = [], []
    if source:
        out["source_sha256"], text = _source(Path(source))
        mentions = list(islice(_mentions(snapshot, text), 513))
        tables = list(islice(_table_mentions(snapshot, text), 513))
        if len(mentions) + len(tables) > 512:
            raise ValueError("too many candidates, narrow the source document")
    if path is None:
        if not source or any(v is not None for v in (pointer, row, column, claim, predicate, observed, expect_observed)):
            raise ValueError("supply a document alone or an explicit --path with a claim and predicate")
        for record, key in mentions:
            desc, _ = readset.selection(snapshot, record, key, private=private)
            out["candidates"].append({"selection": desc, "kind": "identifier_mention"})
        for table, keys, col in tables:
            record, selector = row_evidence.from_path(table, keys, col)
            desc, _ = readset.selection(snapshot, record, selector=selector, private=private)
            out["candidates"].append({"selection": desc, "kind": "row_mention"})
        return out

    readset.claim_id(claim)
    if (observed is None) != (expect_observed is None):
        raise ValueError("pair --observed with --expect-observed")
    desc, block = _selection(snapshot, path, pointer, row, column, private)
    parent = snapshot.evidence_path(desc["path"])
    if source and not _matches(mentions, tables, path, parent, pointer, row, column):
        raise ValueError("source lacks the exact selected record or row identifier")
    value = _json(block)
    _predicate(predicate, value, desc.get("selector"))
    item = {"selection": desc, "kind": "explicit_selection", "claim": claim, "predicate": predicate}
    if observed is not None:
        item["observed"] = _observed(snapshot, path if row is not None else parent, Path(observed), expect_observed)
    # Check the same typed constraints for private candidates, but only persist redacted fields.
    term_desc = {**desc, "path": parent}
    if row is not None:
        term_desc["selector"] = {**desc["selector"], "row": row}
    term = _term(_json(snapshot.read(parent)[1]), term_desc, predicate, value)
    if private:
        item.update(claim=digest(claim.encode()), predicate={"sha256": digest(json_bytes(predicate))})
        if pointer:
            desc["pointer_sha256"] = digest(desc.pop("pointer").encode())
    elif term:
        item["v2_term"] = term
    out["candidates"].append(item)
    return out


def compile_draft(path, baseline, expect):
    """Turn one explicitly pinned public draft into rules after a fresh selection."""
    from . import claim_v3
    raw = bounded(path)
    if digest(raw) != expect or not baseline:
        raise ValueError("draft compilation requires its reviewed SHA-256 and --baseline")
    doc = _json(raw)
    if (doc.get("format") != FORMAT or doc.get("status") != "draft" or doc["contains_sample_data"] is not False
            or doc["human_review_required"] is not True or doc["human_endorsed"] is not False
            or doc["machine_grounded"] is not False or len(doc["candidates"]) != 1):
        raise ValueError("expected one public, unendorsed draft selection")
    item, = doc["candidates"]
    desc = item["selection"]
    if item.get("kind") != "explicit_selection" or "v2_term" not in item:
        raise ValueError("an identifier mention cannot define a rule")
    snap = Snapshot(baseline, doc["snapshot_id"])
    if snap.manifest.get("execution", {}).get("mode") == "private":
        raise ValueError("private drafts cannot be exported as rules")
    if desc.get("selector"):
        sel = desc["selector"]
        loc = dict(path=desc["path"].rpartition("/")[0] + "/" + row_evidence.TABLES[sel["field"]][0],
                   row=sel["row"], column=sel["column"])
    else:
        loc = dict(path=desc["path"], pointer=desc["pointer"])
    fresh = draft(snap, claim=item["claim"], predicate=item["predicate"], **loc)["candidates"][0]
    if json_bytes(fresh) != json_bytes({k: v for k, v in item.items() if k != "observed"}):
        raise ValueError("draft selection differs from the snapshot")
    # The observation history never becomes a citation. Evaluation acquires its own ReadSets.
    rule = {"id": fresh["claim"], "all": [fresh["v2_term"]]}
    return claim_v3.migrate(json_bytes({"format": claims.FORMAT, "claims": [rule]}))


def command(argv):
    parser = argparse.ArgumentParser(prog="bm claim draft", description=__doc__, allow_abbrev=False)
    parser.add_argument("source", nargs="?", type=Path, help="local .md or .ipynb (never executed)")
    parser.add_argument("--snapshot", required=True, type=Path)
    parser.add_argument("--expect", required=True, help="trusted snapshot ID")
    parser.add_argument("--out", type=Path, required=True, help="new draft file outside the snapshot")
    parser.add_argument("--path", help="frozen JSON or TSV path")
    parser.add_argument("--pointer")
    parser.add_argument("--row", type=_json)
    parser.add_argument("--column")
    parser.add_argument("--claim")
    parser.add_argument("--predicate", type=_json, help='JSON comparison, e.g. {"op":"<","value":2}')
    parser.add_argument("--observed", type=Path)
    parser.add_argument("--expect-observed", help="trusted SHA-256 of the complete observation export")
    args = vars(parser.parse_args(argv))
    output = args.pop("out")
    snap = Snapshot(args.pop("snapshot"), args.pop("expect"))
    result = draft(snap, **args)
    _publish(output, result)
    print(digest(json_bytes(result)))
    return 0


class _Session:
    def __init__(self):
        self.paths = []
        self.receipt = None

    def artifact(self, path):
        """Register a local output path and return it unchanged for savefig/to_parquet."""
        item = Path(path).absolute()
        if item.exists() or item.is_symlink() or item in self.paths:
            raise ValueError("register a new, distinct artifact before writing it")
        self.paths.append(item.absolute())
        return path


def _hash_artifact(path):
    from hashlib import sha256
    if path.is_symlink() or not path.is_file():
        raise ValueError("missing or non-regular session output")
    h = sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
        return {"sha256": h.hexdigest(), "size": stream.tell()}


def _trace(path):
    h = hashlib.sha256()

    def lines(stream):
        first = True
        while raw := stream.readline((1 << 20) + 1):
            if len(raw) > 1 << 20 or stream.tell() > 256 << 20:
                raise ValueError("oversized trace")
            h.update(raw)
            yield raw.decode("utf-8-sig" if first else "utf-8")
            first = False

    tasks, seen, failures, repeats = [], set(), set(), 0
    try:
        with Path(path).open("rb") as stream:
            source = lines(stream)
            header = next(source, "")
            if ("\t" in header) == ("," in header):
                raise ValueError("expected one Nextflow trace separator in the header")
            separator = "\t" if "\t" in header else ","
            names = next(csv.reader([header], delimiter=separator, strict=True))
            if (not all(names) or len(set(names)) != len(names)
                    or not {"task_id", "hash", "name", "status", "exit"} <= set(names)):
                raise ValueError("expected standard Nextflow trace columns")
            for fields in csv.reader(source, delimiter=separator, strict=True):
                if len(tasks) >= 1000000 or len(fields) != len(names):
                    raise ValueError("invalid or oversized Nextflow trace")
                task = dict(zip(names, fields))
                ident, attempt = task["task_id"], task.get("attempt", "1")
                state, code = task["status"], task["exit"]
                if (not all(re.fullmatch("[1-9][0-9]{0,15}", v) for v in (ident, attempt))
                        or (ident, attempt) in seen or not task["name"].strip()
                        or not re.fullmatch(r"[a-f0-9]{2}/[a-f0-9]{6,64}", task["hash"])
                        or state not in ("COMPLETED", "CACHED", "FAILED", "ABORTED", "RUNNING", "SUBMITTED", "PENDING")
                        or (code != "0" if state in ("COMPLETED", "CACHED") else
                            not re.fullmatch(r"-|-?[1-9][0-9]{0,9}", code))):
                    raise ValueError("invalid Nextflow task, attempt, status or exit code")
                seen.add((ident, attempt))
                name = digest(task["name"].encode())
                if name in failures:
                    repeats += 1
                    failures.remove(name)
                if state == "FAILED":
                    failures.add(name)
                tasks.append({"status": state, "task_sha256": digest(json_bytes(
                    [ident, attempt, task["hash"], task["name"]]))})
    except csv.Error as exc:
        raise ValueError("invalid Nextflow trace data") from exc
    if not tasks:
        raise ValueError("empty Nextflow trace")
    return {"sha256": h.hexdigest(), "tasks": tasks, "attribution": "unassigned",
            "counts": dict(Counter(t["status"] for t in tasks)), "same_name_after_failure": repeats}


@contextmanager
def session(*, out=None, observed=None, trace=None):
    """Record registered output hashes and an optional VFS window. Does not infer causation."""
    capture = _Session()
    if observed:
        start = bounded(Path(observed))
        initial = _journal(start)
    yield capture
    result = {"format": "biomount.capture.v1", "status": "observed",
              "artifacts": [_hash_artifact(p) for p in capture.paths]}
    if trace is not None:
        result["nextflow"] = _trace(trace)
    if observed:
        end = bounded(Path(observed))
        final = _journal(end)
        if start.startswith(b'{"event":"start",') and not end.startswith(start):
            raise ValueError("VFS event prefix changed during the session")
        for group in ("resources", "tools"):
            n = len(initial[group])
            if final[group][:n] != initial[group]:
                raise ValueError("VFS observations changed or reset during the session")
            result[group] = final[group][n:]
        result.update(start_sha256=digest(start), observations_sha256=digest(end))
    if out is not None:
        _publish(out, result)
    capture.receipt = result
