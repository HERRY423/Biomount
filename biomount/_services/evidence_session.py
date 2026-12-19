"""Opt-in, host-owned observation sessions. Store bytes once and log every successful read."""

from contextvars import ContextVar
from datetime import date
import csv
import io
import json
import os
from pathlib import Path
import threading

from . import capture, claim_v3, execution
from .projects import json_bytes
from .readset import claim_id
from .recheck import _private_output
from .snapshots import digest, safe_path

_DECLARED = ContextVar("biomount_observation_dates", default=None)
_ACTIVE = ContextVar("biomount_active_session", default=None)
MAX_OBJECT = 64 << 20
MAX_TOTAL = 256 << 20
MAX_EVENTS = 4096
# Session planning has a separate, bounded envelope from a portable BCR.
MAX_NODES, MAX_CLAIMS, MAX_EDGES = 65_536, 32_768, 262_144
MAX_FACTS = 128 << 20
EVIDENCE_TYPES = ("observational", "experimental", "in_silico_prior")


def log_line(event):
    return (json.dumps(event, sort_keys=True, ensure_ascii=False, separators=(",", ":"), allow_nan=False) + "\n").encode()


def _bytes(path):
    path = Path(path)
    if path.is_symlink() or not path.is_file():
        raise ValueError("expected a regular source file")
    with path.open("rb") as src:
        data = src.read(MAX_OBJECT + 1)
    if not data or len(data) > MAX_OBJECT:
        raise ValueError("empty or oversized source")
    return data


def _write(path, raw):
    with os.fdopen(os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600), "wb") as stream:
        stream.write(raw)


def _day(value):
    if value is not None and (not isinstance(value, str) or date.fromisoformat(value).isoformat() != value):
        raise ValueError("expected YYYY-MM-DD")
    return value


class Expression:
    def __init__(self, owner, node):
        self.owner, self.node = owner, node

    def __bool__(self):
        raise TypeError("parenthesize comparisons, use &, |, ~ or session.merge")

    def __and__(self, other):
        return self.owner._join("all", self, other)

    def __or__(self, other):
        return self.owner._join("any", self, other)

    def __invert__(self):
        return self.owner._join("not", self)


class Field:
    """A composable, typed locator. Never resolve a Python attribute on captured data."""

    def __init__(self, owner, handle, path=()):
        self._owner, self.handle, self._path = owner, handle, path

    def __getitem__(self, name):
        return Field(self._owner, self.handle, (*self._path, name))

    def __getattr__(self, name):
        if name.startswith("_"):
            raise AttributeError(name)
        return self[name]

    def _ref(self):
        return {"handle": self.handle, "path": list(self._path)}

    def _test(self, op, value):
        return Expression(self._owner, dict(inputs=[self._ref()], op=op, value=value))

    def __eq__(self, other):
        return self._test("==", other)

    def __ne__(self, other):
        return self._test("!=", other)

    def __lt__(self, other):
        return self._test("<", other)

    def __le__(self, other):
        return self._test("<=", other)

    def __gt__(self, other):
        return self._test(">", other)

    def __ge__(self, other):
        return self._test(">=", other)

    def classify(self, *, supports, refutes, conflicts=()):
        """Declare exact labels. Unlisted and absent labels provide neither polarity."""
        if any(not isinstance(x, (list, tuple)) for x in (supports, refutes, conflicts)):
            raise ValueError("provide sequences of labels")
        return self._test("labels", [list(supports), list(refutes), list(conflicts)])

    def __bool__(self):
        raise TypeError("compare an observed field to a literal")


class Session:
    def __init__(self, name, *, root=None, public=False):
        self.name = claim_id(name)
        if type(public) is not bool:
            raise ValueError("expected a public flag")
        self.public = public
        self.root = Path(root if root is not None else name).absolute()
        self.lock = self.root / "biomount.lock"
        self.ledger = self.root / ".biomount/session.ledger"
        self.events, self.objects, self.roots, self.nodes = [], {}, {}, {}
        self._mutex = threading.Lock()
        self.reviewed, self._frames, self.priors = {}, {}, {}
        self._active = False
        self._total = 0
        self.receipt = None
        self.checks = []

    def __enter__(self):
        _private_output(self.lock)
        if self.root.is_symlink() or self.lock.exists() or self.lock.is_symlink() or _ACTIVE.get() is not None:
            raise ValueError("choose a fresh, non-nested evidence session")
        self.root.mkdir(mode=0o700, parents=True, exist_ok=True)
        self.ledger.parent.mkdir(mode=0o700)
        (self.ledger.parent / "objects").mkdir(mode=0o700)
        _write(self.ledger, b"")
        _write(self.ledger.parent / ".gitignore", b"*\n")
        self._token = _ACTIVE.set(self)
        self._active = True
        return self

    def __exit__(self, exc, value, tb):
        _ACTIVE.reset(self._token)
        with self._mutex:
            self._active = False
            if exc is not None:
                return
            from .session_review import seal
            self.receipt = seal(self)

    def _object(self, data):
        pin = digest(data)
        if pin not in self.objects:
            if not data or len(data) > MAX_OBJECT or self._total + len(data) > MAX_TOTAL:
                raise ValueError("observation budget exceeded")
            _write(safe_path(self.root.resolve(), ".biomount/objects/" + pin), data)
            self.objects[pin] = len(data)
            self._total += len(data)
        return pin

    def _append(self, kind, data, *, before=None, observed_on=None, retracted=None, **metadata):
        with self._mutex:
            if not self._active or len(self.events) >= MAX_EVENTS:
                raise ValueError("closed or full evidence session")
            if retracted is not None and type(retracted) is not bool:
                raise ValueError("expected explicit retraction state or unknown")
            if self.public and any(_restricted(kind, raw, metadata) for raw in (data, before) if raw is not None):
                raise ValueError("sample-derived data require a private session")
            handle = f"@e{len(self.events)+1}"
            record = dict(kind=kind, handle=handle, observed_on=_day(observed_on), retracted=retracted,
                          current=self._object(data), baseline=self._object(data if before is None else before),
                          previous=self.events[-1]["sha256"] if self.events else None, **metadata)
            event = {**record, "sha256": execution.digest(record)}
            encoded = log_line(event)
            if self.ledger.stat().st_size + len(encoded) > claim_v3.MAX_BYTES:
                raise ValueError("ledger exceeds 4 MiB")
            with self.ledger.open("ab") as stream:
                stream.write(encoded)
            self.events.append(event)
        return Field(self, handle)

    def bind_table(self, path, *, key, before=None, check_bh=False, where=None, observed_on=None,
                   retracted=None, identity=(), evidence_type=None):
        """Freeze both outputs. Identity columns must agree across matched rows."""
        def delimiter(file):
            return "," if Path(file).suffix.lower() == ".csv" else "\t"
        if before is not None and delimiter(before) != delimiter(path):
            raise ValueError("input delimiters differ")
        if evidence_type is not None and evidence_type not in EVIDENCE_TYPES:
            raise ValueError("invalid evidence type")
        return self._append("table", _bytes(path), before=_bytes(before) if before is not None else None,
                            key=key, where=where or {}, identity=list(identity), delimiter=delimiter(path),
                            check_bh=check_bh, observed_on=observed_on, retracted=retracted,
                            **({"evidence_type": evidence_type} if evidence_type else {}))

    def require_replication(self, table, *, donor, condition, model):
        """Reject an incompatible declared study design before sealing a lock."""
        self.checks.append(dict(check="replication", table=self._table_handle(table), donor=donor,
                                condition=condition, model=model))

    def require_concordance(self, left, right, **columns):
        """Check the signed directions of two declared matching contrasts."""
        self.checks.append(dict(check="direction", left=self._table_handle(left), right=self._table_handle(right),
                                **columns))

    def _table_handle(self, field):
        if not self._active or not isinstance(field, Field) or field._owner is not self or field._path:
            raise ValueError("select a table in this session")
        return field.handle

    def prior(self, action, field, *, model):
        """Link a model probability to a follow-up action, never to an observed truth bit."""
        if (not self._active or not isinstance(field, Field) or field._owner is not self or
                not isinstance(action, str) or action in self.priors):
            raise ValueError("expected a unique action and a prior field in this session")
        self.priors[action] = {"input": field._ref(), "model": model}

    def read_table(self, path, *, key, **options):
        """Read the archived bytes into pandas. The returned frame is a working copy."""
        import csv
        import io
        import weakref
        import pandas as pd
        ref = self.bind_table(path, key=key, **options)
        event = self.events[int(ref.handle[2:])-1]
        data = _bytes(safe_path(self.root.resolve(), ".biomount/objects/" + event["current"]))
        if digest(data) != event["current"]:
            raise ValueError("changed observation")
        dtype = {k: str for k in (key, *event["identity"], *event["where"])}
        header = next(csv.reader(io.StringIO(data.decode("utf-8-sig")), delimiter=event["delimiter"]))
        if len(set(header)) != len(header) or not set(dtype) <= set(header):
            raise ValueError("invalid working table header")
        missing = {k: ["", "NA", "na", "N/A", "n/a", "NaN", "nan", "null", "NULL", "."]
                   for k in header if k not in dtype}
        frame = pd.read_csv(io.BytesIO(data), sep=event["delimiter"], dtype=dtype,
                            keep_default_na=False, na_values=missing)
        for column, target in event["where"].items():
            frame = frame.loc[frame[column] == target]
        self._frames[id(frame)] = (weakref.ref(frame), ref.handle)
        return frame

    def evidence(self, frame):
        """Select the original observation, independent of subsequent edits to the frame."""
        pointer, handle = self._frames.get(id(frame), (None, None))
        if pointer is None or pointer() is not frame or not self._active:
            raise ValueError("expected a frame read in this session")
        return self[handle]

    def fields(self, handle, *, row=None, offset=0):
        from .session_proposals import fields
        return fields(self, handle, row=row, offset=offset)

    def propose(self, name, expression):
        """Preview the exact evidence and decision without registering a claim."""
        from .session_proposals import prepare
        return prepare(self, name, expression)

    def confirm(self, proposal, *, expect_proposal):
        """Commit a previously reviewed, independently pinned preview."""
        from .session_proposals import confirm
        return confirm(self, proposal, expect_proposal, "python")

    def bind_anndata(self, adata, *, columns, axis="var", key="feature_id", observed_on=None, retracted=None):
        """Capture the selected annotation frame and index, never the entire matrix."""
        if axis not in ("var", "obs") or not columns or not isinstance(columns, (list, tuple)):
            raise ValueError("select annotation columns on obs or var")
        if axis == "obs" and self.public:
            raise ValueError("sample annotations require a private session")
        frame = getattr(adata, axis).loc[:, list(columns)]
        data = frame.to_csv(sep="\t", index_label=key, lineterminator="\n").encode()
        return self._append("anndata-" + axis, data, key=key, where={}, identity=[], delimiter="\t",
                            check_bh=False, observed_on=observed_on, retracted=retracted)

    def attach(self, lock, handle, *, expect_lock):
        """Copy an immutable observation from an independently pinned session."""
        from .session_review import load
        prior = load(Path(lock), expect_lock)
        if self.public and not prior.config["public"]:
            raise ValueError("private source cannot be promoted by reference")
        event = prior.sources.events[handle]
        def read(which):
            data = _bytes(safe_path(prior.path.parent.resolve(), ".biomount/objects/" + event[which]))
            if digest(data) != event[which]:
                raise ValueError("source changed")
            return data
        return self._append(event["kind"], read("current"), before=read("baseline"),
                            **{k: v for k, v in event.items()
                               if k not in {"kind", "baseline", "current", "previous", "sha256", "handle"}})

    def query(self, name, *, observed_on=None, retracted=None, **kwargs):
        """Use the existing tool, including its mounted privacy and egress policy."""
        from .server import call_tool
        if _ACTIVE.get() is not self:
            raise ValueError("query outside active session")
        if name == "clinvar":
            name = "clinvar_search"
            if "variant" in kwargs:
                if "query" in kwargs:
                    raise ValueError("provide one query")
                kwargs["query"] = kwargs.pop("variant")
        token = _DECLARED.set({"observed_on": observed_on, "retracted": retracted})
        try:
            result = call_tool(name, kwargs, deadline=None)
        finally:
            _DECLARED.reset(token)
        if result.get("isError"):
            raise ValueError("query returned no usable evidence")
        return self[result["_meta"]["biomount/evidence"]["handle"]]

    def __getitem__(self, handle):
        if handle not in {e["handle"] for e in self.events}:
            raise KeyError("unknown evidence handle")
        return Field(self, handle)

    def _expr(self, arg):
        if not isinstance(arg, Expression) or arg.owner is not self or not self._active:
            raise ValueError("expected an expression from this active session")
        return arg.node

    def _join(self, op, *args):
        return Expression(self, {op: [self._expr(arg) for arg in args]})

    def merge(self, *args):
        """Join observations declared to assess one common proposition."""
        return self._join("merge", *args)

    def meta(self, *pairs, minimum, max_i2):
        """Fixed-effect inverse-variance mean with an explicit I² ceiling in percent."""
        refs = []
        for pair in pairs:
            if len(pair) != 2 or any(not isinstance(f, Field) or f._owner is not self for f in pair):
                raise ValueError("expected effect and standard error fields")
            refs.extend(f._ref() for f in pair)
        return Expression(self, dict(inputs=refs, op="meta", value=[minimum, max_i2]))

    def posterior(self, *factors, prior, minimum):
        """Bayes factors must refer to independent evidence under a common model."""
        if any(not isinstance(f, Field) or f._owner is not self for f in factors):
            raise ValueError("expected observed likelihood ratios")
        return Expression(self, dict(inputs=[f._ref() for f in factors], op="posterior", value=[prior, minimum]))

    def leave_one_out(self, *estimates, minimum):
        """Require every supplied omission estimate to exceed a threshold."""
        if len(estimates) < 2 or any(not isinstance(f, Field) or f._owner is not self for f in estimates):
            raise ValueError("expected at least two omission estimates")
        return self._join("all", *(f > minimum for f in estimates))

    def _compile(self, name, expression):
        nodes = {}
        if claim_id(name) in self.roots:
            raise ValueError("duplicate claim name")

        def intern(node, depth=1):
            if depth > claim_v3.MAX_DEPTH:
                raise ValueError("excessive expression depth")
            if "inputs" not in node:
                op, refs = next(iter(node.items()))
                node = {op: [intern(r, depth + 1) for r in refs]}
            key = claim_v3._intern({}, node)
            nodes[key] = node
            if len(nodes) > MAX_NODES:
                raise ValueError("excessive session graph")
            return key
        return intern(self._expr(expression)), nodes

    def _commit(self, name, root, nodes):
        if (not self._active or name in self.roots or len(self.roots) >= MAX_CLAIMS
                or len(self.nodes) + sum(k not in self.nodes for k in nodes) > MAX_NODES):
            raise ValueError("closed session, duplicate name or oversized claim graph")
        self.nodes.update(nodes)
        self.roots[name] = root

    def claim(self, name, expression):
        with self._mutex:
            self._commit(name, *self._compile(name, expression))


_PRIVATE_FLAGS = frozenset(("contains_sample_data", "contains_patient_data", "contains_personal_data"))


def _private_marker(obj):
    if isinstance(obj, list):
        return any(_private_marker(x) for x in obj)
    if isinstance(obj, dict):
        return any((k.strip().casefold() in _PRIVATE_FLAGS and v is not False) or _private_marker(v)
                   for k, v in obj.items())
    return False


def _restricted(kind, raw, metadata):
    if kind == "tool":
        return _private_marker(capture._json(raw))
    if kind == "anndata-obs":
        return True
    # A selector may hide a flagged row while the full bytes still enter the lock.
    with io.TextIOWrapper(io.BytesIO(raw), encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter=metadata["delimiter"], strict=True)
        indices = [i for i, h in enumerate(next(reader, [])) if h.strip().casefold() in _PRIVATE_FLAGS]
        return bool(indices) and any(i >= len(row) or row[i].strip().casefold() not in ("false", "0", "no")
                                     for row in reader for i in indices)


def record_tool(name, args, result):
    """Add a handle in MCP metadata only after a successful, authorized tool call."""
    active = _ACTIVE.get()
    if active is None or result.get("isError"):
        return result
    value = result["structuredContent"]
    meta = result.get("_meta", {})
    if _private_marker(value) or _private_marker(meta):
        if active.public:
            raise ValueError("sample-derived data require a private session")
        # Metadata may be transport-only. Keep this taint with the sealed bytes.
        value = {**value, "contains_sample_data": True}
    source = active._append("tool", json_bytes(value), tool=name, arguments_sha256=execution.digest(args),
                            **(_DECLARED.get() or {}))
    return {**result, "_meta": {**meta, "biomount/evidence": {
        "handle": source.handle, "sha256": digest(json_bytes(value))}}}


def table_session(*, name, table, key, row, tests, before=None, root=None, claim="result",
                  public=False, check_bh=False, observed_on=None, retracted=None,
                  preview=False, expect_proposal=None):
    """Small declarative bridge for R and workflow engines that already wrote a table."""
    if not isinstance(tests, list) or not tests or not isinstance(row, str):
        raise ValueError("supply a row and tests")
    from tempfile import TemporaryDirectory
    from .session_proposals import confirm
    if type(preview) is not bool or preview and expect_proposal is not None:
        raise ValueError("choose preview or confirmation")

    def check(folder, dry_run):
        with Session(name, root=folder, public=public) as owner:
            data = owner.bind_table(table, key=key, before=before, check_bh=check_bh,
                                    observed_on=observed_on, retracted=retracted)
            terms = [data[row][column]._test(op, value) for column, op, value in tests]
            expr = owner._join("all", *terms) if len(terms) > 1 else terms[0]
            if dry_run or expect_proposal is not None:
                proposal = owner.propose(claim, expr)
                if dry_run:
                    return proposal
                confirm(owner, proposal, expect_proposal, "table_bridge")
            else:
                owner.claim(claim, expr)
        return owner.receipt

    if preview or expect_proposal is not None:
        with TemporaryDirectory() as tmp:
            item = check(tmp, True)
        if preview:
            return item
        if expect_proposal != item["proposal_sha256"]:
            raise ValueError("reviewed table or proposed check changed")
    return check(root, False)


def command(argv):
    import argparse
    from . import claims
    parser = argparse.ArgumentParser(prog="bm lock", allow_abbrev=False, description=table_session.__doc__)
    parser.add_argument("--session", dest="name", required=True)
    for key in ("table", "key", "row", "root", "before", "observed_on"):
        parser.add_argument("--" + key.replace("_","-"), required=key in ("table","key","row"))
    parser.add_argument("--test", nargs=3, action="append", required=True, metavar=("COLUMN","OP","VALUE"))
    parser.add_argument("--claim", default="result")
    parser.add_argument("--check-bh", action="store_true")
    parser.add_argument("--public-table", dest="public", action="store_true")
    args = vars(parser.parse_args(argv))
    tests = []
    for column, op, value in args.pop("test"):
        try:
            value = claims._decode(value.encode())
        except json.JSONDecodeError:
            pass
        tests.append((column,op,value))
    print(json.dumps(table_session(tests=tests, **args)))
    return 0
