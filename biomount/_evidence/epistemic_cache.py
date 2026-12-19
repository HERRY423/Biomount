"""Local content-addressed cache for planning against an explicitly pinned public edition.

Nothing in this store authenticates a new lock or signs a result. Receipt export
and verification always use the normal readers, independently of this module.
"""

from collections import OrderedDict
from copy import deepcopy
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import re
import sqlite3

from . import belnap, evaluator, execution, predicate_core
from .belnap import Truth
from .native_graph import COMPARISONS, IntervalIndex
from .observation_actions import PROBABILITY
from .storage import _private_output

DB_ID = 0x424D4543
MAX_RECORD = 256 << 20
ORDER = COMPARISONS[2:]
PAGE_SIZE = 64
MAX_PRELOAD_FIELDS = 65_536
MAX_PRELOAD_BYTES = 64 << 20


def _pages(bits):
    return [_bytes(bits[i:i + PAGE_SIZE]) for i in range(0, len(bits), PAGE_SIZE)]


def _layout(view):
    # Traverse the original topological order. JSON object keys in a
    # snapshot are sorted by hash and would scatter adjacent observations.
    return [k for k, (op, _) in view.plan.items() if op == "predicate"]


def _bytes(obj):
    return json.dumps(obj, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def _digest(raw):
    return sha256(raw).hexdigest()


def _pin(key):
    if not isinstance(key, str) or not re.fullmatch("[0-9a-f]{64}", key):
        raise ValueError("provide an independent cache snapshot SHA-256")
    return key


def _tree(leaves):
    """Return a Merkle root and an inclusion branch for each field."""
    layers = [leaves]
    while len(layers[-1]) > 1:
        prev = layers[-1]
        layers.append([execution.digest([prev[i], prev[min(i+1, len(prev)-1)]])
                       for i in range(0, len(prev), 2)])

    def branch(i):
        siblings = []
        for level in layers[:-1]:
            siblings.append([i % 2, level[min(i ^ 1, len(level)-1)]])
            i //= 2
        return siblings

    return (layers[-1][0] if leaves else execution.digest([])), branch


def _implies(op, x, state, query, y):
    """Prove an upper/lower bound by containment, including open endpoints."""
    if op not in ORDER or query not in ORDER or state not in (1, 2):
        return 0
    upper = op.startswith("<") == (state == 1)
    strict = (len(op) == 1) == (state == 1)
    positive = query.startswith("<") == upper
    target_strict = (len(query) == 1) == positive
    if (x < y if upper else x > y) or (x == y and (strict or not target_strict)):
        return 1 if positive else 2
    return 0


def _term(op, target):
    # Numeric JSON literals 1 and 1.0 denote the same comparison. True does not.
    if type(target) in (int, float):
        target = 0.0 if target == 0 else float(target)
    if op == "between":
        target = [float(x) for x in target]
    if op == "in":
        target = sorted(target)
    if op == "labels":
        target = [sorted(group) for group in target]
    return execution.digest([op, target])


def _verified_value(raw, pin):
    if not isinstance(raw, bytes) or len(raw) > MAX_RECORD or _digest(raw) != _pin(pin):
        raise ValueError("changed cache object")
    return json.loads(raw)


def _resident_fields(db, root):
    """Authenticate the complete ordered field index before decoding any bucket."""
    rows, leaves, size = [], [], 0
    query = ("SELECT f.slot,f.pin,f.proof,b.raw FROM fields f LEFT JOIN blobs b ON f.pin=b.pin "
             "WHERE f.root=? ORDER BY f.slot")
    try:
        for slot, pin, proof, raw in db.execute(query, (root,)):
            if not isinstance(raw, bytes) or not isinstance(proof, bytes) or len(proof) > 8192:
                raise ValueError("missing or invalid cached field")
            size += len(raw)
            if size > MAX_PRELOAD_BYTES or len(rows) >= MAX_PRELOAD_FIELDS:
                raise ValueError("field index too large to preload, use on-demand queries")
            leaves.append(execution.digest([_pin(slot), _pin(pin)]))
            rows.append((slot, pin, _digest(proof), raw))
    except sqlite3.Error as exc:
        raise ValueError("cannot read cached fields") from exc
    actual, branch = _tree(leaves)
    if actual != root:
        raise ValueError("field index differs from pinned snapshot")
    fields = {}
    for i, (slot, pin, proof, raw) in enumerate(rows):
        if _digest(_bytes(branch(i))) != proof:
            raise ValueError("field proof differs from pinned snapshot")
        bucket = _verified_value(raw, pin)
        if execution.digest(bucket["selector"]) != slot or slot in fields:
            raise ValueError("incorrect field selector")
        bucket["_pin"] = pin
        fields[slot] = bucket
    return fields, size


def _identities(view):
    # Absence can become presence. A previously matched key cannot silently
    # acquire a different allele, transcript or other declared identity.
    out = {}
    for k, pair in view.facts.items():
        for pos, item in enumerate(pair["current"]["observations"]):
            if item.get("identity"):
                out[f"{k}/{pos}"] = execution.digest(item["identity"])
    return out


def _graph(view):
    from .observation_actions import source_context
    graph = [view.config["name"], view.config["nodes"], view.config["roots"],
             view.config.get("priors"), source_context(view, editions=True)]
    if view.quantitative:
        graph.append(evaluator.contract("quantitative", quantitative=True))
        if view.config.get("checks"):
            graph.append(view.config["checks"])
    return execution.digest(graph)


def _bindings(view):
    aliases, pins = {}, {}
    for scope in ("sources", "artifacts"):
        for alias, data in view.doc[scope].get("tables", {}).items():
            handle = data["handle"]
            if alias in aliases and aliases[alias] != handle:
                raise ValueError("ambiguous table alias")
            aliases[alias], pins[handle] = handle, data["current"]
    return aliases, pins


def _fold_change_aliases(view):
    explicit = {v["handle"] for pair in view.facts.values() for v in pair["current"]["observations"]
                if v.get("column") == "log2FoldChange" and v["path"][-1] == "log2fc"}
    for handle, event in view.sources.events.items():
        if event["kind"] != "tool" and not getattr(view, "table_context", {}).get(handle, {}).get("projected"):
            header = view.sources.parsed[handle]["current"][0]
            if "log2fc" not in header and "log2FoldChange" in header:
                explicit.add(handle)
    return sorted(explicit)


def _entries(view, pins):
    """Authenticate every indexed bound, not just the last query for a field."""
    buckets = {}
    from .observation_actions import source_context
    contexts = source_context(view)
    sources = {handle: execution.digest([contexts[handle], pins.get(handle), event["current"],
                                          event.get("observed_on"), event.get("check_bh")])
               for handle, event in view.sources.events.items()}
    dialect = evaluator.pin("cache")
    for k in sorted(view.facts):
        term = view.config["nodes"][k]
        if len(term["inputs"]) != 1 or term["op"] in ("posterior", "meta"):
            continue
        data = view.facts[k]["current"]
        item = data["observations"][0]
        handle, path = item["handle"], item["path"]
        event = view.sources.events[handle]
        if event["retracted"] is True or event.get("evidence_type") == "in_silico_prior":
            continue
        if "column" in item:
            path = [path[0], item["column"]]
        selector = [handle, *path]
        source = sources[handle]
        slot = execution.digest(selector)
        entity = path[0] if "column" in item else path
        bucket = buckets.setdefault(slot, dict(selector=selector, source_merkle_digest=source,
                                    source_sha256=pins.get(handle, item["source_sha256"]), entity=entity,
                                    records={}, bounds={}))
        if getattr(view, "table_context", {}).get(handle, {}).get("projected"):
            bucket["projection_sha256"] = item["source_sha256"]
        op, x = term["op"], term["value"]
        test = _term(op, x)
        record = dict(node=k, op=op, value=x, state=data["state"], receipt=item["receipt"],
                      key=execution.digest([dialect, source, entity, path, test]))
        bucket["records"][test] = record
        # Keep the strongest open/closed bound in each direction. At most
        # two entailment tests are needed, irrespective of threshold count.
        state = int(Truth.of(data["state"]))
        if op in ORDER and state in (1, 2):
            upper = op.startswith("<") == (state == 1)
            strict = (len(op) == 1) == (state == 1)
            direction = "upper" if upper else "lower"
            candidate = [x if upper else -x, int(not strict), test]
            previous = bucket["bounds"].get(direction)
            if not previous or candidate < previous:
                bucket["bounds"][direction] = candidate
    return [(slot, _bytes(item)) for slot, item in sorted(buckets.items())]


class _Snapshot:
    """A planning projection. Intentionally has no publish, attest or accept methods."""

    def __init__(self, raw, pin):
        self.pin = pin
        self.config = raw["config"]
        self.quantitative = raw.get("quantitative", False)
        self.events, self.facts = raw["events"], raw["facts"]
        self.priors, self.blocks = raw["priors"], raw["blocks"]
        self.table_context = raw["table_context"]
        self.plan = {k: (op, refs) for k, op, refs in raw["plan"]}
        self.rows, self.values = raw["rows"], raw["values"]
        self.public()

    def public(self):
        if self.config.get("public") is not True or not self.rows:
            raise ValueError("expected a public cache snapshot")


class _Increment:
    """Rebind unchanged rows to a new edition; never carry an old source receipt forward."""

    def __init__(self, previous):
        self.previous = previous
        self.reused, self.evaluated = set(), 0
        self.stats, self.values, self.row_pins = {}, {}, {}
        self.events = {e["handle"]: e for e in previous.events} if previous else {}

    def fact(self, key, sources, term):
        prior = self.previous
        if (prior and prior.config["nodes"].get(key) == term and len(term["inputs"]) == 1 and
                term["op"] not in ("meta", "posterior")):
            pair = self._rebind(prior.facts[key], sources, term["inputs"][0])
            if pair is not None:
                self.reused.add(key)
                return pair
        self.evaluated += 1
        return sources.evaluate(term)

    def _rebind(self, old, sources, ref):
        handle = ref["handle"]
        now, before = sources.events[handle], self.events[handle]
        mutable = {"baseline", "current", "previous", "sha256"}
        if any(now.get(k) != before.get(k) for k in (now.keys() | before.keys()) - mutable):
            return None
        pair = {}
        for side in ("baseline", "current"):
            if now[side] == before["current"]:
                pair[side] = old["current"]
            elif now[side] == before["baseline"]:
                pair[side] = old["baseline"]
            elif now["kind"] == "table":
                header, rows = sources.parsed[handle][side]
                row, column = ref["path"]
                if column == "log2fc" and column not in header:
                    column = "log2FoldChange"
                if row not in rows or column not in header:
                    return None
                line, values = rows[row]
                row_key = (handle, now[side], row)
                if row_key not in self.row_pins:
                    self.row_pins[row_key] = execution.digest(values)
                pin = self.row_pins[row_key]
                for candidate in (old["current"], old["baseline"]):
                    obs = candidate["observations"][0]
                    if obs.get("row_sha256") == pin and obs["column"] == column:
                        item = dict(obs, source_sha256=now[side], line=line)
                        del item["receipt"]
                        item["receipt"] = execution.digest(item)
                        pair[side] = dict(candidate, observations=[item])
                        break
                else:
                    return None
            else:
                return None
        a, b = (pair[s]["observations"][0] for s in ("baseline", "current"))
        if (a.get("column") != b.get("column") or
                ("identity" in a and "identity" in b and a["identity"] != b["identity"])):
            raise ValueError("evidence identity changed")
        return pair

    def restore(self, plan, roots):
        if self.previous and plan == self.previous.plan and roots == self.previous.config["roots"]:
            return self.previous.values

    def save(self, values, work, visited):
        self.values = {k: int(v) for k, v in values.items()}
        self.stats = dict(reused_leaves=len(self.reused), evaluated_leaves=self.evaluated,
                          nodes=len(values), baseline_visits=work, update_visits=visited)


class EvidenceCache:
    """SQLite is a rebuildable index. Keep snapshot pins outside the cache."""

    def __init__(self, path, *, native=None, readonly=False):
        path = Path(path).absolute()
        _private_output(path)
        if path.is_symlink() or (path.exists() and (not path.is_file() or path.stat().st_nlink != 1)):
            raise ValueError("expected a regular SQLite cache file")
        if not readonly and not path.exists():
            path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
            try:
                os.close(os.open(path, os.O_EXCL | os.O_CREAT | os.O_WRONLY, 0o600))
            except FileExistsError:
                if path.is_symlink() or not path.is_file():
                    raise ValueError("invalid cache file")
        self.native = native
        self._bounds = IntervalIndex(native) if native else None
        self._version, self._recent, self._warm = None, OrderedDict(), None
        self._prepared = self._preloaded = None
        try:
            db = self.db = sqlite3.connect(path.as_uri() + ("?mode=ro" if readonly else "?mode=rw"),
                                          uri=True, timeout=10)
            db.execute("PRAGMA trusted_schema=OFF")
            if not readonly and not path.stat().st_size:
                # Keep a typical field and its Merkle path off overflow pages.
                db.execute("PRAGMA page_size=8192")
            if hasattr(db, "setlimit"):
                db.setlimit(sqlite3.SQLITE_LIMIT_LENGTH, MAX_RECORD + 1024)
            tag = db.execute("PRAGMA application_id").fetchone()[0]
            if tag == 0 and not readonly:
                with db:
                    db.execute("BEGIN IMMEDIATE")
                    if db.execute("PRAGMA application_id").fetchone()[0] == 0:
                        if db.execute("SELECT count(*) FROM sqlite_master").fetchone()[0]:
                            raise ValueError("use a dedicated Biomount cache")
                        db.execute(f"PRAGMA application_id={DB_ID}")
                        db.execute("CREATE TABLE blobs(pin TEXT PRIMARY KEY, raw BLOB NOT NULL) WITHOUT ROWID")
                        db.execute("CREATE TABLE fields(root TEXT, slot TEXT, pin TEXT, proof BLOB, "
                                   "PRIMARY KEY(root, slot)) WITHOUT ROWID")
            if db.execute("PRAGMA application_id").fetchone()[0] != DB_ID:
                raise ValueError("invalid cache application")
        except (sqlite3.Error, ValueError) as exc:
            if hasattr(self, "db"):
                self.db.close()
            raise ValueError("cannot open evidence cache") from exc

    def __enter__(self):
        return self

    def __exit__(self, *unused):
        self.close()

    def _invalidate(self):
        if self._preloaded and self._preloaded[2]:
            self._preloaded[2].close()
        if self._bounds:
            self._bounds.close()
        self._recent.clear()
        self._warm = self._prepared = self._preloaded = None

    def close(self):
        self._invalidate()
        self.db.close()

    def _read(self, key):
        try:
            row = self.db.execute("SELECT raw FROM blobs WHERE pin=?", (_pin(key),)).fetchone()
        except sqlite3.Error as exc:
            raise ValueError("cannot read cached snapshot") from exc
        if not row:
            raise ValueError("missing cache object")
        return _verified_value(row[0], key)

    def _recent_value(self, key, get):
        if key not in self._recent:
            self._recent[key] = get()
            if len(self._recent) > 256:
                self._recent.popitem(last=False)
        self._recent.move_to_end(key)
        return self._recent[key]

    def _manifest(self, snapshot, expect_lock=None):
        # Keep verified field proofs hot, but expire them on either local or
        # cross-process writes, including repairs and administrative changes.
        try:
            generation = (self.db.total_changes, self.db.execute("PRAGMA data_version").fetchone()[0])
        except sqlite3.Error as exc:
            raise ValueError("cache is closed or unreadable") from exc
        if generation != self._version:
            self._invalidate()
            self._version = generation
        data = self._recent_value(_pin(snapshot), lambda: self._read(snapshot))
        if (not isinstance(data, dict) or data.get("evaluator") != evaluator.contract("cache")
                or ("statistics" in data and data["statistics"] != evaluator.contract("quantitative", quantitative=True))
                or data.get("page_size") != PAGE_SIZE
                or (expect_lock is not None and _pin(expect_lock) != data.get("lock_sha256"))):
            raise ValueError("different snapshot lock or evaluator")
        return data

    def preload(self, snapshot, *, expect_lock=None):
        """Optionally authenticate one field index up front for many distinct entity queries."""
        root = self._manifest(snapshot, expect_lock)["field_root"]
        fields, size = _resident_fields(self.db, root)
        bounds = IntervalIndex(self.native, max(1, len(fields))) if self.native else None
        if bounds:
            try:
                for bucket in fields.values():
                    bounds.register(bucket)
            except BaseException:
                bounds.close()
                raise
        if self._preloaded and self._preloaded[2]:
            self._preloaded[2].close()
        self._preloaded = root, fields, bounds
        return dict(snapshot_sha256=snapshot, fields=len(fields), encoded_bytes=size)

    def open(self, snapshot, *, expect_lock=None):
        data = self._manifest(snapshot, expect_lock)
        return _Snapshot(self._read(data["body"]), data["lock_sha256"])

    def _planning_view(self, snapshot, expect_lock=None):
        data = self._manifest(snapshot, expect_lock)
        if self._warm is None or self._warm[0] != snapshot:
            self._warm = (snapshot, _Snapshot(self._read(data["body"]), data["lock_sha256"]))
        return self._warm[1]

    def triage(self, snapshot, policy=None, *, expect_lock=None, limit=None, fraction=None, budget=None,
               preview=None, cursor=None):
        from . import triage
        view = self._planning_view(snapshot, expect_lock)
        policy_pin = execution.digest({} if policy is None else policy)
        if self._prepared is None or self._prepared[:2] != (snapshot, policy_pin):
            self._prepared = (snapshot, policy_pin, triage._prepare(view, deepcopy(policy), self.native))
        result = triage.plan(view, policy, native=self.native, limit=limit, fraction=fraction,
                             budget=budget, preview=preview, cursor=cursor, _snapshot=snapshot,
                             _prepared=self._prepared[2])
        # Never expose references to the private, reusable snapshot.
        return dict(deepcopy(result), snapshot_sha256=snapshot)

    def watch(self, snapshot, *, expect_lock=None):
        """Keep a graph resident across separately trusted cache editions."""
        return Watch(self, snapshot, expect_lock)

    def index(self, lock, *, expect_lock, previous=None):
        """Recheck all live inputs. Only matching readings and graph states may be reused."""
        from . import session_review
        from .gap_planner import review_blocks
        update = _Increment(self._planning_view(previous) if previous is not None else None)
        view = session_review.load(Path(lock), expect_lock, native=self.native, incremental=update)
        view.public()
        aliases, pins = _bindings(view)
        entries = _entries(view, pins)
        leaves = [execution.digest([slot, _digest(raw)]) for slot, raw in entries]
        root, branch = _tree(leaves)
        projection = dict(config=view.config, events=view.events, facts=view.facts, priors=view.priors,
                           table_context=getattr(view, "table_context", {}),
                           blocks=review_blocks(view), rows=view.rows, values=update.values,
                           plan=[[k, op, children] for k, (op, children) in view.plan.items()])
        if view.quantitative:
            projection["quantitative"] = True
        body = _bytes(projection)
        if len(body) > MAX_RECORD:
            raise ValueError("cache projection too large")
        pages = _pages([update.values[k] for k in _layout(view)])
        leaves = _bytes([_digest(p) for p in pages])
        graph = _graph(view)
        identities = _bytes(_identities(view))
        extra = {"statistics": evaluator.contract("quantitative", quantitative=True)} if view.quantitative else {}
        manifest = _bytes(dict(**extra, lock_sha256=view.pin, evaluator=evaluator.contract("cache"), aliases=aliases,
                               graph_sha256=graph, leaves=_digest(leaves), page_size=PAGE_SIZE,
                               identities=_digest(identities),
                               fold_change_aliases=_fold_change_aliases(view),
                               field_root=root, body=_digest(body)))
        snapshot = _digest(manifest)
        try:
            with self.db:
                self.db.execute("BEGIN IMMEDIATE")
                def store(raw):
                    pin = _digest(raw)
                    self.db.execute("INSERT OR REPLACE INTO blobs VALUES (?,?)", (pin, raw))
                    return pin
                for i, (slot, raw) in enumerate(entries):
                    self.db.execute("INSERT OR REPLACE INTO fields VALUES (?,?,?,?)",
                                    (root, slot, store(raw), _bytes(branch(i))))
                store(body)
                store(identities)
                for page in set(pages):
                    store(page)
                store(leaves)
                store(manifest)
        except sqlite3.Error as exc:
            raise ValueError("cannot commit verified cache snapshot") from exc
        self._manifest(snapshot, view.pin)
        self._warm = (snapshot, _Snapshot(projection, view.pin))
        return dict(snapshot_sha256=snapshot, lock_sha256=view.pin, fields=len(entries), **update.stats)

    def _field(self, manifest, selector):
        if (not isinstance(selector, list) or not 2 <= len(selector) <= 17 or
                not isinstance(selector[0], str) or any(type(x) not in (int, str) for x in selector)):
            raise ValueError("expected a table alias or handle and a field path")
        key = [manifest["aliases"].get(selector[0], selector[0]), *selector[1:]]
        if len(key) == 3 and key[2] == "log2fc" and key[0] in manifest["fold_change_aliases"]:
            key[2] = "log2FoldChange"
        slot = execution.digest(key)
        root = manifest["field_root"]
        if self._preloaded and self._preloaded[0] == root:
            bucket = self._preloaded[1].get(slot)
            if bucket is not None and bucket["selector"] != key:
                raise ValueError("incorrect field selector")
            return bucket
        return self._recent_value((root, slot), lambda: self._prove(root, slot, key))

    def _prove(self, root, slot, key):
        try:
            row = self.db.execute("SELECT pin, proof FROM fields WHERE root=? AND slot=?", (root, slot)).fetchone()
        except sqlite3.Error as exc:
            raise ValueError("unreadable field proof") from exc
        if row is None:
            return None
        pin, raw = row
        if not isinstance(raw, bytes) or len(raw) > 8192:
            raise ValueError("invalid field proof")
        branch = predicate_core._decode(raw)
        if not isinstance(branch, list) or len(branch) > 32:
            raise ValueError("invalid proof depth")
        cur = execution.digest([slot, pin])
        for part in branch:
            if not isinstance(part, list) or len(part) != 2 or part[0] not in (0, 1):
                raise ValueError("invalid inclusion proof")
            left, sibling = part
            cur = execution.digest([_pin(sibling), cur] if left else [cur, _pin(sibling)])
        if cur != root:
            raise ValueError("field does not belong to the pinned snapshot")
        bucket = self._read(pin)
        if bucket["selector"] != key:
            raise ValueError("incorrect field selector")
        bucket["_pin"] = pin
        return bucket

    def _lookup(self, manifest, op, selector, value):
        if not isinstance(op, str) or op not in (*COMPARISONS, "between", "in", "labels"):
            raise ValueError("unsupported query predicate")
        bucket = self._field(manifest, selector)
        if bucket is None:
            return None
        probability = isinstance(bucket["entity"], str) and selector[-1] in PROBABILITY
        if op in ("==", "!=") and type(value) not in (int, float, str, bool):
            raise ValueError("expected a scalar literal")
        if op in ORDER or type(value) in (int, float):
            if type(value) not in (int, float) or not -2**53 < value < 2**53 or not math.isfinite(value):
                raise ValueError("expected finite numeric threshold")
            if probability and not 0 <= value <= 1:
                raise ValueError("probability threshold outside [0,1]")
        if op == "between" and not (isinstance(value, list) and len(value) == 2 and
                all(type(x) in (int, float) and -2**53 < x < 2**53 and
                    (not probability or 0 <= x <= 1) for x in value) and value[0] <= value[1]):
            raise ValueError("invalid numeric interval")
        if op in ("in", "labels") and (not isinstance(value, list) or len(value) > 128 or
                (op == "in" and not all(isinstance(x, str) for x in value)) or
                (op == "labels" and (len(value) != 3 or not all(isinstance(g, list) and
                 all(isinstance(x, str) for x in g) for g in value)))):
            raise ValueError("invalid nominal query")
        records = bucket["records"]
        test = _term(op, value)
        def hit(level, record, state):
            return dict(level=level, state=state.name, premise=deepcopy(record), selector=list(selector),
                        source_sha256=bucket["source_sha256"],
                        **({"projection_sha256": bucket["projection_sha256"]} if "projection_sha256" in bucket else {}),
                        source_merkle_digest=bucket["source_merkle_digest"], entity=deepcopy(bucket["entity"]))
        if test in records:
            return hit("L1", records[test], Truth.of(records[test]["state"]))
        if op in ORDER:
            if self._bounds:
                bounds = (self._preloaded[2] if self._preloaded and self._preloaded[0] == manifest["field_root"]
                          else self._bounds)
                match = bounds.lookup(bucket, op, value)
                return hit("L2", *match) if match else None
            bounds = bucket["bounds"]
            if "upper" in bounds and "lower" in bounds:
                hi, lower = bounds["upper"], bounds["lower"]
                if hi[0] < -lower[0] or hi[0] == -lower[0] and not (hi[1] and lower[1]):
                    return None
            for _, _, key in bounds.values():
                old = records[key]
                state = int(Truth.of(old["state"]))
                answer = _implies(old["op"], old["value"], state, op, value)
                if answer:
                    return hit("L2", old, Truth(answer))
        return None

    def query(self, snapshot, expression, *, expect_lock=None):
        """A conservative read. A miss authorizes nothing and never invokes a tool."""
        manifest = self._manifest(snapshot, expect_lock)
        proofs, misses, open_inputs = [], [], []
        def visit(expr, depth):
            if not isinstance(expr, list) or not expr or depth > 64 or len(proofs) + len(misses) >= 4096:
                raise ValueError("invalid or oversized cache query")
            op, *args = expr
            if op in ("all", "any", "merge", "not"):
                if len(args) < (1 if op == "not" else 2):
                    raise ValueError("too few operands")
                return belnap.combine(op, [visit(x, depth+1) for x in args])
            if len(args) != 2:
                raise ValueError("expected operator, field, value")
            item = self._lookup(manifest, op, *args)
            if item is None:
                misses.append(expr)
                return Truth.undetermined
            proofs.append(item)
            if item["state"] in ("conflicted", "undetermined"):
                open_inputs.append(item["state"])
            return Truth.of(item["state"])
        state = visit(expression, 1)
        result = dict(snapshot_sha256=snapshot, lock_sha256=manifest["lock_sha256"],
                      query_sha256=execution.digest(expression), proofs=proofs, misses=misses, advisory_only=True,
                      level="miss" if misses else "L2" if any(p["level"] == "L2" for p in proofs) else "L1",
                      state=None if misses else state.name,
                      decision="review" if state == Truth.conflicted or "conflicted" in open_inputs else
                      "defer" if misses or open_inputs or state == Truth.undetermined else "skip")
        return {**result, "derivation_sha256": execution.digest(result)}


class Watch:
    """Advance only across pinned truth vectors with the same rule graph.

    Data may change without changing a truth bit. No event means the modeled
    state was unchanged, not that the files were identical.
    """

    def __init__(self, cache, snapshot, expect_lock):
        self.cache, self.snapshot = cache, snapshot
        manifest = cache._manifest(snapshot, expect_lock)
        view = cache.open(snapshot)
        self.graph = manifest["graph_sha256"]
        self.names = _layout(view)
        self.bits = [view.values[k] for k in self.names]
        self.pages = [_digest(p) for p in _pages(self.bits)]
        self.identities, self.identity_pin = _identities(view), manifest["identities"]
        if (_graph(view) != self.graph or _digest(_bytes(self.pages)) != manifest["leaves"]
                or _digest(_bytes(self.identities)) != self.identity_pin):
            raise ValueError("cache graph differs from snapshot")
        states = {k: Truth(v) for k, v in zip(self.names, self.bits)}
        model = cache.native.resident if cache.native else belnap.Radar
        self.engine = model(view.plan, view.config["roots"], states, restored=view.values)

    def __enter__(self):
        return self

    def close(self):
        if self.cache.native and self.engine is not None:
            self.engine.close()
        self.engine = None

    def __exit__(self, *unused):
        self.close()

    def advance(self, snapshot, *, expect_lock=None):
        if self.engine is None:
            raise ValueError("watch is closed")
        manifest = self.cache._manifest(snapshot, expect_lock)
        if manifest["graph_sha256"] != self.graph:
            raise ValueError("rules changed, open a fresh watch")
        def read(pin):
            return self.cache._recent_value(("page", pin), lambda: self.cache._read(pin))
        identities = {}
        if manifest["identities"] != self.identity_pin:
            identities = read(manifest["identities"])
            if any(self.identities[k] != identities[k] for k in self.identities.keys() & identities.keys()):
                raise ValueError("row identity changed, open a fresh watch")
        pages = read(manifest["leaves"])
        if len(pages) != len(self.pages):
            raise ValueError("invalid truth page count")
        delta, inspected = {}, 0
        for index, (old_pin, pin) in enumerate(zip(self.pages, pages)):
            if old_pin == pin:
                continue
            offset = index * PAGE_SIZE
            bits = read(pin)
            if len(bits) != min(PAGE_SIZE, len(self.bits) - offset):
                raise ValueError("invalid truth page length")
            inspected += len(bits)
            for i, v in enumerate(bits, offset):
                if type(v) is not int or not 0 <= v <= 3:
                    raise ValueError("invalid truth vector")
                if v != self.bits[i]:
                    delta[i] = Truth(v)
        # Authenticate every touched page before staging a single mutation.
        result = self.engine.update({self.names[i]: v for i, v in delta.items()})
        for i, value in delta.items():
            self.bits[i] = int(value)
        self.identities.update(identities)
        self.identity_pin = manifest["identities"]
        old, self.snapshot, self.pages = self.snapshot, snapshot, pages
        return dict(result, previous=old, snapshot_sha256=snapshot, lock_sha256=manifest["lock_sha256"],
                    changed_leaves=len(delta), inspected_leaves=inspected, total_leaves=len(self.bits))
