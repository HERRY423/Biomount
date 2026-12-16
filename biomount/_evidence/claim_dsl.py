"""Compile typed predicates and nested boolean operators without evaluating code."""

import argparse
from collections import defaultdict
import json
import os
from pathlib import Path
import re
import tempfile

from . import advisory_store, claim_fields, claims, execution, policy
from .projects import gene_key, json_bytes
from .recheck import _safe_output
from .snapshots import Snapshot

TOKEN = re.compile(
    r'\s+|#[^\n]*|"(?:[^"\\\n]|\\.)*"|==|!=|<=|>=|[=<>():,{}]|'
    r'(?:VRS:)?ga4gh:VA\.[A-Za-z0-9_-]{32}|sha256:[a-f0-9]{64}|'
    r'[A-Za-z0-9_+/-]+(?:\.[A-Za-z0-9_+/-]+)*|\.'
)
NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")
CLINVAR = {"clinvar.classification": claims.CLASS, "clinvar.review_stars": "clinvar.review_status",
           "clinvar.review_status": "clinvar.review_status", "clinvar.submitters": "clinvar.submitters"}
GRAPH_PREDICATES = (claim_fields.DIRECT | claim_fields.FREQUENCY_FIELDS | set(claim_fields.TABLES)) - {claims.RNA}
TABLE_OPS = {symbol: name for name, symbol in claim_fields.OPS.items()}


def _tokens(text):
    offset, line = 0, 1
    while offset < len(text):
        match = TOKEN.match(text, offset)
        if not match:
            raise ValueError(f"unexpected claim syntax on line {line}")
        token = match[0]
        if not token.isspace() and not token.startswith("#"):
            yield token, line
        line += token.count("\n")
        offset = match.end()
    yield None, line


def _uses_graph(text):
    previous = None
    for token, _ in _tokens(text):
        if (token == "(" and (previous in ("any", "all", "not") or previous in GRAPH_PREDICATES)
                or token == "=" and previous in ("column", "transform")):
            return True
        previous = token
    return False


def _number(token):
    if not NUMBER.fullmatch(token):
        raise ValueError("expected a JSON number")
    return json.loads(token, parse_float=claims.parse_float)


def _catalog(baseline):
    """Bare identifiers have to resolve to one record in an independently verified snapshot."""
    index = defaultdict(set)
    if baseline is not None:
        snap = Snapshot(baseline)
        snap.verify()
        for path in snap.manifest["evidence"]:
            if not path.startswith(("gene/", "variant/")):
                continue
            record = json.loads(snap.read(path)[1])
            for row in (record.get("clinvar_variants") or {}).get("rows") or ():
                index[row["variation_id"]].add(path)
            for row in record.get("results") or ():
                if row.get("vrs_id"):
                    index[row["vrs_id"]].add(path)
    return index


class _Compiler:
    def __init__(self, text, baseline):
        self.catalog = _catalog(baseline)
        self.stream = _tokens(text)
        self.token, self.line = next(self.stream)

    def take(self, expected=None):
        token = self.token
        if token is None or (expected is not None and token != expected):
            raise ValueError("unexpected token or missing terminator")
        self.token, self.line = next(self.stream)
        return token

    def accept(self, token):
        if self.token == token:
            self.take()
            return True
        return False

    def atom(self):
        token = self.take()
        if token.startswith('"'):
            value = json.loads(token)
            if not value or not value.isprintable():
                raise ValueError("expected a printable label")
            return value
        if not re.match(r"[A-Za-z0-9_+/-]", token):
            raise ValueError("expected a label")
        return token

    def arguments(self):
        args, options = [], {}
        self.take("(")
        while True:
            name = self.atom()
            if self.accept("="):
                if name in options:
                    raise ValueError("duplicate named argument")
                options[name] = self.atom()
            elif options:
                raise ValueError("put positional arguments before named arguments")
            else:
                args.append(name)
            if not self.accept(","):
                break
        self.take(")")
        return args, options

    def resolve(self, identifier):
        candidates = self.catalog.get(identifier, ())
        if len(candidates) != 1:
            raise ValueError("bare identifier requires one matching --baseline record or an explicit record")
        return next(iter(candidates))

    def table(self, name, args, options, record):
        """Select a measured column by its complete biological key."""
        if record is None and "study" in options:
            prefix = "transcriptome" if name.startswith("rna.") else "spatial"
            record = prefix + "/" + options.pop("study") + "/record.json"
        column = options.pop("column", None)
        if args or not record or not column:
            raise ValueError("table predicates require a study or record, row keys and column")
        op = TABLE_OPS.get(self.take())
        if not op:
            raise ValueError("expected a table comparison")
        value = _number(self.take()) if NUMBER.fullmatch(self.token or "") else self.atom()
        return {"field": name, "record": record, "row": options,
                "predicate": {"column": column, "op": op, "value": value}}

    def condition(self):
        name = self.take()
        args, options = self.arguments()
        record = options.pop("record", None)
        if name in CLINVAR:
            if len(args) != 1 or not re.fullmatch(r"VCV[0-9]{9,}", args[0]):
                raise ValueError("expected one unversioned VCV accession")
            vid = int(args[0][3:])
            if "gene" in options and record is None:
                record = "gene/" + gene_key(options.pop("gene")) + "/record.json"
            term = {"field": CLINVAR[name], "variation_id": vid, "record": record or self.resolve(vid)}
        elif name in claim_fields.TABLES and (name != claims.RNA or "column" in options):
            return self.table(name, args, options, record)
        elif name == claims.RNA:
            self.take(".")
            column = self.take()
            if args or record or "study" not in options or "gene" not in options or "engine" not in options:
                raise ValueError("RNA requires study, gene, engine and optional cell_type")
            term = {"field": name + "." + column, "record": "transcriptome/" + options.pop("study") + "/record.json",
                    "feature_id": options.pop("gene"), "cell_type": options.pop("cell_type", "bulk"),
                    "engine": options.pop("engine")}
        elif name in claim_fields.DIRECT:
            term = {"field": name}
            if name == claim_fields.RETRACTION:
                ident = args.pop(0) if args else options.pop("pmid", None)
                if not ident:
                    raise ValueError("retraction requires a PMID")
                term["pmid"] = ident
                record = record or "paper/" + ident + "/record.json"
            elif name in claim_fields.TX:
                term["transcript"] = args.pop(0) if args else options.pop("transcript", None)
            elif "gene" in options and record is None:
                record = "gene/" + gene_key(options.pop("gene")) + "/record.json"
            if args or not record:
                raise ValueError("expected a record and the field's exact identity selectors")
            term["record"] = record
        elif name in ("PP3", "PS4"):
            if args or not record or options:
                raise ValueError("unsupported evidence type requires only an explicit record")
            return {"field": "criterion." + name, "record": record}
        elif name in (claims.AF, claims.POPMAX) or name in claims.TEMPLATES or name in claim_fields.FREQUENCY_FIELDS:
            term = {"field": claims.AF if name in claims.TEMPLATES else name}
            if args and re.fullmatch(r"(?:VRS:)?ga4gh:VA\.[A-Za-z0-9_-]{32}", args[0]):
                term["vrs_id"] = args.pop(0).removeprefix("VRS:")
                record = record or self.resolve(term["vrs_id"])
            if len(args) > 1 or (args and "stratum" in options) or not record:
                raise ValueError("expected a unique variant record and one stratum")
            term["record"] = record
            stratum = args[0] if args else options.pop("stratum", None)
            if name in claims.TEMPLATES:
                if set(options) != {"dataset", "min_an", "threshold"}:
                    raise ValueError("frequency templates require dataset, min_an and threshold")
                return {**term, "template": name, "dataset": options["dataset"], "stratum": stratum,
                        "min_an": _number(options["min_an"]), "value": _number(options["threshold"]),
                        "op": claims.TEMPLATES[name]}
            if name == claims.AF and stratum == "popmax":
                term["field"] = claims.POPMAX
            elif name != claims.POPMAX or stratum is not None:
                term["stratum"] = stratum
        else:
            raise ValueError("unknown claim predicate")
        if "transform" in options:
            term["transform"] = options.pop("transform")
        if options:
            raise ValueError("unknown argument for this predicate")

        def literal():
            if term["field"] == claim_fields.RETRACTION:
                token = self.take()
                if token not in ("true", "false"):
                    raise ValueError("expected true or false")
                return token == "true"
            token = self.atom()
            if term["field"] == claims.CLASS:
                return claims.CLASSES.get(token.lower().replace("_", " "), token)
            if term["field"] in claim_fields.DIRECT and term["field"] not in claim_fields.CONSTRAINT:
                return token
            return _number(token)

        op = self.take()
        if op == "in":
            self.take("{")
            value = [literal()]
            while self.accept(","):
                value.append(literal())
            self.take("}")
        else:
            value = literal()
        return {**term, "op": op, "value": value}

    def graph(self):
        from . import claim_v3
        nodes, rows = {}, []

        def expression(depth=1):
            if depth > claim_v3.MAX_DEPTH or len(nodes) >= claim_v3.MAX_NODES:
                raise ValueError("excessive graph depth or size")
            if self.token in ("all", "any", "not"):
                op = self.take()
                self.take("(")
                children = [expression(depth + 1)]
                while self.accept(","):
                    children.append(expression(depth + 1))
                self.take(")")
                if op == "not" and len(children) != 1:
                    raise ValueError("not expects exactly one child")
                node = {op: children[0] if op == "not" else children}
            else:
                node = self.condition()
            key = "node-" + execution.digest(node)
            nodes[key] = node
            return key

        while self.token is not None:
            self.take("claim")
            name = self.take()
            self.take(":")
            roots = [expression()]
            while self.accept(","):
                roots.append(expression())
            self.take(".")
            root = roots[0]
            if len(roots) > 1:
                root = "all-" + execution.digest(roots)
                nodes[root] = {"all": roots}
            rows.append({"id": name, "root": root})
        return claim_v3.parse(json_bytes({"format": claim_v3.FORMAT, "claims": rows, "nodes": nodes}))

    def rules(self):
        rows = []
        while self.token is not None:
            self.take("claim")
            name = self.take()
            self.take(":")
            terms = [self.condition()]
            while self.accept(","):
                terms.append(self.condition())
            self.take(".")
            rows.append({"id": name, "all": terms})
        return claims.parse(json_bytes({"format": claims.FORMAT, "claims": rows}))


def compile_rules(text, baseline=None, *, v3=False):
    if len(text.encode()) > 4 << 20:
        raise ValueError("claim source exceeds 4 MiB")
    compiler = _Compiler(text, baseline)
    try:
        graph = v3 or _uses_graph(text)
        return compiler.graph() if graph else compiler.rules()
    except (ValueError, OverflowError) as exc:
        raise ValueError(f"invalid claim language near line {compiler.line}: {exc}") from None


def command(argv):
    parser = argparse.ArgumentParser(prog="bm claim compile", description=__doc__, allow_abbrev=False)
    parser.add_argument("--input", type=Path, required=True, help="local UTF-8 claim source")
    parser.add_argument("--out", type=Path, required=True, help="new private JSON rules file")
    parser.add_argument("--baseline", type=Path, help="resolve bare VCV and VRS identities against a verified snapshot")
    parser.add_argument("--expect-draft", help="reviewed SHA-256 of a draft to reselect and compile as a graph")
    parser.add_argument("--v3", action="store_true", help="also emit a claim graph for flat conjunctions")
    args = parser.parse_args(argv)
    with policy.mount("offline"):
        out = args.out.resolve()
        _safe_output(out)
        if args.out.is_symlink() or out.exists() or advisory_store._root() in (out, *out.parents):
            raise ValueError("choose a new private rules file outside the public feed store")
        if args.expect_draft:
            from .capture import compile_draft
            spec = compile_draft(args.input, args.baseline, args.expect_draft)
        else:
            spec = compile_rules(args.input.read_text(encoding="utf-8-sig"), args.baseline, v3=args.v3)
        out.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
            stage = Path(tmp) / "rules.json"
            stage.write_bytes(json_bytes(spec))
            stage.chmod(0o600)
            os.link(stage, out)
    print(json.dumps({"claims": len(spec["claims"]), "rules_sha256": execution.digest(spec)}, indent=2))
    return 0
