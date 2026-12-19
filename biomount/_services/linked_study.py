"""Compile data-only workflow recipes into named sessions and recheck every external edge."""

import argparse
import csv
import gzip
import io
import json
from pathlib import Path
import re
import sys

from . import (claim_v3, claims, evidence_session as session, evaluator, execution, unified,
               watch_lock, workflow_adapter as adapter)
from .readset import claim_id
from .snapshots import digest, safe_path


def _vcf(raw, assembly, public):
    """Project site-level fields only. No genotypes, allele guessing or implicit normalization."""
    if assembly not in ("GRCh37", "GRCh38"):
        raise ValueError("VCF inputs require GRCh37 or GRCh38")
    if raw.startswith(b"\x1f\x8b"):
        with gzip.GzipFile(fileobj=io.BytesIO(raw)) as stream:
            raw = stream.read(session.MAX_OBJECT + 1)
    if len(raw) > session.MAX_OBJECT:
        raise ValueError("oversized VCF")
    out = io.StringIO()
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    writer.writerow(["allele", "ID", "QUAL", "FILTER"])
    width = 0
    for line in raw.decode("utf-8-sig").splitlines():
        if line.startswith("##") and not width:
            continue
        fields = line.split("\t")
        if not width:
            width = len(fields)
            if (fields[:8] != "#CHROM POS ID REF ALT QUAL FILTER INFO".split()
                    or width > 8 and (public or fields[8] != "FORMAT")):
                raise ValueError("public VCF requires a site-only header")
            continue
        if len(fields) != width:
            raise ValueError("inconsistent VCF width")
        chrom, pos, ident, ref, alt, qual, flag = fields[:7]
        if alt == ".":  # Reference-only records carry no alternate allele.
            continue
        if (not re.fullmatch("[A-Za-z0-9_.]+", chrom) or not re.fullmatch("[1-9][0-9]*", pos)
                or not all(re.fullmatch("[ACGT]+", a) for a in (ref, alt)) or ref == alt):
            raise ValueError("supply normalized biallelic VCF records")
        allele = f"{assembly}:{chrom}-{pos}-{ref}-{alt}"
        if len(allele) > 256:
            allele = assembly + ":sha256:" + digest(allele.encode())
        writer.writerow([allele, ident, qual, flag])
    if not width:
        raise ValueError("missing VCF header")
    return out.getvalue().encode()


def _read(root, name):
    return unified._read(safe_path(root, name))


def _pipeline(root, flow, legacy=False):
    if flow == {}:
        return None
    if not isinstance(flow, dict) or set(flow) not in ({"workflow", "revision", "inline"}, {"workflow", "revision", "params"}):
        raise ValueError("invalid pipeline links")
    name, revision = flow["workflow"], flow["revision"]
    adapter.pipeline(name)
    if not isinstance(revision, str) or not adapter.LABEL.fullmatch(revision):
        raise ValueError("unsupported pipeline or revision")
    inline = "inline" in flow
    raw = None if inline else _read(root, flow["params"])
    params = flow["inline"] if inline else claims._decode(raw)
    if not isinstance(params, dict):
        raise ValueError("expected workflow parameters")
    refs, labels = {}, {}
    for k, value in params.items():
        if value in (None, ""):
            continue
        if k in adapter.REFERENCES:
            refs[k] = adapter._reference(root, value)
            if "tree_sha256" in refs[k] and (root / "biomount.lock").is_relative_to((root / value).resolve()):
                raise ValueError("cache must exclude the study")
        elif k in adapter.LABELS:
            if type(value) not in (str, int) or not adapter.LABEL.fullmatch(str(value)):
                raise ValueError("invalid workflow label")
            labels[k] = str(value)
        elif inline:
            raise ValueError("inline parameters permit only reference keys and labels")
    return dict(workflow=name, revision=revision, labels=labels, references=refs,
                parameters_sha256=execution.digest(params) if inline else digest(raw),
                reader_sha256=evaluator.PIPELINE_040 if legacy else evaluator.pin("pipeline"))


def _context(root, links, legacy=False):
    raw = _read(root, links["plan"])
    recipe = claims._decode(raw)
    if (not isinstance(recipe, dict) or set(recipe) - {"name", "public", "tables", "claims", "paper", "bindings", "priors", "checks"}
            or not isinstance(recipe.get("tables"), dict) or not 1 <= len(recipe["tables"]) <= 128
            or not isinstance(recipe.get("claims"), dict) or not recipe["claims"]
            or type(recipe.get("public", False)) is not bool):
        raise ValueError("expected a study name, tables and claims")
    claim_id(recipe["name"])
    flow = _pipeline(root, links["flow"], legacy)
    pin = execution.digest([digest(raw), flow])
    if links.get("source_pin", pin) != pin:
        raise ValueError("reference, parameters or plan changed since preflight")
    return recipe, flow, pin


def _requests(root, recipe):
    # Reuse the rule compiler. Never infer a selector by searching arbitrary strings.
    compiler = session.Session(recipe["name"], root=root)
    compiler._active = True
    fields = {k: session.Field(compiler, k) for k in recipe["tables"]}
    _compile(compiler, fields, recipe["claims"], recipe.get("priors"))
    requested = {k: set() for k in fields}
    for node in compiler.nodes.values():
        for ref in node.get("inputs", []):
            requested[ref["handle"]].add(tuple(ref["path"]))
    for spec in compiler.priors.values():
        ref = spec["input"]
        requested[ref["handle"]].add(tuple(ref["path"]))
    return requested


def _local(root, declaration, name):
    if name.startswith("lamin://"):
        if not re.fullmatch(r"lamin://[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+/(?:artifact/)?[A-Za-z0-9_-]+", name):
            raise ValueError("expected a versioned Lamin artifact URI")
        binding = declaration.get("local", {}).get(name)
        if (not isinstance(binding, dict) or set(binding) != {"path", "sha256"} or
                not re.fullmatch("[a-f0-9]{64}", binding["sha256"])):
            raise ValueError("bind the Lamin URI to a local path and SHA-256")
        return safe_path(root, binding["path"]), binding["sha256"]
    return safe_path(root, name), None


def _tables(root, recipe, *, legacy=False):
    from . import selected_reader as reader
    requested = None
    for alias, declaration in recipe["tables"].items():
        claim_id(alias)
        if (not isinstance(declaration, dict) or declaration.get("role") not in ("source", "artifact")
                or set(declaration) - {"role", "path", "before", "key", "identity", "where", "check_bh",
                                       "observed_on", "retracted", "assembly", "family", "evidence_type",
                                       "project", "engine", "tabix", "local"}):
            raise ValueError("invalid study table declaration")
        if (type(declaration.get("project", False)) is not bool or type(declaration.get("tabix", False)) is not bool
                or legacy and declaration.keys() & {"project", "engine", "tabix", "local", "evidence_type"}):
            raise ValueError("invalid projection options for this reader")
        names = {"current": declaration["path"], "baseline": declaration.get("before", declaration["path"])}
        if "local" in declaration and set(declaration["local"]) != {x for x in names.values() if x.startswith("lamin://")}:
            raise ValueError("local bindings must match the declared Lamin references")
        paths = {side: _local(root, declaration, name) for side, name in names.items()}
        def kind(path):
            return "vcf" if path.name.endswith(reader.VARIANTS) else "csv" if path.suffix == ".csv" else "table"
        if len({kind(path) for path, _ in paths.values()}) != 1:
            raise ValueError("use the same format for both editions")
        projected = not legacy and (declaration.get("project") or "engine" in declaration or
                    "tabix" in declaration or "local" in declaration or any(
                        path.name.endswith(reader.VARIANTS + reader.COLUMNS + reader.ARRAYS)
                        or path.stat().st_size > session.MAX_OBJECT for path, _ in paths.values()))
        if projected and any(alias in (c.get("table"), c.get("left"), c.get("right"))
                             for c in recipe.get("checks", [])):
            raise ValueError("methodology checks require complete unprojected tables")
        if projected and requested is None:
            requested = _requests(root, recipe)
        info, data, loaded = {}, {}, {}
        for side, (path, expect) in paths.items():
            if path not in loaded:
                if projected:
                    loaded[path] = reader.project(root, declaration, path, requested[alias], recipe.get("public", False))
                else:
                    raw = session._bytes(path)
                    pin = digest(raw)
                    if kind(path) == "vcf":
                        if declaration["key"] != "allele":
                            raise ValueError("VCF key must be allele")
                        raw = _vcf(raw, declaration.get("assembly"), recipe.get("public", False))
                    loaded[path] = (pin, None, raw)
            info[side], index, data[side] = loaded[path]
            if expect and info[side] != expect:
                raise ValueError("local Lamin artifact differs from its trusted digest")
            if index:
                info[side + "_index"] = index
        if projected:
            info["projected"] = True
        metadata = dict(key=declaration["key"], where=declaration.get("where", {}),
                        identity=declaration.get("identity", []), check_bh=declaration.get("check_bh", False),
                        delimiter="," if not projected and declaration["path"].endswith(".csv") else "\t",
                        observed_on=declaration.get("observed_on"), retracted=declaration.get("retracted"))
        if "evidence_type" in declaration:
            if declaration["evidence_type"] not in session.EVIDENCE_TYPES:
                raise ValueError("invalid evidence type")
            metadata["evidence_type"] = declaration["evidence_type"]
        if "family" in declaration:
            family = _read(root, declaration["family"])
            ids = family.decode().splitlines()
            if (not metadata["check_bh"] or not ids or len(set(ids)) != len(ids) or not all(ids)):
                raise ValueError("BH family must declare distinct tested identifiers")
            info["family_sha256"] = digest(family)
            from .observed_facts import table
            for raw in data.values():
                if set(ids) != set(table(raw, metadata)[1]):
                    raise ValueError("BH family differs from the full declared set")
        elif metadata["check_bh"]:
            raise ValueError("linked BH checks require an explicit family file")
        yield alias, declaration, data, info, metadata


def _compile(owner, fields, recipes, priors=None):
    def field(path):
        if not isinstance(path, list) or len(path) != 3 or not all(isinstance(s, str) for s in path):
            raise ValueError("field requires table, row and column")
        return fields[path[0]][path[1]][path[2]]

    def expression(spec, depth=1):
        if depth > claim_v3.MAX_DEPTH or not isinstance(spec, list) or not spec:
            raise ValueError("invalid recipe expression")
        op, *args = spec
        if op in ("all", "any", "merge", "not"):
            return owner._join(op, *(expression(x, depth + 1) for x in args))
        if op in ("==", "!=", "<", "<=", ">", ">=", "between", "in") and len(args) == 2:
            return field(args[0])._test(op, args[1])
        if op == "labels" and len(args) == 4:
            return field(args[0]).classify(supports=args[1], refutes=args[2], conflicts=args[3])
        if op == "posterior" and len(args) == 3:
            return owner.posterior(*(field(x) for x in args[0]), prior=args[1], minimum=args[2])
        if op == "meta" and len(args) == 3:
            return owner.meta(*[(field(a), field(b)) for a, b in args[0]], minimum=args[1], max_i2=args[2])
        if op == "loo" and len(args) == 2:
            return owner.leave_one_out(*(field(x) for x in args[0]), minimum=args[1])
        if op == "agreement" and len(args) == 1 and len(args[0]) >= 2:
            values = [field(x) for x in args[0]]
            return owner._join("all", *(v > 0 for v in values)) | owner._join("all", *(v < 0 for v in values))
        raise ValueError("unsupported recipe predicate")
    for name, spec in recipes.items():
        owner.claim(name, expression(spec))
    if priors is not None:
        for action, prior in priors.items():
            if set(prior) != {"source", "model"}:
                raise ValueError("expected a prior source and model")
            owner.prior(action, field(prior["source"]), model=prior["model"])


def _checks(recipe, aliases):
    checks = recipe.get("checks", [])
    if not isinstance(checks, list) or not all(isinstance(c, dict) for c in checks):
        raise ValueError("expected a list of design checks")
    return [{k: aliases[v] if k in ("table", "left", "right") else v for k, v in c.items()} for c in checks]


def connect(review):
    """Reconstruct live edges against the archived bytes before showing or publishing the graph."""
    config, doc = review.config, review.doc
    root = review.path.parent.resolve()
    recipe, pipeline, _ = _context(root, config["links"], bool(review.legacy_reader))
    if (recipe["name"] != config["name"] or recipe.get("public", False) != config["public"]
            or len(recipe["tables"]) != len(review.events)):
        raise ValueError("plan differs from the session")
    if pipeline:
        doc["sources"]["pipeline"] = pipeline
    aliases = {}
    review.table_context = {}
    for event, (alias, item, data, info, meta) in zip(review.events, _tables(root, recipe, legacy=bool(review.legacy_reader))):
        if (event["kind"] != "table" or any(event[k] != v for k, v in meta.items())
                or any(event[k] != digest(data[k]) for k in data)):
            raise ValueError("changed table or selector")
        if item.get("evidence_type") != event.get("evidence_type"):
            raise ValueError("changed evidence type")
        if pipeline and item.get("assembly") and pipeline["labels"].get("genome", item["assembly"]) != item["assembly"]:
            raise ValueError("incompatible VCF genome")
        destination = doc["sources"] if item["role"] == "source" else doc["artifacts"]
        destination.setdefault("tables", {})[alias] = dict(info, handle=event["handle"], key=item["key"])
        aliases[alias] = event["handle"]
        review.table_context[event["handle"]] = dict(alias=alias, role=item["role"],
                                                       assembly=item.get("assembly"), current=info["current"],
                                                       baseline=info["baseline"], projected=info.get("projected", False))
    # Replay the data-only expression compiler without writing a second lock.
    compiler = session.Session(config["name"], root=root)
    compiler._active = True
    _compile(compiler, {k: session.Field(compiler, v) for k, v in aliases.items()}, recipe["claims"], recipe.get("priors"))
    if (compiler.roots != config["roots"] or compiler.nodes != config["nodes"]
            or compiler.priors != config.get("priors", {})
            or _checks(recipe, aliases) != config.get("checks", [])):
        raise ValueError("changed rule graph")
    paper, bindings = recipe.get("paper"), recipe.get("bindings", [])
    if bool(paper) != bool(bindings):
        raise ValueError("use paper and bindings together")
    if paper:
        doc["bindings"] = watch_lock.bind(safe_path(root, paper), bindings)
        for entry in doc["bindings"]["bindings"]:
            if entry["claim"] not in review.rows:
                raise ValueError("unknown bound claim")
            records = (v for k in review.leaves(entry["claim"])
                       for v in review.facts[k]["current"]["observations"])
            if not any(entry["reference"] in (v["path"][0], *v.get("identity", {}).values()) for v in records):
                raise ValueError("paper reference must identify an observation of this claim")
        doc["inputs"].update(paper=paper, bindings=bindings)
    doc["graph_sha256"] = execution.digest([doc["graph_sha256"], doc["sources"], doc["artifacts"], doc["bindings"]])


def command(argv):
    p = argparse.ArgumentParser(prog="bm lock", allow_abbrev=False, description=__doc__)
    p.add_argument("--plan", required=True, help="data-only recipe relative to --root")
    p.add_argument("--root", type=Path, default=Path.cwd())
    p.add_argument("--workflow", type=adapter.pipeline, metavar="OWNER/NAME")
    p.add_argument("--revision")
    p.add_argument("--params")
    p.add_argument("--preflight", action="store_true")
    p.add_argument("--expect-sources")
    opts = p.parse_args(argv)
    root = opts.root.resolve(strict=True)
    flow = {}
    if any((opts.workflow, opts.revision, opts.params)):
        if not all((opts.workflow, opts.revision, opts.params)):
            p.error("provide workflow, revision and params together")
        flow = dict(workflow=opts.workflow, revision=opts.revision)
        if opts.params == "-":
            raw = sys.stdin.buffer.read(adapter.MAX_PARAMS + 1)
            if len(raw) > adapter.MAX_PARAMS:
                raise ValueError("oversize inline workflow parameters")
            flow["inline"] = claims._decode(raw)
        else:
            flow["params"] = opts.params
    links = dict(plan=opts.plan, flow=flow)
    try:
        recipe, _, pin = _context(root, links)
        if opts.expect_sources is not None and pin != opts.expect_sources:
            raise ValueError("reference or plan changed during workflow")
        if opts.preflight:
            print(pin)
            return 0
        with session.Session(recipe["name"], root=root, public=recipe.get("public", False)) as s:
            s.links = dict(links, source_pin=pin)
            fields = {}
            for alias, _, data, _, meta in _tables(root, recipe):
                fields[alias] = s._append("table", data["current"], before=data["baseline"], **meta)
            _compile(s, fields, recipe["claims"], recipe.get("priors"))
            s.checks = _checks(recipe, {k: field.handle for k, field in fields.items()})
        print(json.dumps(s.receipt))
        return 0
    except (KeyError, TypeError, AttributeError, csv.Error, EOFError, IndexError, RecursionError, OverflowError) as exc:
        raise ValueError("invalid linked study") from exc


def profile(pack, name, version, row):
    """Lint a data-only profile on two embedded synthetic controls, without resolving any external paths."""
    from tempfile import TemporaryDirectory
    from . import session_review
    if (set(pack) != {"name", "version", "scope", "profile", "bh", "claims", "controls", "expected"}
            or name != pack["name"] or version != pack["version"] or type(pack["bh"]) is not bool
            or not isinstance(pack["scope"], str) or not pack["scope"].strip() or len(pack["controls"]) != 2
            or not isinstance(pack["claims"], dict) or not pack["claims"]):
        raise ValueError("invalid profile")
    before, current = pack["controls"]
    if (not isinstance(before, dict) or not isinstance(current, dict) or not before
            or set(before) != set(current) or "item_id" in before
            or not all(re.fullmatch("[A-Za-z][A-Za-z0-9_]*", col) for col in before)):
        raise ValueError("invalid profile controls")
    def replace(obj, value):
        if isinstance(obj, list):
            return [replace(x, value) for x in obj]
        return value if obj == "@row" else obj
    def rules(value):
        return {k: replace(expr, value) for k, expr in pack["claims"].items()}
    with TemporaryDirectory() as folder:
        root = Path(folder)
        for side, cols in (("before", before), ("current", current)):
            with (root / (side + ".tsv")).open("w", newline="", encoding="utf-8") as stream:
                writer = csv.DictWriter(stream, ["item_id", *before], delimiter="\t")
                writer.writeheader()
                writer.writerow(dict(cols, item_id="Example"))
                if pack["bh"]:
                    writer.writerow(dict(cols, item_id="Other", pvalue=0.5, padj=0.5))
        with session.Session("controls", root=root, public=True) as s:
            field = s.bind_table(root / "current.tsv", before=root / "before.tsv", key="item_id", check_bh=pack["bh"])
            _compile(s, {"evidence": field}, rules("Example"))
        model = session_review.load(s.lock, s.receipt["sha256"])
        observed = {k: [r["baseline"], r["current"]] for k, r in model.rows.items()}
        if observed != pack["expected"] or any(pair != ["supported", "falsified"] for pair in observed.values()):
            raise ValueError("profile positive or negative control failed")
        if any(ref["path"][0] != "Example" for node in s.nodes.values() for ref in node.get("inputs", [])):
            raise ValueError("profile must select the supplied item")
    table = dict(path="evidence.tsv", role="artifact", key="item_id")
    if pack["bh"]:
        table.update(family="family.txt", check_bh=True)
    return dict(name=name.split("/")[1], public=False, tables={"evidence": table}, claims=rules(row)), observed
