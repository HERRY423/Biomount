"""Offline transfer of explicitly selected, untrusted discovery results into a project."""

import argparse
import hashlib
import json
import os
import re
import tempfile
from pathlib import Path

from . import policy, variants
from .local.pubmed import pmid
from .projects import PROJECT_FORMAT, Project, _identifier, json_bytes
from .reference import CONTIGS, Sequence, chromosome

INPUT_FORMAT = "biomount.discovery.v1"
RECEIPT_FORMAT = "biomount.discovery-receipt.v1"
FIELDS = {"gene": "genes", "variant": "variants", "paper": "papers"}
MAX_BYTES = 32 * 1024 * 1024


def sha(data):
    return hashlib.sha256(data).hexdigest()


def bounded(path):
    with path.open("rb") as stream:
        raw = stream.read(MAX_BYTES + 1)
    if len(raw) > MAX_BYTES:
        raise ValueError("discovery file exceeds the 32 MiB limit")
    return raw


def payload(raw):
    obj = json.loads(raw)
    if isinstance(obj, dict) and obj.get("jsonrpc") == "2.0":
        if "error" in obj or "result" not in obj:
            raise ValueError("unsuccessful MCP response")
        obj = obj["result"]
    if isinstance(obj, dict) and ("structuredContent" in obj or "isError" in obj
                                  or ("content" in obj and obj.keys() <= {"content", "_meta"})):
        if obj.get("isError"):
            raise ValueError("unsuccessful MCP tool result")
        if "structuredContent" in obj:
            obj = obj["structuredContent"]
        else:
            blocks = obj["content"]
            if not (isinstance(blocks, list) and len(blocks) == 1 and isinstance(blocks[0], dict)
                    and blocks[0].get("type") == "text"):
                raise ValueError("expected one JSON text block or structuredContent")
            obj = json.loads(blocks[0]["text"])
    if not isinstance(obj, (dict, list)) or (isinstance(obj, dict) and ("error" in obj or obj.get("isError"))):
        raise ValueError("expected a successful JSON discovery result")
    meta = obj.get("_meta") if isinstance(obj, dict) else None
    if isinstance(meta, dict) and meta.get("not_found") is True:
        raise ValueError("provider reported no matching record")
    return obj


def at(value, pointer):
    if not isinstance(pointer, str) or (pointer and not pointer.startswith("/")) or re.search(r"~(?![01])", pointer):
        raise ValueError("invalid JSON Pointer")
    for token in pointer.split("/")[1:]:
        token = token.replace("~1", "/").replace("~0", "~")
        if isinstance(value, list) and re.fullmatch(r"0|[1-9][0-9]*", token):
            index = int(token)
            if index < len(value):
                value = value[index]
                continue
        elif isinstance(value, dict) and token in value:
            value = value[token]
            continue
        raise ValueError(f"discovery pointer does not resolve: {pointer}")
    return value


def assembly_name(value):
    for tag, names in (("GRCh37", ("hg19", "grch37")), ("GRCh38", ("hg38", "grch38"))):
        if isinstance(value, str) and (value.strip().casefold() in names or re.fullmatch(tag + r"\.p\d+", value.strip(), re.I)):
            return tag
    raise ValueError("unknown source assembly")


def allele_id(raw, assembly, source_build):
    if not isinstance(raw, str):
        raise ValueError("expected an explicit genomic allele")
    raw = raw.strip()
    if source_build is not None and assembly_name(source_build) != assembly:
        raise ValueError("assembly_mismatch")
    prefix, sep, rest = raw.partition(":")
    if sep and prefix.casefold() in ("hg19", "hg38", "grch37", "grch38"):
        if assembly_name(prefix) != assembly:
            raise ValueError("assembly_mismatch")
        raw, source_build = rest, assembly
    match = re.fullmatch(r"(NC_[0-9]+\.[0-9]+|(?:chr)?(?:[0-9]+|X|Y|M|MT)):g\.([1-9][0-9]*)([ACGT])>([ACGT])",
                         raw, re.IGNORECASE)
    if match:
        contig = chromosome(assembly, match[1])
        if not source_build and not match[1].upper().startswith("NC_"):
            raise ValueError("source_assembly_required")
        raw = f"{contig.accession}:{int(match[2])-1}:{match[3]}:{match[4]}"
    if not variants.SPDI.fullmatch(raw.upper()) and not source_build:
        raise ValueError("source_assembly_required_or_versioned_SPDI")
    return _identifier("variants", raw, assembly)


def variant_candidate(raw, assembly, source_build):
    ident = allele_id(raw, assembly, source_build)
    edit = variants.parse_edit(ident, assembly)
    identity = variants.identify(edit, Sequence(edit.contig, online=False, capture=False))
    if not identity.get("vrs_id"):
        raise ValueError(identity["status"])
    return {"identifier": ident, "vrs_id": identity["vrs_id"], "spdi": identity["spdi"],
            "refget": edit.contig.refget, "vrs_version": identity["vrs_version"],
            "ref_check": "resolved_by_length" if isinstance(edit.deleted, int) else "match"}


def providers(values):
    if (not isinstance(values, list) or not values or
            any(not isinstance(v, str) or not v.strip() or len(v) > 100 or not v.isprintable() for v in values)):
        raise ValueError("each capture needs a nonempty list of source providers")
    return sorted(set(values))


def native_choices(obj, entity):
    kind = "paper" if entity == "article" else entity
    fields = {"gene": ("symbol",), "paper": ("pmid",), "variant": ("canonical_spdi", "spdi", "id", "rsid")}
    if kind not in fields:
        raise ValueError("use explicit select pointers for this discovery entity")
    if isinstance(obj, dict) and "results" in obj:
        if not isinstance(obj["results"], list):
            raise ValueError("expected BioMCP results array")
        rows = [(f"/results/{i}", row) for i, row in enumerate(obj["results"])]
    elif isinstance(obj, list):
        rows = [(f"/{i}", row) for i, row in enumerate(obj)]
    else:
        rows = [("", obj)]
    choices = []
    for prefix, row in rows:
        if not isinstance(row, dict):
            raise ValueError("expected a BioMCP result object")
        key = next((key for key in fields[kind] if row.get(key) is not None), None)
        # Keep unresolvable rows in the receipt, including papers with only a DOI.
        choices.append({"kind": kind, "pointer": prefix + "/" + key if key else prefix})
    return choices


def declared_build(obj, source, choice, assembly):
    builds = []
    accessions = set()
    if "assembly" in source:
        builds.append(source["assembly"])
    if "assembly_pointer" in choice:
        builds.append(at(obj, choice["assembly_pointer"]))
    # Native BioMCP can assign alternative assemblies to the very same spelling.
    # Check the containing record even when the operator specifies a source build.
    row_pointer = choice["pointer"].rpartition("/")[0]
    pointer = row_pointer
    while True:
        parent = at(obj, pointer)
        if isinstance(parent, dict):
            if parent.get("build_ambiguous") is True:
                raise ValueError("ambiguous_source_assembly")
            for key in ("genome_build", "assembly", "assembly_name", "reference_assembly", "build"):
                if parent.get(key) is not None:
                    builds.append(parent[key])
            fields = ("reference_accession", "sequence_accession", "chromosome_accession")
            if pointer == row_pointer:
                fields += ("id", "canonical_spdi", "spdi")
            for field in fields:
                spelling = parent.get(field)
                if not isinstance(spelling, str):
                    continue
                token, sep, rest = spelling.strip().partition(":")
                if sep and token.casefold() in ("hg19", "hg38", "grch37", "grch38"):
                    builds.append(token)
                    token = rest.partition(":")[0]
                if re.fullmatch(r"NC_[0-9]+\.[0-9]+", token, re.I):
                    accession = chromosome(assembly, token).accession
                    accessions.add(accession)
                    other = "GRCh37" if assembly == "GRCh38" else "GRCh38"
                    if (other, accession) not in CONTIGS:
                        builds.append(assembly)
        if not pointer:
            break
        pointer = pointer.rpartition("/")[0]
    declared = {assembly_name(value) for value in builds}
    if len(declared) > 1:
        raise ValueError("source assembly declarations disagree")
    build = next(iter(declared), None)
    if accessions:
        selected = allele_id(at(obj, choice["pointer"]), assembly, build)
        if accessions != {variants.parse_edit(selected, assembly).contig.accession}:
            raise ValueError("selected allele and source reference accession disagree")
    return build


def candidates(obj, source, assembly):
    if ("select" in source) == ("entity" in source):
        raise ValueError("supply either an entity or select pointers per source")
    choices = native_choices(obj, source["entity"]) if "entity" in source else source["select"]
    if not isinstance(choices, list):
        raise ValueError("each capture needs a select array of typed JSON Pointers")
    selected = []
    for choice in choices:
        if not isinstance(choice, dict) or set(choice) - {"kind", "pointer", "assembly_pointer"}:
            raise ValueError("invalid discovery selection")
        kind, pointer = choice.get("kind"), choice.get("pointer")
        if kind not in FIELDS:
            raise ValueError("select a gene, variant or paper")
        value = at(obj, pointer)
        item = {"kind": kind, "pointer": pointer}
        if "assembly_pointer" in choice:
            item["assembly_pointer"] = choice["assembly_pointer"]
        try:
            if kind == "variant":
                item.update(variant_candidate(value, assembly, declared_build(obj, source, choice, assembly)))
            elif kind == "paper":
                item["identifier"] = pmid(value)
            else:
                item["identifier"] = _identifier("genes", value, assembly)
            item["status"] = "selected"
        except ValueError as exc:
            item.update(status="unresolved", reason=str(exc))
        selected.append(item)
    return selected


def read_receipt(project):
    if project.source_root is None:
        raise ValueError("load the discovery project from its portable project.json")
    from .snapshots import safe_path
    raw = bounded(safe_path(project.source_root, "discovery.json"))
    if sha(raw) != project.discovery_sha256:
        raise ValueError("discovery receipt digest mismatch")
    receipt = json.loads(raw)
    if receipt.get("format") != RECEIPT_FORMAT or receipt.get("assembly") != project.assembly:
        raise ValueError("incompatible discovery receipt")
    return raw, receipt


def source_bytes(root, digest):
    from .snapshots import safe_path
    if not isinstance(digest, str) or not re.fullmatch("[a-f0-9]{64}", digest):
        raise ValueError("invalid discovery source digest")
    raw = bounded(safe_path(root, f"sources/{digest}.bin"))
    if sha(raw) != digest:
        raise ValueError("discovery source digest mismatch")
    return raw


def verify_source(source, raw, assembly):
    obj = payload(raw)
    for item in source["candidates"]:
        value = at(obj, item["pointer"])
        if item["status"] == "unresolved":
            continue
        if item["status"] != "selected":
            raise ValueError("invalid discovery selection status")
        kind = item["kind"]
        if kind == "variant":
            build = declared_build(obj, source, item, assembly)
            identifier = allele_id(value, assembly, build)
            edit = variants.parse_edit(identifier, assembly)
            contig = edit.contig
            if (not isinstance(item.get("spdi"), str) or not variants.SPDI.fullmatch(item["spdi"])
                    or variants.parse_edit(item["spdi"], assembly).contig != contig or item.get("refget") != contig.refget
                    or item.get("vrs_version") != "2.0" or item.get("ref_check") != ("resolved_by_length" if isinstance(edit.deleted, int) else "match")):
                raise ValueError("discovery reference and selected allele disagree")
        elif kind == "paper":
            identifier = pmid(value)
        elif kind == "gene":
            identifier = _identifier("genes", value, assembly)
        else:
            raise ValueError("unknown discovery selection kind")
        if identifier != item["identifier"]:
            raise ValueError("selected identifier disagrees with captured response")


def capture(project, writer):
    raw, receipt = read_receipt(project)
    writer.put("discovery.json", raw, "application/json")
    names = set()
    for src in receipt["sources"]:
        names.update(providers(src["providers"]))
        digest = src["sha256"]
        body = source_bytes(project.source_root, digest)
        verify_source(src, body, project.assembly)
        writer.put(f"sources/{digest}.bin", body, "application/octet-stream")
    return names


def links(receipt, index):
    by_id = {(r["kind"], alias): r for r in index["records"] for alias in [r["identifier"], *r.get("aliases", [])]}
    result = []
    for source in receipt["sources"]:
        for item in source["candidates"]:
            if item["status"] == "selected":
                record = by_id.get((item["kind"], item["identifier"]))
                if record is None:
                    raise ValueError("discovery candidate is missing from the project evidence index")
                link = {"source_sha256": source["sha256"], "pointer": item["pointer"], "record": record["path"]}
                if item["kind"] == "variant":
                    observed = record.get("vrs_id")
                    if observed and (observed != item["vrs_id"] or index["alleles"][observed]["spdi"] != item["spdi"]):
                        raise ValueError("discovery identity disagrees with the normalized frozen allele")
                    link.update(ingest_vrs_id=item["vrs_id"], frozen_vrs_id=observed,
                                identity_match=(observed == item["vrs_id"]) if observed else None)
                result.append(link)
    return result


def ingest(plan_path, output):
    path = Path(plan_path).resolve()
    return ingest_plan(json.loads(bounded(path)), path.parent, Path(output).absolute())


def ingest_plan(plan, base, output):
    if not isinstance(plan, dict) or set(plan) != {"format", "project", "sources"} or plan["format"] != INPUT_FORMAT:
        raise ValueError(f"expected {INPUT_FORMAT} with project and sources")
    config, sources = plan["project"], plan["sources"]
    if not isinstance(config, dict) or set(config) & {"format", "discovery_sha256", *FIELDS.values()}:
        raise ValueError("project selections must come from the captured evidence")
    if not isinstance(sources, list) or not sources:
        raise ValueError("expected at least one discovery capture")
    assembly = config.get("assembly")
    if assembly not in ("GRCh37", "GRCh38"):
        raise ValueError("declare the project assembly")
    spec = {"format": PROJECT_FORMAT, "privacy": "offline", **config}
    receipt = {"format": RECEIPT_FORMAT, "assembly": assembly, "sources": []}
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent, prefix=".ingest-") as work, policy.mount("offline"):
        stage = Path(work) / "bundle"
        stage.mkdir(mode=0o700)
        (stage / "sources").mkdir(mode=0o700)
        for source in sources:
            if not isinstance(source, dict) or set(source) - {"file", "providers", "select", "entity", "assembly", "operation", "version"}:
                raise ValueError("invalid discovery source descriptor")
            name = source.get("file")
            if not isinstance(name, str) or not name or Path(name).is_absolute():
                raise ValueError("source file must be relative to the plan")
            path = (base / name).resolve()
            if base not in path.parents:
                raise ValueError("source file escapes the plan directory")
            raw = bounded(path)
            digest = sha(raw)
            selection = candidates(payload(raw), source, assembly)
            entry = {"sha256": digest, "providers": providers(source.get("providers")), "candidates": selection}
            for key in ("operation", "version"):
                if key in source:
                    v = source[key]
                    if not isinstance(v, str) or not v.isprintable() or not v.strip() or len(v) > 500:
                        raise ValueError(f"invalid discovery source {key}")
                    entry[key] = v
            if "assembly" in source:
                entry["assembly"] = assembly_name(source["assembly"])
            receipt["sources"].append(entry)
            for item in selection:
                if item["status"] == "selected":
                    spec.setdefault(FIELDS[item["kind"]], []).append(item["identifier"])
            (stage / "sources" / (digest + ".bin")).write_bytes(raw)
        raw = json_bytes(receipt)
        if len(raw) > MAX_BYTES:
            raise ValueError("discovery receipt exceeds the 32 MiB limit")
        if not any(spec.get(k) for k in FIELDS.values()):
            reasons = sorted({i["reason"] for src in receipt["sources"] for i in src["candidates"] if "reason" in i})
            raise ValueError("no candidates selected: " + ", ".join(reasons))
        spec["discovery_sha256"] = sha(raw)
        project = Project.parse(spec)
        (stage / "project.json").write_bytes(json_bytes(project.spec()))
        (stage / "discovery.json").write_bytes(raw)
        from .storage import locked
        with locked(output.parent / ".biomount-ingest.lock"):
            if output.exists() or output.is_symlink():
                if output.is_symlink() or not output.is_dir():
                    raise ValueError("output already exists")
                for p in stage.rglob("*"):
                    dest = output / p.relative_to(stage)
                    if dest.is_symlink() or (p.is_file() and (not dest.is_file() or bounded(dest) != p.read_bytes())):
                        raise ValueError("output contains a different or damaged discovery bundle")
                if {p.relative_to(stage) for p in stage.rglob("*")} != {p.relative_to(output) for p in output.rglob("*")}:
                    raise ValueError("output contains a different discovery bundle")
            else:
                stage.rename(output)
    unresolved = [i for src in receipt["sources"] for i in src["candidates"] if i["status"] == "unresolved"]
    return {"project": str(output / "project.json"), "discovery_sha256": sha(raw), "sources": len(sources),
            "genes": len(project.genes), "alleles": len({i["vrs_id"] for src in receipt["sources"]
                                                        for i in src["candidates"] if "vrs_id" in i}),
            "papers": len(project.papers), "unresolved": len(unresolved)}


def command(argv):
    parser = argparse.ArgumentParser(prog="biomount project")
    sub = parser.add_subparsers(dest="action", required=True)
    cmd = sub.add_parser("ingest", help="import selected candidates from archived discovery responses")
    inputs = cmd.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--input", help="discovery JSON plan")
    inputs.add_argument("--from-biomcp", nargs=2, action="append", metavar=("ENTITY", "FILE"),
                        help="select identifiers from a native gene, variant or article result; repeat per capture")
    cmd.add_argument("--name", help="project slug for native captures")
    cmd.add_argument("--assembly", choices=("GRCh37", "GRCh38"), help="project assembly for native captures")
    cmd.add_argument("--provider", action="append", help="additional source attribution for native captures")
    cmd.add_argument("--sample-derived", action="store_true", help="mark all selected entity types as sample-derived")
    cmd.add_argument("--out", required=True, help="portable project directory")
    opts = parser.parse_args(argv)
    if opts.input:
        if opts.name or opts.assembly or opts.provider or opts.sample_derived:
            parser.error("use the plan to set project and source metadata with --input")
        result = ingest(opts.input, opts.out)
    else:
        if not opts.name or not opts.assembly:
            parser.error("--from-biomcp requires --name and --assembly")
        if any(entity not in ("gene", "article", "paper", "variant") for entity, _ in opts.from_biomcp):
            parser.error("use gene, variant or article with --from-biomcp")
        paths = [Path(file).resolve() for _, file in opts.from_biomcp]
        base = Path(os.path.commonpath([path.parent for path in paths]))
        sources = [{"file": str(path.relative_to(base)), "entity": kind, "providers": ["BioMCP", *(opts.provider or [])]}
                   for (kind, _), path in zip(opts.from_biomcp, paths)]
        project = {"name": opts.name, "assembly": opts.assembly}
        if opts.sample_derived:
            project["sample_derived"] = sorted({FIELDS["paper" if s["entity"] == "article" else s["entity"]] for s in sources})
        result = ingest_plan({"format": INPUT_FORMAT, "project": project, "sources": sources}, base, Path(opts.out).absolute())
    print(json.dumps(result, sort_keys=True))
    return 0
