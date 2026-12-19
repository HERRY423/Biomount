"""Offline, replayable locks for declared Nextflow references and external table cells."""

import argparse
import csv
import json
import os
from pathlib import Path
import re
import sys

from . import capture, claims, execution, readset, row_evidence
from .local import _stamp
from .projects import json_bytes
from .snapshots import digest, safe_path


def pipeline(value):
    """Treat workflow names only as bounded provenance labels, never as paths or URLs."""
    if (not isinstance(value, str) or ".." in value or not re.fullmatch(
            r"[A-Za-z0-9][A-Za-z0-9_-]{0,62}/[A-Za-z0-9][A-Za-z0-9_.-]{0,126}", value)):
        raise ValueError("expected an owner/workflow label")
    return value


REFERENCES = {"fasta", "gtf", "gencode_gtf", "vep_cache", "vep_cache_path", "clinvar", "clinvar_vcf",
              "gnomad", "gnomad_vcf", "gnomad_genomes", "gnomad_exomes", "transcript_fasta"}
LABELS = {"genome", "vep_genome", "vep_species", "vep_cache_version", "vep_version", "clinvar_version",
          "gnomad_version", "gencode_version"}
LABEL = re.compile(r"[a-zA-Z0-9][a-zA-Z0-9._+-]{0,127}")
MAX_PARAMS = 4 << 20
# Explicit local identifier contracts. Never infer an ortholog from a symbol.
TAXA = {"9606": r"ENSG[0-9]{11}|HGNC:[1-9][0-9]*",
        "10090": r"ENSMUSG[0-9]{11}|MGI:[1-9][0-9]*",
        "7955": r"ENSDARG[0-9]{11}|ZDB-GENE-[0-9]+-[0-9]+",
        "3702": r"AT[1-5MC]G[0-9]{5}"}


def _protein_accessions(value):
    """UniProt's primary accession syntax for explicitly curated cross-reference columns."""
    ids = value.split("|")
    pattern = r"[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2}"
    if len(set(ids)) != len(ids) or not all(re.fullmatch(pattern, code) for code in ids):
        raise ValueError("expected distinct UniProt accessions")
    return ["uniprot:" + code for code in ids]


def _identity(row, taxon):
    if not re.fullmatch(TAXA[taxon], row):
        raise ValueError("expected a supported, unversioned gene ID for the selected taxon")
    if row.startswith("ENS"):
        curie = "ensembl:" + row
    elif row.startswith(("HGNC:", "MGI:")):
        curie = row.lower()
    else:
        curie = ("zfin:" if row.startswith("ZDB") else "tair:") + row
    return {"taxon": "ncbitaxon:" + taxon, "curie": curie, "resolver": "https://bioregistry.io/" + curie}


def _allele(row, assembly):
    from . import reference, variants
    edit = variants.parse_edit(row, assembly)
    result = variants.identify(edit, reference.Sequence(edit.contig, online=False, capture=False))
    if result["status"] != "normalized":
        raise ValueError("cannot establish VRS identity from the local reference")
    return {"assembly": assembly, "vrs_id": result["vrs_id"], "spdi": result["spdi"],
            "vrs_version": result["vrs_version"], "refget": edit.contig.refget}


def _hash_file(path):
    if path.is_symlink() or not path.is_file():
        raise ValueError("expected a local reference file")
    stamp = _stamp(path)
    result = capture._hash_artifact(path)
    if not result["size"] or stamp != _stamp(path):
        raise ValueError("empty or changing reference file")
    return result


def _reference(root, name):
    if not isinstance(name, str) or not name:
        raise ValueError("expected a reference path")
    relative = Path(name).relative_to(root) if Path(name).is_absolute() else Path(name)
    path = safe_path(root, relative.as_posix())
    if path == root:
        raise ValueError("choose a reference below the input root")
    if not path.is_dir():
        return _hash_file(path)
    # Hash the relative layout of extracted caches too. Fail on unreadable directories.
    def fail(error):
        raise error
    files = {}
    for base, directories, names in os.walk(path, onerror=fail):
        if any((Path(base) / entry).is_symlink() for entry in directories):
            raise ValueError("reference cache contains a linked directory")
        for filename in names:
            child = Path(base) / filename
            files[child.relative_to(path).as_posix()] = _hash_file(child)
    if not files:
        raise ValueError("empty reference cache")
    return {"tree_sha256": execution.digest(files), "files": len(files), "size": sum(v["size"] for v in files.values())}


def _cell(path, key, row, column, family, taxon, assembly, *, columns=()):
    """Read an exact, unique row. BH needs an independent inventory of tested IDs."""
    if not all(s and s.isprintable() and len(s) <= 256 for s in (key, row, column)) or key == column:
        raise ValueError("supply a distinct --key, --row and --column for --table")
    stamp = _stamp(path)
    hashed = _hash_file(path)
    seen, pairs, selected = set(), [], None
    delimiter = "," if path.suffix.lower() == ".csv" else "\t"
    with path.open("r", encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter=delimiter, strict=True)
        fields = next(reader, [])
        needed = {key, column, *columns} | ({"pvalue", "padj"} if family else set())
        if (not needed <= set(fields) or not all(fields) or len(fields) != len(set(fields))):
            raise ValueError("missing or duplicate output columns")
        for values in reader:
            if len(values) != len(fields) or len(seen) >= 1_000_000:
                raise ValueError("malformed or oversized output table")
            record = dict(zip(fields, values))
            item = record[key]
            if not item or len(item) > 256 or not item.isprintable() or item in seen:
                raise ValueError("missing or duplicate row identity")
            seen.add(item)
            if item == row:
                value = record[column]
                if not columns and (not value.strip() or len(value) > 4096 or not value.isprintable()
                        or value.strip().lower() in {"na", "nan", "null", "."}):
                    raise ValueError("unresolved table cell")
                selected = {"key": key, "row": row, "column": column, "value": value,
                            "row_sha256": execution.digest(record)}
                if columns:
                    selected["cells"] = {name: record[name] for name in columns}
                    del selected["value"]
            if family:
                if any(not re.fullmatch(r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][+-]?[0-9]+)?", record[name])
                       for name in ("pvalue", "padj")):
                    raise ValueError("expected decimal probabilities")
                p, q = (claims.parse_float(record[name]) for name in ("pvalue", "padj"))
                if not 0 <= p <= q <= 1:
                    raise ValueError("invalid tested p or adjusted p")
                pairs.append((p, q))
    if not selected or stamp != _stamp(path):
        raise ValueError("row absent or table changed during parsing")
    if assembly:
        selected["identity"] = _allele(row, assembly)
    if taxon:
        selected["identity"] = _identity(row, taxon)
        if not columns and column == "uniprot_ids":
            selected["protein_curies"] = _protein_accessions(selected["value"])
    if family:
        before = _stamp(family)
        inventory = _hash_file(family)
        with family.open(encoding="utf-8-sig") as stream:
            expected = set()
            for line in stream:
                item = line.rstrip("\r\n")
                if item not in seen or item in expected:
                    raise ValueError("unexpected or duplicate tested ID")
                expected.add(item)
        if before != _stamp(family) or len(expected) != len(seen) or expected != seen:
            raise ValueError("expected the complete tested family")
        row_evidence._check_adjustment({"external": pairs})
        selected["bh"] = {"tested": len(pairs), "family": inventory}
    return {**hashed, "selection": selected}


def lock(args, raw, *, columns=()):
    pipeline(args.workflow)
    if len(raw) > MAX_PARAMS:
        raise ValueError("workflow parameters exceed 4 MiB")
    params = capture._json(raw)
    root = args.root.resolve(strict=True)
    if not isinstance(params, dict) or not LABEL.fullmatch(args.revision) or not root.is_dir():
        raise ValueError("expected a parameters object, workflow revision and local input root")
    labels, references = {}, {}
    for key, value in sorted(params.items()):
        if value is None or value == "":
            continue
        if key in LABELS:
            if type(value) not in (int, str) or not LABEL.fullmatch(str(value)):
                raise ValueError(f"invalid release label for {key}")
            labels[key] = str(value)
        elif key in REFERENCES:
            references[key] = _reference(root, value)
            if "tree_sha256" in references[key] and args.out.resolve().is_relative_to((root / value).resolve()):
                raise ValueError("place the lock outside input caches")
    if not references and not args.table:
        raise ValueError("no supported local references or output table supplied")
    result = {"workflow": args.workflow, "revision": args.revision, "parameters_sha256": digest(raw),
              "labels": labels, "references": references}
    if args.trace:
        trace = capture._trace(args.trace)
        result["nextflow"] = {k: v for k, v in trace.items() if k != "tasks"}
    if args.table:
        if args.assembly and labels.get("genome", args.assembly) != args.assembly:
            raise ValueError("declared genome differs from the selected assembly")
        result["table"] = _cell(args.table, args.key, args.row, args.column, args.bh_family, args.taxon, args.assembly, columns=columns)
        if args.claim_id is not None:
            result["table"]["claim"] = readset.claim_id(args.claim_id)
        if args.equals is not None and result["table"]["selection"]["value"] != args.equals:
            raise ValueError("external value differs from the expected literal")
    elif any(v is not None for v in (args.key, args.row, args.column, args.bh_family, args.taxon, args.assembly,
                                     args.claim_id, args.equals)):
        raise ValueError("provide --table for output selection")
    return result


def main(argv):
    parser = argparse.ArgumentParser(prog="bm lock", description=__doc__, allow_abbrev=False)
    parser.add_argument("--workflow", type=pipeline, metavar="OWNER/NAME", required=True)
    parser.add_argument("--revision", required=True, help="declared pipeline version or commit")
    parser.add_argument("--params", required=True, help="Nextflow JSON parameters file, or - for stdin")
    parser.add_argument("--root", type=Path, default=Path.cwd(), help="confine parameter paths to this directory")
    parser.add_argument("--trace", type=Path, help="Nextflow execution trace")
    parser.add_argument("--out", type=Path, default=Path("biomount.lock"))
    parser.add_argument("--check", action="store_true", help="replay and compare the existing lock")
    parser.add_argument("--expect", help="pin the lock file SHA-256 when checking")
    parser.add_argument("--table", type=Path, help="explicit external TSV or CSV output")
    parser.add_argument("--key")
    parser.add_argument("--row")
    parser.add_argument("--column")
    parser.add_argument("--claim-id", help="local claim label bound to the selected output cell")
    parser.add_argument("--equals", help="require an exact, unrounded table value")
    identity = parser.add_mutually_exclusive_group()
    identity.add_argument("--assembly", choices=["GRCh37", "GRCh38"], help="normalize a genomic SPDI or chrom-pos-ref-alt row to VRS")
    identity.add_argument("--taxon", choices=TAXA, help="validate and identify an unversioned gene row ID")
    parser.add_argument("--bh-family", type=Path, help="one tested ID per line for strict pvalue/padj checking")
    parser.add_argument("--test", nargs=3, action="append", metavar=("COLUMN", "OP", "VALUE"),
                        help="create a v2 study with typed predicates, repeat for an all-of claim")
    parser.add_argument("--rules", type=Path, help="v3 workflow graph, optionally with @row placeholders")
    parser.add_argument("--before", type=Path, help="prior result with the same key, context and family")
    parser.add_argument("--public-table", action="store_true", help="declare selected aggregate cells sample-free for BCR")
    parser.add_argument("--with-study", action="store_true", help="include sibling snapshots and review.claim")
    parser.add_argument("--paper", type=Path)
    parser.add_argument("--bind", nargs=4, action="append", metavar=("CLAIM", "LINE", "REFERENCE", "OUTPUT"))
    args = parser.parse_args(argv)
    try:
        if args.test or args.rules or args.before or args.public_table or args.with_study or args.paper or args.bind:
            from . import unified
            return unified.create(args)
        if args.params == "-":
            raw = sys.stdin.buffer.read(MAX_PARAMS + 1)
        else:
            with open(args.params, "rb") as stream:
                raw = stream.read(MAX_PARAMS + 1)
        result = lock(args, raw)
        data = json_bytes(result)
        sha = digest(data)
        if args.check:
            with args.out.open("rb") as stream:
                if stream.read(len(data) + 1) != data or (args.expect is not None and args.expect != sha):
                    raise ValueError("workflow lock differs from the local evidence or pin")
        elif args.expect is not None:
            raise ValueError("--expect requires --check")
        else:
            capture._publish(args.out, result)
        print(json.dumps({"workflow": args.workflow, "lock_sha256": sha, "checked": args.check}))
        return 0
    except (ValueError, OSError, csv.Error, RecursionError) as exc:
        print(f"bm lock: {exc}", file=sys.stderr)
        return 2
