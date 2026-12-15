"""Build, read and compare versioned local observations without interpreting a patient."""

import argparse
from contextlib import closing
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import re
import sqlite3
import tempfile
import zlib
from urllib.parse import urlsplit

from .recheck import _private_output


FORMAT = "biomount.domain.v1"
COLUMNS = ("provider", "key", "field", "value", "context", "release", "source_url", "synthetic")
AXES = {
    "germline": ("ClinicalSignificance", "ReviewStatus"),
    "somatic_impact": ("SomaticClinicalImpact", "ReviewStatusClinicalImpact"),
    "oncogenicity": ("Oncogenicity", "ReviewStatusOncogenicity"),
}
PREDICTORS = {"spliceai": ("DS_AG", "DS_AL", "DS_DG", "DS_DL"),
              "alphamissense": ("am_pathogenicity",), "revel": ("score",)}
# Taxonomy IDs and gene namespaces are explicit on both sides of a homology record.
SPECIES = {"9606": ("ENSG", ("GRCh37", "GRCh38")), "10090": ("ENSMUSG", ("GRCm39",)),
           "10116": ("ENSRNOG", ("mRatBN7.2", "GRCr8")), "9544": ("ENSMMUG", ("Mmul_10",))}
GENE = r"ENSG[0-9]{11}"
DISEASE = r"(?:MONDO|EFO|Orphanet|HP|DOID)_[0-9]+"
HGNC = r"HGNC:[1-9][0-9]*"
DIGEST = r"[0-9a-f]{64}"
ACCESSION = r"(?!0{9}(?:@|\Z))(?:[0-9]{9}|[1-9][0-9]{9,11})"
MODEL_KEY = r"chr(?:[1-9]|1[0-9]|2[0-2]|X|Y|MT):[1-9][0-9]{0,8}:[ACGT]+:[ACGT]+:ENST[0-9]{11}"
# These provider-specific measurements are never pooled into a common score.
PROFILES = {
    "clinvar": ("VCV" + ACCESSION + "(?:@RCV" + ACCESSION + ")?", tuple(AXES)),
    "clingen": (HGNC + r"(?:@MONDO:[0-9]{7})?", ("validity", "cspec", "haploinsufficiency", "triplosensitivity")),
    "hpo": (r"OMIM:[0-9]{6}", ("phenotypes",)),
    "ensembl": (r"ENS(?:MUS|RNO|MMU)?G[0-9]{11}@[0-9]+", ("orthologs",)),
    "opentargets": (GENE + "@" + DISEASE, ("score", "evidenceCount")),
    "civic": (r"EID[1-9][0-9]*", ("evidence_level",)),
    "chembl": (r"CHEMBL[1-9][0-9]*", ("target_type",)),
    "cpic": (r"[1-9][0-9]*", ("level",)),
    "pharmgkb": (r"PA[1-9][0-9]*", ("evidence_level",)),
    **{provider: (MODEL_KEY, fields) for provider, fields in PREDICTORS.items()},
}


def _require(valid, message):
    if not valid:
        raise ValueError(message)


def _text(value, limit=256):
    return isinstance(value, str) and 0 < len(value) <= limit and value.isprintable() and value.strip() == value


def _pairs(pairs):
    data = dict(pairs)
    _require(len(data) == len(pairs), "duplicate JSON field")
    return data


def _number(raw):
    value = float(raw)
    _require(math.isfinite(value) and (value or not re.search("[1-9]", raw.lower().split("e")[0])),
             "invalid or underflowing number")
    return value


def _json(raw):
    return json.loads(raw, object_pairs_hook=_pairs, parse_float=_number, parse_constant=_number)


def _encode(value):
    return json.dumps(value, allow_nan=False, sort_keys=True, separators=(",", ":"))


def _selector(provider, key, field):
    _require(_text(provider) and provider in PROFILES, "unknown evidence provider")
    pattern, fields = PROFILES[provider]
    _require(field in fields and _text(key) and re.fullmatch(pattern, key), "invalid provider key or field")


def _source(release, url, synthetic):
    _require(_text(release, 100) and release.lower() not in ("na", "latest", "current", "unknown", "-"),
             "explicit provider release required")
    _require(_text(url, 1024) and type(synthetic) is bool, "invalid source metadata")
    parts = urlsplit(url)
    _require(parts.scheme == "https" and parts.hostname and not parts.username and not parts.password
             and not parts.fragment and not parts.query, "expected HTTPS source URL without credentials or query")


def _species(taxon, assembly, gene):
    _require(taxon in SPECIES, "unsupported species")
    prefix, assemblies = SPECIES[taxon]
    _require(assembly in assemblies and re.fullmatch(prefix + r"[0-9]{11}", gene),
             "gene namespace or assembly disagrees with species")


def _set(value, pattern):
    _require(isinstance(value, list) and value and all(_text(v) and re.fullmatch(pattern, v) for v in value)
             and len(set(value)) == len(value), "expected unique stable identifiers")
    return sorted(value)


def _score(value):
    _require(type(value) in (int, float) and 0 <= value <= 1, "expected a finite unit-interval score")


def _validated(provider, key, field, value, ctx):
    _selector(provider, key, field)
    _require(isinstance(ctx, dict) and all(_text(v) and v not in ("-", "na", "unknown") for v in ctx.values()),
             "context requires explicit non-empty string identifiers")

    def required(*names):
        _require(set(ctx) == set(names), f"expected context fields {', '.join(names)}")

    if provider in ("clinvar", *PREDICTORS):
        _require(ctx.get("taxon") == "9606" and ctx.get("assembly") in ("GRCh37", "GRCh38"),
                 "expected a human reference assembly")
    if provider == "clinvar":
        required("taxon", "assembly", "allele_id", "condition", "setting", "review_status", "revision")
        _require(re.fullmatch(r"[1-9][0-9]*", ctx["allele_id"])
                 and re.fullmatch(r"[1-9][0-9]*|unreported", ctx["revision"]), "invalid allele or revision")
        if ctx["condition"] == "aggregate":
            _require(ctx["setting"] == "aggregate" and "@" not in key, "aggregate scope mismatch")
        else:
            settings = ("diagnostic", "prognostic", "therapeutic") if field == "somatic_impact" else ("disease",)
            _require(re.fullmatch(r"(?:MONDO:[0-9]{7}|NCIT:C[0-9]+|MedGen:C[0-9]+)", ctx["condition"])
                     and ctx["setting"] in settings, "expected disease and indication")
        _require(_text(value) and value not in ("-", "na"), "missing ClinVar classification")
        if field == "somatic_impact":
            _require(value in ("Tier I", "Tier II", "Tier III", "Tier IV"), "expected a single clinical impact tier")
        elif field == "oncogenicity":
            _require(value in ("Oncogenic", "Likely oncogenic", "Uncertain significance", "Likely benign", "Benign",
                               "Conflicting classifications of oncogenicity"), "unsupported oncogenicity classification")
        else:
            from .clinvar_variants import classification
            _require(classification(value) is not None, "unsupported germline classification")
    elif provider in PREDICTORS:
        required("taxon", "assembly", "transcript", "model", "calibration")
        _, _, ref, alt, transcript = key.split(":")
        _require(ref != alt and re.fullmatch(transcript + r"\.[1-9][0-9]*", ctx["transcript"]),
                 "expected a changed allele and matching versioned transcript")
        if provider != "spliceai":
            _require(len(ref) == len(alt) == 1, "expected single-base missense substitution")
        _score(value)
    elif provider == "ensembl":
        required("taxon", "assembly", "sequence_sha256", "target_taxon", "target_assembly", "target_sequence_sha256")
        gene, target = key.split("@")
        _species(ctx["taxon"], ctx["assembly"], gene)
        _require(target == ctx["target_taxon"] and target != ctx["taxon"]
                 and all(re.fullmatch(DIGEST, ctx[k]) for k in ("sequence_sha256", "target_sequence_sha256")),
                 "expected distinct species and reference digests")
        value = _set(value, r"ENS[A-Z]+[0-9]{11}")
        for other in value:
            _species(target, ctx["target_assembly"], other)
    elif provider == "clingen":
        if field in ("validity", "cspec"):
            required("panel", "inheritance")
            _require("@" in key and _text(value), "expected disease-specific expert evidence")
            if field == "validity":
                _require(value in ("Definitive", "Strong", "Moderate", "Limited", "Disputed", "Refuted",
                                   "No Known Disease Relationship"), "unsupported gene validity")
            else:
                _require(re.fullmatch(r"[0-9]+(?:\.[0-9]+){1,3}", value), "expected an explicit CSpec version")
        else:
            required("assembly")
            _require("@" not in key and ctx["assembly"] in ("GRCh37", "GRCh38")
                     and type(value) is int and value in (0, 1, 2, 3, 30, 40), "unsupported dosage score")
    elif provider == "hpo":
        required("ontology_release")
        value = _set(value, r"HP:[0-9]{7}")
    elif provider == "opentargets":
        required("dataset")
        _require(ctx["dataset"] in ("associationByOverallDirect", "associationByOverallIndirect"),
                 "expected direct or indirect overall associations")
        if field == "score":
            _score(value)
        else:
            _require(type(value) is int and 0 <= value < 2**63, "invalid evidence count")
    elif provider == "chembl":
        required("taxon")
        _require(ctx["taxon"] in SPECIES and _text(value) and re.fullmatch("[A-Z][A-Z -]*", value),
                 "expected a ChEMBL target type and species")
    elif provider == "civic":
        required("disease", "molecular_profile", "evidence_type")
        _require(value in ("A", "B", "C", "D", "E"), "invalid CIViC level")
    else:
        required("gene", "drug")
        levels = ("A", "B", "C", "D", "A/B", "C/D") if provider == "cpic" else ("1A", "1B", "2A", "2B", "3", "4")
        _require(re.fullmatch(HGNC, ctx["gene"]) and value in levels, "invalid drug-gene evidence")
    return value


def _tsv(stream, native):
    header = next(stream, "").rstrip("\r\n").removeprefix("#").split("\t")
    if native:
        required = {"VariationID", "Assembly", "AlleleID", *(column for pair in AXES.values() for column in pair)}
        _require(required.issubset(header) and len(set(header)) == len(header), "invalid ClinVar header")
    else:
        _require(tuple(header) == COLUMNS, "invalid normalized evidence header")
    for line, text in enumerate(stream, 2):
        cells = text.rstrip("\r\n").split("\t")
        _require(len(cells) == len(header), f"wrong column count at line {line}")
        yield line, dict(zip(header, cells))


def _records(stream, mode, release, source_url, synthetic, dataset):
    if mode == "opentargets":
        for line, text in enumerate(stream, 1):
            row = _json(text)
            _require(isinstance(row, dict) and {"targetId", "diseaseId", "score", "evidenceCount"} <= row.keys(),
                     f"invalid Open Targets JSON record at line {line}")
            key = f"{row['targetId']}@{row['diseaseId']}"
            for field in ("score", "evidenceCount"):
                yield line, mode, key, field, row[field], {"dataset": dataset}, release, source_url, synthetic
        return
    for line, row in _tsv(stream, mode == "clinvar"):
        if mode == "tsv":
            yield (line, row["provider"], row["key"], row["field"], _json(row["value"]), _json(row["context"]),
                   row["release"], row["source_url"], _json(row["synthetic"]))
            continue
        _require(re.fullmatch("[1-9][0-9]{0,11}", row["VariationID"]), f"invalid VariationID at line {line}")
        key = f"VCV{int(row['VariationID']):09d}"
        revision = "unreported"
        if row.get("VCV") not in ("-", "", None):
            accession, _, revision = row["VCV"].partition(".")
            _require(accession == key, "VCV accession disagrees with VariationID")
        for field, (col, review) in AXES.items():
            if row[col] in ("-", "na", ""):
                continue
            ctx = dict(taxon="9606", assembly=row["Assembly"], allele_id=row["AlleleID"], condition="aggregate",
                       setting="aggregate", review_status=row[review], revision=revision)
            yield line, "clinvar", key, field, row[col], ctx, release, source_url, synthetic


def _guard_record(db, provider, key, ctx):
    if provider not in ("clinvar", "opentargets", "spliceai"):
        return
    prior = db.execute("SELECT context FROM evidence WHERE provider=? AND id=? LIMIT 1", (provider, key)).fetchone()
    if prior:
        fields = ("taxon", "assembly", "allele_id", "revision") if provider == "clinvar" else ctx
        previous = _json(prior[0])
        _require(all(previous[k] == ctx[k] for k in fields), "inconsistent identity for fields of one record")


def _extract(source, *args):
    opener = gzip.open if source.suffix == ".gz" else open
    try:
        with opener(source, "rt", encoding="utf-8-sig", newline="") as stream:
            yield from _records(stream, *args)
    except (EOFError, zlib.error, gzip.BadGzipFile) as exc:
        raise ValueError("invalid compressed evidence") from exc


def _sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _identity(path):
    st = path.stat()
    return st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns


def build(source, output, *, mode="tsv", release=None, source_url=None, synthetic=False, dataset=None):
    """Stream an extract into a new, atomically published SQLite index. No implicit updates."""
    source, output = Path(source), Path(output)
    _private_output(output)
    _require(mode in ("tsv", "clinvar", "opentargets"), "unknown input format")
    if mode == "tsv":
        _require(release is None and source_url is None and not synthetic, "normalized rows carry their own metadata")
    else:
        _source(release, source_url, synthetic)
    _require(mode == "opentargets" or dataset is None, "dataset only applies to Open Targets")
    identity = _identity(source)
    digest = _sha(source)
    versions, count = {}, 0
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        staged = Path(tmp) / "evidence.db"
        with closing(sqlite3.connect(staged)) as db:
            db.executescript("""
                CREATE TABLE metadata(format TEXT, source_sha256 TEXT, mode TEXT);
                CREATE TABLE evidence(provider TEXT, id TEXT, field TEXT, value TEXT, context TEXT, release TEXT,
                    source_url TEXT, synthetic INTEGER, source_line INTEGER, PRIMARY KEY(provider,id,field)) WITHOUT ROWID;
            """)
            db.execute("INSERT INTO metadata VALUES (?,?,?)", (FORMAT, digest, mode))
            for line, p, key, field, value, ctx, rev, url, fake in _extract(
                    source, mode, release, source_url, synthetic, dataset):
                try:
                    _source(rev, url, fake)
                    value = _validated(p, key, field, value, ctx)
                    _require(versions.setdefault(p, (rev, fake)) == (rev, fake), "mixed provider versions or origin")
                    _guard_record(db, p, key, ctx)
                    db.execute("INSERT INTO evidence VALUES (?,?,?,?,?,?,?,?,?)",
                               (p, key, field, _encode(value), _encode(ctx), rev, url, int(fake), line))
                except sqlite3.IntegrityError:
                    raise ValueError(f"duplicate provider/key/field at line {line}") from None
                except ValueError as exc:
                    raise ValueError(f"line {line}: {exc}") from exc
                count += 1
            _require(count and _identity(source) == identity, "empty input or source changed during indexing")
            db.commit()
        staged.chmod(0o600)
        pin = _sha(staged)
        os.link(staged, output)
    return {"format": FORMAT, "records": count, "source_sha256": digest, "index_sha256": pin,
            "providers": {p: {"release": rev, "synthetic": fake} for p, (rev, fake) in versions.items()}}


def lookup(index, provider, key, field, *, expect):
    return lookup_many(index, [(provider, key, field)], expect=expect)[0]


def lookup_many(index, selectors, *, expect):
    """Verify a caller-supplied digest once for a batch of indexed lookups."""
    path = Path(index).resolve(strict=True)
    identity = _identity(path)
    _require(isinstance(expect, str) and re.fullmatch(DIGEST, expect) and _sha(path) == expect,
             "domain index digest mismatch")
    try:
        with closing(sqlite3.connect(path.as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
            db.execute("PRAGMA trusted_schema=OFF")
            meta = db.execute("SELECT format, source_sha256, mode FROM metadata").fetchmany(2)
            _require(len(meta) == 1 and meta[0][0] == FORMAT and isinstance(meta[0][1], str)
                     and re.fullmatch(DIGEST, meta[0][1]) and meta[0][2] in ("tsv", "clinvar", "opentargets"),
                     "invalid domain index")
            origin = dict(format=FORMAT, index_sha256=expect, source_sha256=meta[0][1], source_format=meta[0][2])
            results = [_read(db, origin, *selector) for selector in selectors]
    except sqlite3.Error as exc:
        raise ValueError("invalid domain index") from exc
    _require(_identity(path) == identity, "index changed during read")
    return results


def _read(db, origin, provider, key, field):
    _selector(provider, key, field)
    rows = db.execute("SELECT value,context,release,source_url,synthetic,source_line FROM evidence "
                      "WHERE provider=? AND id=? AND field=?", (provider, key, field)).fetchmany(2)
    _require(len(rows) < 2, "ambiguous key")
    result = dict(origin, provider=provider, key=key, field=field)
    if not rows:
        return dict(result, status="missing", value=None, context=None, release=None, source_url=None,
                    synthetic=None, source_line=None)
    value, ctx, release, url, fake, line = rows[0]
    _require(fake in (0, 1) and type(line) is int and line > 0, "invalid source reference")
    _source(release, url, bool(fake))
    ctx = _json(ctx)
    return dict(result, status="observed", value=_validated(provider, key, field, _json(value), ctx), context=ctx,
                release=release, source_url=url, synthetic=bool(fake), source_line=line)


def compare(before, after):
    """Compare two observations already verified with lookup. No withdrawal inferred from absence."""
    result = {"before": before, "after": after}
    if any(before[k] != after[k] for k in ("format", "provider", "key", "field")):
        return dict(result, status="incomparable", reason="different_selector")
    if any(item["status"] != "observed" for item in (before, after)):
        return dict(result, status="undetermined", reason="missing_observation")
    if before["synthetic"] != after["synthetic"]:
        return dict(result, status="incomparable", reason="different_origin")
    changes = sorted(k for k in before["context"].keys() | after["context"].keys()
                     if before["context"].get(k) != after["context"].get(k))
    metadata = {"review_status", "revision"} if before["provider"] == "clinvar" else set()
    if set(changes) - metadata:
        return dict(result, status="incomparable", reason="different_context", context_changes=changes)
    changed = before["value"] != after["value"]
    if before["release"] == after["release"] and (changed or changes):
        return dict(result, status="incomparable", reason="release_conflict")
    if before["provider"] == "clinvar":
        first, last = before["context"]["revision"], after["context"]["revision"]
        if "unreported" not in (first, last) and (int(last) < int(first) or first == last and changed):
            return dict(result, status="incomparable", reason="revision_conflict")
    return dict(result, status="changed" if changed else "unchanged", context_changes=changes)


def command(argv):
    parser = argparse.ArgumentParser(prog="bm admin domain", description=__doc__, allow_abbrev=False)
    commands = parser.add_subparsers(dest="operation", required=True)
    create = commands.add_parser("build", allow_abbrev=False)
    create.add_argument("source", type=Path)
    create.add_argument("output", type=Path)
    create.add_argument("--input-format", choices=("tsv", "clinvar", "opentargets"), default="tsv")
    create.add_argument("--release")
    create.add_argument("--source-url")
    create.add_argument("--synthetic", action="store_true")
    create.add_argument("--dataset", choices=("associationByOverallDirect", "associationByOverallIndirect"))
    for operation in ("lookup", "compare"):
        sub = commands.add_parser(operation, allow_abbrev=False)
        sub.add_argument("index", type=Path)
        sub.add_argument("--expect", required=True)
        sub.add_argument("--provider", choices=sorted(PROFILES), required=True)
        sub.add_argument("--key", required=True)
        sub.add_argument("--field", required=True)
        if operation == "compare":
            sub.add_argument("after", type=Path)
            sub.add_argument("--expect-after", required=True)
    args = parser.parse_args(argv)
    if args.operation == "build":
        result = build(args.source, args.output, mode=args.input_format, release=args.release,
                       source_url=args.source_url, synthetic=args.synthetic, dataset=args.dataset)
    else:
        selector = args.provider, args.key, args.field
        result = lookup(args.index, *selector, expect=args.expect)
        if args.operation == "compare":
            result = compare(result, lookup(args.after, *selector, expect=args.expect_after))
    print(json.dumps(result, sort_keys=True, allow_nan=False))
    return 0
