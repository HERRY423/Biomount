"""Versioned human annotation releases and deterministic UniProt to Ensembl gene sets."""

from collections import Counter, defaultdict
from contextlib import closing, contextmanager
from contextvars import ContextVar
import hashlib
import json
import re
import sqlite3

from . import PATHWAY_DATASETS, _release, load, release_selection, verify
from .projections import _text
from .. import execution
from ..projects import json_bytes
from ..sources import UNIPROT_ACC

GENE = re.compile(r"ENSG[0-9]{11}")
TERM = {"reactome": re.compile(r"R-HSA-[0-9]+"), "go-annotations": re.compile(r"GO:[0-9]{7}")}
CODE = re.compile("[A-Z]{2,6}")
COLUMNS = ["source", "pathway", "accession", "evidence", "qualifier", "gene_ids", "status"]
VIEWS = {"pathways.gmt": "text/plain", "members.tsv": "text/tab-separated-values", "recipe.json": "application/json"}
ISSUES = {"mapping-issues.tsv": "text/tab-separated-values"}
_candidate = ContextVar("biomount_pathway_candidate", default=False)


class Unresolved(ValueError):
    """A valid release for which the declared mapping cannot be completed."""

    def __init__(self, reason, issues=()):
        super().__init__(reason)
        self.issues = sorted(issues)


@contextmanager
def candidates():
    """Only offline activation processing opts in. A mounted read never runs analysis."""
    token = _candidate.set(True)
    try:
        yield
    finally:
        _candidate.reset(token)


def _annotations(stream):
    version = None
    for i, line in enumerate(stream, 1):
        if line.startswith("!"):
            if line.startswith("!gaf-version:"):
                version = line.partition(":")[2].strip()
            continue
        fields = line.rstrip("\r\n").split("\t")
        if version not in ("2.0", "2.1", "2.2") or len(fields) != 17:
            raise ValueError(f"expected GO GAF 2.x with 17 columns at row {i}")
        if fields[0] != "UniProtKB" or fields[12].partition("|")[0] != "taxon:9606":
            continue
        acc, qualifier, term, code = fields[1], fields[3], fields[4], fields[6]
        if (not UNIPROT_ACC.fullmatch(acc) or not TERM["go-annotations"].fullmatch(term)
                or not CODE.fullmatch(code) or not re.fullmatch("[A-Za-z0-9_|:-]*", qualifier)
                or fields[8] not in ("P", "C", "F")):
            raise ValueError(f"invalid human GO annotation at row {i}")
        yield acc, term, code, qualifier


def _mapping(stream):
    if stream.readline().rstrip("\n\r") != "accession\tgene_id\tassembly":
        raise ValueError("expected accession, gene_id and assembly columns in Ensembl mapping")
    for i, line in enumerate(stream, 2):
        row = line.rstrip("\n\r").split("\t")
        if (len(row) != 3 or not UNIPROT_ACC.fullmatch(row[0]) or not GENE.fullmatch(row[1])
                or row[2] not in ("GRCh37", "GRCh38")):
            raise ValueError(f"invalid human Ensembl mapping at row {i}")
        yield row


def build(name, raw, index):
    mapping = name == "ensembl-map"
    with _text(raw) as stream, closing(sqlite3.connect(index)) as db:
        cols = "accession, gene_id, assembly" if mapping else "accession, term, evidence, qualifier"
        db.execute(f"CREATE TABLE records ({cols}, PRIMARY KEY ({cols})) WITHOUT ROWID")
        marks = "?,?,?" if mapping else "?,?,?,?"
        db.executemany(f"INSERT OR IGNORE INTO records VALUES ({marks})",
                       _mapping(stream) if mapping else _annotations(stream))
        if not db.execute("SELECT 1 FROM records LIMIT 1").fetchone():
            raise ValueError(f"no human records in {name}")
        db.commit()


def _reactome(ds):
    # The general-purpose pathway lookup index collapses evidence codes.
    with _text(ds.directory / next(iter(ds.meta["files"]))) as stream:
        for i, line in enumerate(stream, 1):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 6:
                raise Unresolved(f"invalid Reactome row {i}")
            acc, term, _, _, code, species = fields
            if species != "Homo sapiens":
                continue
            if (not TERM["reactome"].fullmatch(term) or not UNIPROT_ACC.fullmatch(acc)
                    or not CODE.fullmatch(code)):
                raise Unresolved(f"invalid human Reactome annotation at row {i}")
            yield acc, term, code, ""


def _rows(name, ds):
    if name == "reactome":
        yield from _reactome(ds)
    else:
        with closing(ds.connect()) as db:
            yield from db.execute("SELECT accession, term, evidence, qualifier FROM records")


def validate(raw):
    from .rna import _fields
    _fields(raw, ("mode", "releases", "evidence"), ("reactome_levels", "terms", "unmapped"))
    tags, evidence = raw["releases"], raw["evidence"]
    if (raw["mode"] not in ("pinned", "track") or not isinstance(tags, dict)
            or tags.keys() - PATHWAY_DATASETS or "ensembl-map" not in tags or len(tags) < 2
            or not isinstance(evidence, dict) or evidence.keys() != tags.keys() - {"ensembl-map"}
            or raw.get("unmapped", "review") not in ("exclude", "review")):
        raise ValueError("expected pinned or track, an Ensembl map and evidence codes per pathway source")
    if (("reactome" in tags) != ("reactome_levels" in raw)
            or raw.get("reactome_levels", "all") not in ("direct", "all")):
        raise ValueError("declare reactome_levels direct or all for the supplied Reactome export")

    def checked(values, patterns):
        if (not isinstance(values, list) or not values
                or not all(isinstance(v, str) and any(p.fullmatch(v) for p in patterns) for v in values)
                or len(values) != len(set(values))):
            raise ValueError("invalid or duplicate term identifiers or evidence codes")
        return sorted(values)

    spec = {**raw, "releases": {k: _release(v) for k, v in sorted(tags.items())},
            "unmapped": raw.get("unmapped", "review"),
            "evidence": {k: checked(v, [CODE]) for k, v in sorted(evidence.items())}}
    if "terms" in raw:
        spec["terms"] = checked(raw["terms"], [TERM[k] for k in evidence])
    return spec


def _source(ds):
    return {**ds.version, "source_url": ds.meta["source_url"], "terms": ds.meta["terms"],
            "complete_release": ds.meta.get("complete_release", False)}


def tracking(record, datasets):
    """The stored release may already lag the active sources at registration or ordinary freeze time."""
    if not record.get("derivation"):
        return "untracked" if "gene_sets" in record else None
    d = record["derivation"]
    recipe = d["recipe"]
    if recipe["parameters"]["mode"] == "pinned":
        return "pinned"
    if d["status"] == "blocked":
        return "blocked"
    for name, source in recipe["sources"].items():
        active = datasets.get(name)
        if not active or any(source.get(k) != v for k, v in active.items()):
            return "pending"
    return d["status"]


def _status(qualifier, selected, targets):
    if "NOT" in qualifier.split("|"):
        return "negated"
    if not selected:
        return "filtered"
    return "unmapped" if not targets else "ambiguous" if len(targets) != 1 else "included"


def derive(spec, assembly):
    """Return scientific inputs and an audit of each retained and excluded annotation."""
    from ..rna_analysis import _table, _sha
    params = validate(spec)
    sources = {name: load(name, tag) for name, tag in params["releases"].items()}
    for name, ds in sources.items():
        verify(ds, rebuild=False)
        if not ds.meta.get("complete_release"):
            raise Unresolved(f"incomplete release declaration for {name}")
    crosswalk = defaultdict(set)
    with closing(sources["ensembl-map"].connect()) as db:
        for accession, gene in db.execute("SELECT accession, gene_id FROM records WHERE assembly=?", (assembly,)):
            crosswalk[accession].add(gene)
    if not crosswalk:
        raise Unresolved("Ensembl map does not cover the study assembly")
    selected = set(params.get("terms", []))
    members, audit = defaultdict(set), set()
    for name, codes in params["evidence"].items():
        for acc, term, code, qualifier in _rows(name, sources[name]):
            if selected and term not in selected:
                continue
            targets = crosswalk.get(acc, set())
            status = _status(qualifier, code in codes, targets)
            if status == "included":
                members[term].update(targets)
            audit.add((name, term, acc, code, qualifier, ";".join(sorted(targets)), status))
    # Count the same distinct evidence tuples that a reviewer can recount in members.tsv.
    counts = Counter(row[-1] for row in audit)
    if params["unmapped"] == "review" and (counts["unmapped"] or counts["ambiguous"]):
        raise Unresolved(f'{counts["unmapped"]} unmapped and {counts["ambiguous"]} ambiguous annotations',
                         (r for r in audit if r[-1] in ("unmapped", "ambiguous")))
    if not members or selected - members.keys():
        raise Unresolved("empty pathway collection or missing selected terms")
    gmt = "".join("\t".join([term, "Ensembl", *sorted(genes)]) + "\n" for term, genes in sorted(members.items()))
    rows = _table(COLUMNS, sorted(audit))
    recipe = {"format": "biomount.pathways.v1", "parameters": params,
              "assembly": assembly, "taxon": 9606, "namespace": "Ensembl gene stable ID",
              "go_ancestors": False, "negated_go": "exclude", "sources": {k: _source(d) for k, d in sources.items()},
              "annotation_counts": dict(counts), "gene_sets": len(members),
              "members": sum(map(len, members.values())), "audit_sha256": _sha(rows), "gmt_sha256": _sha(gmt)}
    return recipe, dict(members), {"pathways.gmt": gmt, "members.tsv": rows, "recipe.json": json_bytes(recipe).decode()}


def attach(record, recipe):
    record["derivation"] = {"recipe": recipe, "status": "accepted"}
    record["input_sha256"]["gmt"] = recipe["gmt_sha256"]
    record["gene_sets"] = {"name": "+".join(sorted(recipe["parameters"]["evidence"])),
                           "release": execution.digest(recipe["sources"])}


def check_namespace(allowed):
    if not allowed or not all(GENE.fullmatch(g) for g in allowed):
        raise ValueError("derived pathways require unversioned Ensembl gene IDs in the assayed background")


def refresh(record, tables, versions, *, accept=False):
    """Stage a candidate against one exact activation, leaving the installed study untouched."""
    from .. import rna_analysis
    derivation = record.get("derivation")
    if not derivation or derivation["recipe"]["parameters"]["mode"] == "pinned":
        return record, tables
    recipe = derivation["recipe"]
    params = recipe["parameters"]
    tags = {name: versions.get(name) for name in params["releases"]}
    if params["releases"] == tags:
        for name, tag in tags.items():
            if _source(load(name, tag)) != recipe["sources"][name]:
                raise ValueError("same release tag now identifies different pathway data")
        return record, tables
    tables = dict(tables)
    try:
        if None in tags.values():
            raise Unresolved("missing active pathway source")
        updated, members, files = derive({**params, "releases": tags}, record["reference"]["assembly"])
    except Unresolved as exc:
        if accept:
            raise
        # Keep the last good bytes explicitly labelled. They must never justify reuse.
        attempted = {name: _source(load(name, tag)) for name, tag in tags.items() if tag is not None}
        record["derivation"] = {**derivation, "status": "blocked", "attempted": tags,
                                "attempted_sources": attempted, "reason": str(exc)}
        if exc.issues:
            record["derivation"]["mapping_issues"] = dict(Counter(row[-1] for row in exc.issues))
            tables["mapping-issues.tsv"] = rna_analysis._table(COLUMNS, exc.issues)
        return rna_analysis.finish(record, tables)
    cache = rna_analysis.Reuse.from_record(record, tables)
    attach(record, updated)
    if not accept:
        record["derivation"].update(status="candidate", accepted=recipe["parameters"]["releases"])
    tables.update(files)
    rna_analysis.recompute_pathways(record, tables, members, cache)
    return rna_analysis.finish(record, tables)


def project(record, tables):
    if _candidate.get() and record.get("derivation"):
        return refresh(record, tables, release_selection())
    return record, tables


def _audit(data, params):
    lines = iter(data.decode().splitlines())
    if next(lines, "").split("\t") != COLUMNS:
        raise ValueError("incorrect pathway audit schema")
    selected = set(params.get("terms", ()))
    previous = None
    for line in lines:
        row = line.split("\t")
        source, term, accession, code, qualifier, genes, status = row
        targets = genes.split(";") if genes else []
        if (previous is not None and row <= previous or source not in params["evidence"]
                or selected and term not in selected or not TERM[source].fullmatch(term)
                or not CODE.fullmatch(code) or not UNIPROT_ACC.fullmatch(accession)
                or not re.fullmatch("[A-Za-z0-9_|:-]*", qualifier) or source == "reactome" and qualifier
                or targets != sorted(set(targets)) or not all(GENE.fullmatch(g) for g in targets)
                or status != _status(qualifier, code in params["evidence"][source], targets)):
            raise ValueError("inconsistent pathway annotation audit")
        previous = row
        yield term, genes, status


def verify_projection(record, files, gene_sets, lock):
    """Verify the selected evidence, mapping audit, canonical GMT and set table without a registry."""
    from ..rna_analysis import _table
    derivation = record["derivation"]
    recipe = json.loads(files["recipe.json"])
    params = validate(recipe["parameters"])
    if (recipe != derivation["recipe"] or recipe["format"] != "biomount.pathways.v1" or params != recipe["parameters"]
            or recipe["assembly"] != record["reference"]["assembly"] or recipe["taxon"] != 9606
            or recipe["go_ancestors"] is not False or recipe["negated_go"] != "exclude"
            or recipe["namespace"] != "Ensembl gene stable ID"
            or recipe["gmt_sha256"] != record["input_sha256"]["gmt"]
            or recipe["gmt_sha256"] != hashlib.sha256(files["pathways.gmt"]).hexdigest()
            or recipe["audit_sha256"] != hashlib.sha256(files["members.tsv"]).hexdigest()
            or set(recipe["sources"]) != set(params["releases"])
            or record["gene_sets"]["release"] != execution.digest(recipe["sources"])
            or record["gene_sets"]["name"] != "+".join(sorted(params["evidence"]))
            or params["mode"] == "pinned" and derivation["status"] != "accepted"
            or derivation["status"] not in ("accepted", "blocked", "candidate")):
        raise ValueError("inconsistent pathway recipe or projection")
    for name, tag in params["releases"].items():
        source = recipe["sources"][name]
        if tag != source["release"] or not source["complete_release"]:
            raise ValueError("pathway source release is incomplete")
        if derivation["status"] == "candidate":
            activated = lock["datasets"][name]
            if not activated.get("complete_release") or any(source.get(k) != v for k, v in activated.items()):
                raise ValueError("candidate differs from activation lock")
    if derivation["status"] == "blocked":
        tags = {k: lock["datasets"].get(k, {}).get("release") for k in params["releases"]}
        if tags != derivation["attempted"] or not derivation["reason"] or tags == params["releases"]:
            raise ValueError("blocked update differs from activation lock")
        if "attempted_sources" in derivation:
            attempts = derivation["attempted_sources"]
            if (attempts.keys() != {k for k, v in tags.items() if v is not None}
                    or any(source.get(k) != v for name, source in attempts.items()
                           for k, v in lock["datasets"][name].items())):
                raise ValueError("attempted sources differ from activation lock")
    if "mapping_issues" in derivation:
        issues = Counter(status for _, _, status in _audit(files["mapping-issues.tsv"], params))
        if (not issues or issues.keys() - {"unmapped", "ambiguous"} or dict(issues) != derivation["mapping_issues"]
                or derivation["status"] != "blocked" or params["unmapped"] != "review"):
            raise ValueError("inconsistent blocked mapping issues")
    members, counts = defaultdict(set), Counter()
    for term, genes, status in _audit(files["members.tsv"], params):
        counts[status] += 1
        if status == "included":
            members[term].add(genes)
    if (not members or set(params.get("terms", [])) - members.keys() or recipe["annotation_counts"] != dict(counts)
            or recipe["members"] != sum(map(len, members.values())) or recipe["gene_sets"] != len(members)
            or record["gene_sets"]["count"] != len(members)
            or record["gene_sets"]["members_sha256"] != hashlib.sha256(gene_sets).hexdigest()
            or params["unmapped"] == "review" and (counts["ambiguous"] or counts["unmapped"])):
        raise ValueError("inconsistent pathway membership counts")
    rows = sorted((k, sorted(v)) for k, v in members.items())
    expected = _table(["pathway", "member_ids"], ((k, ";".join(v)) for k, v in rows))
    gmt = "".join("\t".join([k, "Ensembl", *v]) + "\n" for k, v in rows)
    if gene_sets != expected.encode() or files["pathways.gmt"] != gmt.encode():
        raise ValueError("pathway members disagree with the frozen annotation evidence")
