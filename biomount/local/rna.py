"""Validate a local human RNA study and project count matrices without a dense cell matrix."""

from collections import Counter, defaultdict
from contextlib import closing
import hashlib
import json
import math
import tempfile

from . import _hash, _stamp, projections, tenx
from .projections import _digest, _label, _source, _text, identifier

DATASET = "rna-studies"
FORMAT = "biomount.rna.v1"


def _fields(value, required, optional=()):
    if not isinstance(value, dict) or not set(required) <= value.keys() or value.keys() - set(required) - set(optional):
        raise ValueError("expected fields " + ", ".join(sorted(required)) + " with only documented options")
    return value


def _labels(value, *keys):
    return {k: _label(v) for k, v in _fields(value, keys).items()}


def _id(value):
    if _label(value).strip() != value or ";" in value:
        raise ValueError("expected an unambiguous identifier without padding or semicolons")
    return value


def _settings(raw, defaults):
    values = {**defaults, **_fields(raw, (), defaults)}
    for name, v in values.items():
        if name in ("max_mt_fraction", "max_q", "min_delta"):
            if (type(v) not in (int, float) or (isinstance(v, float) and not math.isfinite(v))
                    or v < 0 or (name != "min_delta" and v > 1)):
                raise ValueError("invalid " + name)
        elif type(v) is not int or v < (2 if name == "min_donors" else 1):
            raise ValueError("invalid " + name)
    return values


def _rows(path):
    with _text(path) as stream:
        for line in stream:
            yield line.rstrip("\r\n").split("\t")


def _metadata(path, fields, optional=None):
    rows = _rows(path)
    header = next(rows, [])
    if header != fields and not (optional and header == fields + [optional]):
        raise ValueError("expected TSV columns " + ", ".join(fields))
    result = {}
    for row in rows:
        if len(row) != len(header) or row[0] in result:
            raise ValueError("duplicate identifier or invalid metadata row")
        result[_id(row[0])] = dict(zip(header[1:], map(_id, row[1:])))
    if not result:
        raise ValueError("empty metadata table")
    return result


def _design(contrast, samples):
    if contrast is None:
        return None
    _fields(contrast, ("numerator", "denominator", "paired"), ("min_donors", "min_total", "engine", "adjust_batch"))
    engine = contrast.get("engine", "permutation")
    adjust = contrast.get("adjust_batch", False)
    if engine not in ("permutation", "DESeq2", "edgeR") or type(adjust) is not bool:
        raise ValueError("expected permutation, DESeq2 or edgeR and a boolean adjust_batch")
    if adjust and (engine == "permutation" or any("batch" not in r for r in samples.values())):
        raise ValueError("batch adjustment requires native DESeq2 or edgeR and batch metadata")
    arms = {_id(contrast[k]) for k in ("numerator", "denominator")}
    if len(arms) != 2 or arms != {r["condition"] for r in samples.values()} or type(contrast["paired"]) is not bool:
        raise ValueError("contrast requires exactly the two observed conditions and a boolean paired flag")
    limits = _settings({k: contrast[k] for k in ("min_donors", "min_total") if k in contrast},
                       {"min_donors": 3, "min_total": 1})
    status = "ready"
    if not adjust and len({r.get("batch") for r in samples.values()}) > 1:
        status = "multiple_batches"
    donors = defaultdict(set)
    for r in samples.values():
        donors[r["donor_id"]].add(r["condition"])
    if not contrast["paired"] and any(len(v) > 1 for v in donors.values()):
        status = "repeated_donor"
    if engine != "permutation":
        from ..rna_native import environment
        return {**contrast, **limits, "adjust_batch": adjust, "status": status, "unit": "donor",
                "test": "Wald" if engine == "DESeq2" else "quasi-likelihood F",
                "normalization": "poscounts" if engine == "DESeq2" else "TMM", "runtime": environment(engine),
                "correction": "BH within cell type", "scope": "exploratory"}
    return {**contrast, **limits, "status": status, "unit": "donor", "test": "two-sided label permutation",
            "transform": "log2(1 + CPM)", "correction": "BH within cell type", "scope": "exploratory"}


def _tsv_counts(path, consume):
    # Make two streaming passes just like the sparse reader. Never retain the cell matrix.
    rows = _rows(path)
    header = next(rows, [])
    if header[:2] != ["feature_id", "symbol"] or len(header) < 3:
        raise ValueError("expected feature_id, symbol and count columns in the RNA matrix")
    features = []
    for row in rows:
        if len(row) != len(header):
            raise ValueError("inconsistent count matrix width")
        features.append((row[0], row[1], "Gene Expression"))

    def entries():
        rows = _rows(path)
        next(rows)
        for i, row in enumerate(rows):
            for j, raw in enumerate(row[2:]):
                if not raw.isascii() or not raw.isdigit() or (value := int(raw)) >= 2**63:
                    raise ValueError("expected raw nonnegative integer RNA counts")
                if value:
                    yield i, j, value

    return consume(features, header[2:], entries())


def _matrix(paths, assembly, columns, qc):
    """First pass validates and computes QC. The second pools only retained columns."""
    def visit(fn):
        if "counts" in paths:
            return _tsv_counts(paths["counts"], fn)
        if "h5ad" in paths:
            from . import rna_objects
            return rna_objects.visit(paths, fn)

        def sparse(features, barcodes, dims, entries):
            if len(dims) != 3 or dims[:2] != (len(features), len(barcodes)) or not 0 <= dims[2] <= dims[0] * dims[1]:
                raise ValueError("matrix dimensions must match features and barcodes")
            ordered = "seurat_rds" in paths or "matrix_h5" in paths
            return fn(features, barcodes, tenx.coordinates(dims, entries, ordered=ordered))
        return tenx.read(paths, assembly, sparse)

    def measure(features, barcodes, entries):
        if len(set(barcodes)) != len(barcodes) or set(barcodes) != columns.keys():
            raise ValueError("count columns must match metadata exactly and uniquely")
        gex = {i: (_id(f), _id(s)) for i, (f, s, t) in enumerate(features) if _label(t) == "Gene Expression"}
        genes = dict(gex.values())
        if not genes or len(genes) != len(gex):
            raise ValueError("expected unique Gene Expression feature IDs")
        mt = {i for i, (_, symbol) in gex.items() if symbol.upper().startswith("MT-")}
        if "max_mt_fraction" in qc and not mt:
            raise ValueError("cannot filter mitochondrial fraction without MT- symbols")
        cells = [columns[b] for b in barcodes]
        for r in cells:
            r.update(total_counts=0, detected_genes=0, mt_counts=0)
        for i, j, value in entries:
            if i in gex and value:
                r = cells[j]
                r["total_counts"] += value
                r["detected_genes"] += 1
                if i in mt:
                    r["mt_counts"] += value
        for r in cells:
            depth = r["total_counts"]
            mito = r.pop("mt_counts")
            frac = mito / depth if mt and depth else None
            flags = []
            if not depth:
                flags.append("zero_depth")
            elif depth < qc.get("min_counts", 1):
                flags.append("low_counts")
            if depth and r["detected_genes"] < qc.get("min_genes", 1):
                flags.append("low_complexity")
            if frac is not None and frac > qc.get("max_mt_fraction", 1):
                flags.append("high_mt")
            r.update(mt_fraction=frac, status=";".join(flags) or "ok")
        return genes, len(mt)

    genes, mt_genes = visit(measure)
    counts = defaultdict(Counter)

    def pool(features, barcodes, entries):
        targets = [counts[r["key"]] if r["status"] == "ok" else None for r in (columns[b] for b in barcodes)]
        for i, j, value in entries:
            if targets[j] is not None and value and features[i][2] == "Gene Expression":
                targets[j][features[i][0]] += value
    visit(pool)
    return genes, mt_genes, counts


def _genes(spec, paths, genes):
    if "id_map" in paths:
        mapping = _labels(spec.get("mapping"), "name", "release")
        crosswalk = _metadata(paths["id_map"], ["feature_id", "gene_id"])
        targets = {k: v["gene_id"] for k, v in crosswalk.items()}
        if not targets.keys() <= genes.keys() or len(set(targets.values())) != len(targets):
            raise ValueError("ID map must be one-to-one over observed feature IDs")
    else:
        mapping = {"name": "feature_id", "release": spec["reference"]["release"]}
        targets = {f: f for f in genes}
    mapping.update(mapped=len(targets), unmapped=len(genes) - len(targets), sha256=_digest(sorted(targets.items())))
    features = [(f, genes[f], targets.get(f)) for f in sorted(genes)]
    allowed = set(targets.values())
    if "background" in paths:
        supplied = set(_metadata(paths["background"], ["gene_id"]))
        if not supplied <= allowed:
            raise ValueError("background contains unassayed or unmapped gene IDs")
        allowed = supplied
    gene_sets = {}
    if "gmt" in paths:
        for row in _rows(paths["gmt"]):
            if len(row) < 3 or row[0] in gene_sets:
                raise ValueError("GMT requires unique pathway names, a description and member IDs")
            gene_sets[_id(row[0])] = {_id(g) for g in row[2:]}
        if not gene_sets:
            raise ValueError("empty GMT")
    return mapping, features, allowed, gene_sets


def project(spec, root, *, reuse=None):
    from . import rna_objects
    _fields(spec, ("format", "id", "study_identity", "reference", "assay", "pipeline_version", "files"),
            ("contrast", "qc", "mapping", "cell_vocabulary", "gene_sets", "selection", "object", "gsea",
             "pathway_recipe", "sensitivity", "interactions"))
    if spec["format"] != FORMAT or spec["assay"] not in ("bulk", "single-cell"):
        raise ValueError(f"expected {FORMAT} with a bulk or single-cell assay")
    single = spec["assay"] == "single-cell"
    reference = _labels(spec["reference"], "assembly", "name", "release")
    if reference["assembly"] not in ("GRCh37", "GRCh38"):
        raise ValueError("expected a supported human RNA reference assembly")
    record = {"id": identifier(spec["id"]), "assay": spec["assay"], "reference": reference,
              "pipeline_version": _label(spec["pipeline_version"]),
              "study_identity": _labels(spec["study_identity"], "namespace", "accession")}
    common = {"gtf", "gmt", "id_map", "background"}
    files = _fields(spec["files"], (), common | {"samples", "counts", "cells"} | tenx.ROLES | rna_objects.ROLES)
    objects = rna_objects.ROLES.intersection(files)
    if objects:
        if not single or len(objects) != 1 or files.keys() - common - objects:
            raise ValueError("provide a single H5AD or Seurat RDS containing sample and cell metadata")
    elif ("samples" not in files or "object" in spec or ("counts" in files) == bool(tenx.ROLES.intersection(files))):
        raise ValueError("provide samples and one RNA count matrix in TSV, MEX or HDF5")
    if (("cells" in files or bool(objects)) != single or ("cell_vocabulary" in spec) != single or ("qc" in spec and not single)):
        raise ValueError("cells, cell_vocabulary and optional cell QC apply only to single-cell studies")
    for role, meta in (("gmt", "gene_sets"), ("id_map", "mapping")):
        if (role in files) != (meta in spec):
            raise ValueError(f"provide {role} and its {meta} version together")
    if "gmt" in files or "pathway_recipe" in spec:
        if "gmt" in files and "pathway_recipe" in spec:
            raise ValueError("provide either a manual GMT or a pathway_recipe")
        if "gmt" in files:
            record["gene_sets"] = _labels(spec["gene_sets"], "name", "release")
        record["selection"] = _settings(spec.get("selection", {}), {"max_q": 0.05, "min_delta": 0})
    elif "selection" in spec or "background" in files or "gsea" in spec:
        raise ValueError("pathway selection and background require GMT")
    paths = {k: _source(root, v) for k, v in files.items()}
    stamps = {k: _stamp(p) for k, p in paths.items()}
    record["input_sha256"] = {k: _hash(p).removeprefix("sha256:") for k, p in paths.items()}
    with tempfile.TemporaryDirectory() as directory:
        tables = rna_objects.convert(paths, spec, record, directory) if objects else paths
        _analyze(spec, record, tables, single, reuse)
    if stamps != {k: _stamp(p) for k, p in paths.items()}:
        raise ValueError("RNA inputs changed during import")
    return record


def _analyze(spec, record, paths, single, reuse):
    from ..rna_analysis import materialize
    reference = record["reference"]
    if "gtf" in paths:
        h = hashlib.sha256()
        has_gene = False
        with _text(paths["gtf"]) as stream:
            for line in stream:
                h.update(line.rstrip("\r\n").encode() + b"\n")
                if line.strip() and not line.startswith("#"):
                    fields = line.rstrip("\r\n").split("\t")
                    if len(fields) != 9:
                        raise ValueError("expected a nine-column GTF annotation")
                    has_gene |= 'gene_id "' in fields[8]
        if not has_gene:
            raise ValueError("GTF has no gene_id attributes")
        reference["gtf_sha256"] = h.hexdigest()
    samples = _metadata(paths["samples"], ["sample_id", "donor_id", "condition"], "batch")
    record["design"] = _design(spec.get("contrast"), samples)
    if "sensitivity" in spec:
        from ..rna_sensitivity import configure
        configure(spec, record, samples)
    if record["design"] is None and "selection" in record:
        raise ValueError("pathway analysis requires an explicit contrast")
    if "gsea" in spec:
        from ..rna_gsea import settings
        record["gsea"] = {"settings": settings(spec["gsea"], record["design"].get("engine", "permutation"))}
    if "interactions" in spec:
        from ..rna_interaction import configure
        configure(spec["interactions"], record)
    if single:
        record["cell_types"] = _labels(spec["cell_vocabulary"], "name", "release")
        cells = _metadata(paths["cells"], ["barcode", "sample_id", "cell_type"])
        if {v["sample_id"] for v in cells.values()} != samples.keys():
            raise ValueError("cell annotations must cover precisely the supplied samples")
        raw = spec.get("qc", {})
        defaults = {"min_counts": 1, "min_genes": 1, "min_cells": 1}
        if isinstance(raw, dict) and "max_mt_fraction" in raw:
            defaults["max_mt_fraction"] = 1
        qc = _settings(raw, defaults)
    else:
        cells = {k: {"sample_id": k, "cell_type": "bulk"} for k in samples}
        qc = {}
    for cell in cells.values():
        sample = samples[cell["sample_id"]]
        cell["key"] = (cell["cell_type"], sample["condition"], sample["donor_id"])
    genes, mt_genes, counts = _matrix(paths, reference["assembly"], cells, qc)
    record["mapping"], features, allowed, gene_sets = _genes(spec, paths, genes)
    extra = {}
    if "pathway_recipe" in spec:
        from . import pathways
        pathways.check_namespace(allowed)
        recipe, gene_sets, extra = pathways.derive(spec["pathway_recipe"], reference["assembly"])
        pathways.attach(record, recipe)
    record["_tables"] = materialize(record, samples, cells, qc, features, mt_genes, counts, allowed, gene_sets, reuse, extra)


def install(descriptors, release, url, reuse=None):
    from functools import partial
    from . import load, verify
    from ..rna_analysis import Reuse
    cache = None
    if reuse is not None:
        previous = load(DATASET, reuse)
        verify(previous, rebuild=False)
        cache = Reuse(previous)
    meta = projections.install(DATASET, partial(project, reuse=cache), "study_identity", descriptors, release, url)
    if cache is not None:
        return {**meta, "reuse": {"release": reuse, "reused_groups": dict(cache.reused),
                                  **({"reused_sensitivity_fits": dict(cache.reused_fits)} if cache.reused_fits else {}),
                                  "unadjusted_rows": dict(cache.unadjusted)}}
    return meta


def study(key, assembly):
    from . import pathways
    return projections.read(DATASET, key, assembly, "RNA", transform=pathways.project)


def readiness(project, assembly):
    from . import load, release_selection
    release = release_selection().get(DATASET)
    hits = Counter()
    if release:
        with closing(load(DATASET, release).connect()) as db:
            for key, data in db.execute("SELECT id, data FROM records"):
                if project and key not in project.transcriptomes:
                    continue
                r = json.loads(data)
                if r["reference"]["assembly"] != assembly:
                    continue
                hits.update(["rna_qc", "rna_expression"])
                if r["assay"] == "single-cell":
                    hits.update(["scrna_cells", "scrna_composition"])
                if r["design"]:
                    hits["rna_differential"] += 1
                if "gene_sets" in r:
                    hits["pathway_enrichment"] += 1
    total = len(project.transcriptomes) if project else hits["rna_qc"]
    return {name: (("LOCAL" if hits[name] == total else "PARTIAL", f"{hits[name]}/{total} studies for {assembly}")
                   if hits[name] else ("BLOCKED", "no matching RNA data, use data import-rna"))
            for name in ("rna_qc", "rna_expression", "scrna_cells", "scrna_composition", "rna_differential", "pathway_enrichment")}


def refresh(base, release, url):
    """Explicitly adopt tracked pathways. No R runtime, count matrix or source descriptor needed."""
    from . import active_versions, load, pathways, verify
    versions = active_versions()
    if base != versions.get(DATASET) or release == base:
        raise ValueError("refresh requires the active RNA release as --from and a new release tag")
    previous = load(DATASET, base)
    verify(previous, rebuild=False)
    results, changed = [], []
    for source in json.loads((previous.directory / "source.json").read_bytes()):
        record, tables = projections.unpack(source, "RNA")
        before = record.get("derivation")
        record, tables = pathways.refresh(record, tables, versions, accept=True)
        if record.get("derivation") != before:
            changed.append(record["id"])
        results.append({**record, "_tables": tables})
    if not changed:
        raise ValueError("no tracked pathway releases changed")
    meta = projections.save(DATASET, results, release, url, expected_active=versions)
    return {**meta, "refreshed": changed, "from": base}
