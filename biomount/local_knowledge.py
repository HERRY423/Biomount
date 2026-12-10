"""Read-only Layer 0 gene identities, user-supplied HGNC exports and local evidence."""

import csv
import hashlib
import io
import json
from contextlib import closing, contextmanager
from contextvars import ContextVar
from functools import lru_cache
from importlib import resources
from pathlib import Path
from urllib.parse import urlsplit

from .config import CONFIG
from .local import _stamp, selected
from .local.indexes import hgnc_row
from .fetch import LocalMiss, current


def data_file(name):
    return resources.files("biomount").joinpath("data").joinpath(name)


def observe(name, url, artifact, value, *, dataset=None, release=None, files=None, **versions):
    """Capture the exact local extract used, including in an explicitly requested freeze."""
    ctx = current()
    body = value if isinstance(value, bytes) else json.dumps(value, ensure_ascii=True, sort_keys=True, separators=(",", ":")).encode()
    sha = hashlib.sha256(body).hexdigest()
    source = {"name": name, "url": url, "method": "LOCAL", "artifact": artifact, "response_sha256": sha}
    source["backend"] = "local"
    if dataset:
        source.update(dataset=dataset, release=release, files=files)
    with ctx.source_lock:
        if source not in ctx.sources:
            if ctx.capture:
                ctx.capture(sha, body)
            ctx.sources.append(source)
        ctx.data_versions.update(versions)


@lru_cache(maxsize=2)
def _genes(path, stamp):
    if path:
        data = path.read_bytes()
        if _stamp(path) != stamp:
            raise ValueError("HGNC export changed while reading the gene catalog")
        provider, url = "HGNC", "https://www.genenames.org/download/statistics-and-files/"
    else:
        data = data_file("genes.tsv").read_bytes().replace(b"\r\n", b"\n")
        provider, url = "MyGene.info", "https://mygene.info/v3/gene/"
    table = csv.DictReader(io.StringIO(data.decode("utf-8-sig")), delimiter="\t")
    if not {"symbol", "name", "hgnc_id", "entrez_id", "ensembl_gene_id"} <= set(table.fieldnames or ()):
        raise ValueError("expected a HGNC complete-set TSV with gene identifiers")
    records, identifiers = [], {}
    for row in table:
        if row.get("status", "Approved") != "Approved":
            continue
        record = hgnc_row(row)
        records.append(record)
        for key in (row["symbol"], row["hgnc_id"], row["entrez_id"], *record["ensembl_gene_ids"]):
            if key:
                identifiers.setdefault(key.upper(), []).append(record)
    if not records:
        raise ValueError("empty local gene catalog")
    return records, identifiers, hashlib.sha256(data).hexdigest(), provider, url


_pinned_genes = ContextVar("biomount_legacy_genes", default=None)
_pinned_layer = ContextVar("biomount_legacy_snapshot", default=None)


def catalog():
    frozen = _pinned_genes.get()
    if frozen is not None:
        return frozen
    if CONFIG.hgnc_tsv:
        path = Path(CONFIG.hgnc_tsv).resolve()
        return _genes(path, _stamp(path))
    return _genes(None, None)


def gene_catalog_info():
    ds = selected("hgnc")
    if ds:
        with closing(ds.connect()) as db:
            count = db.execute("SELECT count(*) FROM records").fetchone()[0]
        digest = next(iter(ds.meta["files"].values())).removeprefix("sha256:")
        return count, digest
    rows, _, digest, _, _ = catalog()
    return len(rows), digest


def prefer_snapshot():
    from .local import current_releases_only
    return bool(not current_releases_only() and CONFIG.l0_snapshot and (CONFIG.restricted or CONFIG.prefer != "remote"))


def has_local_genes():
    return CONFIG.restricted or (CONFIG.prefer != "remote" and
                                 any((CONFIG.hgnc_tsv, CONFIG.l0_snapshot, selected("hgnc"), selected("mane"))))


def _capture(rows):
    _, _, sha, provider, url = catalog()
    for row in rows:
        link = url + str(row["entrez_id"]) if provider == "MyGene.info" else url
        observe(provider, link, "local gene identity", row, local_gene_catalog_sha256=sha)


def lookup(term):
    key = term.upper()
    if key.startswith("ENSG"):
        key = key.split(".")[0]
    ds = selected("hgnc")
    if ds:
        _, matches = ds.lookup(key, 2)
        if len(matches) != 1:
            raise LocalMiss("No unique identity in the selected HGNC release.")
        return matches[0]
    _, by_id, _, _, _ = catalog()
    matches = by_id.get(key, [])
    if len(matches) != 1:
        raise LocalMiss("No unique identity in the selected gene catalog.")
    _capture(matches)
    return dict(matches[0])


def search(term, size):
    ds = selected("hgnc")
    if ds:
        with closing(ds.connect()) as db:
            rows = db.execute("SELECT data FROM records JOIN names USING(id) WHERE "
                              "instr(lower(id),lower(?)) OR instr(lower(name),lower(?)) OR "
                              "id IN (SELECT id FROM identifiers WHERE term=upper(?)) "
                              "ORDER BY id != upper(?), id LIMIT ?", (term, term, term, term, size))
            hits = [json.loads(row[0]) for row in rows]
        ds.record(hits)
        if not hits:
            raise LocalMiss("No matches in the selected HGNC release.")
        return hits
    rows = catalog()[0]
    token = term.casefold()
    hits = [r for r in rows if token in r["symbol"].casefold() or token in r["name"].casefold()
            or token in {str(v).casefold() for v in (r["entrez_id"], r["hgnc_id"], *r["ensembl_gene_ids"], *r["aliases"])}]
    hits.sort(key=lambda r: (r["symbol"].casefold() != token, r["symbol"]))
    page = hits[:size]
    if not page:
        raise LocalMiss()
    _capture(page)
    return page


@lru_cache(maxsize=2)
def _snapshot(directory, expected):
    from .snapshots import Snapshot
    snap = Snapshot(directory, expected)
    snap.verify()
    if snap.manifest.get("sample_inputs_redacted"):
        raise ValueError("a redacted snapshot has no identifiers for local lookups")
    index = json.loads(snap.read("evidence.json")[1])
    paths = {}
    for entry in index["records"]:
        for key in [entry["identifier"], *entry.get("aliases", ()), entry.get("vrs_id")]:
            if key:
                paths.setdefault((entry["kind"], key), entry["path"])
    for vid, group in index.get("alleles", {}).items():
        paths["variant", group["spdi"]] = paths["variant", vid]
    return snap, paths


@contextmanager
def pin_inputs():
    genes = catalog()
    layer = _snapshot(CONFIG.l0_snapshot, CONFIG.l0_snapshot_id) if prefer_snapshot() else None
    gene_token = _pinned_genes.set(genes)
    layer_token = _pinned_layer.set(layer)
    try:
        yield {"fallback_gene_table_sha256": genes[2], "layer0_snapshot_id": layer[0].id if layer else None}
    finally:
        _pinned_layer.reset(layer_token)
        _pinned_genes.reset(gene_token)


def prepare():
    gene_catalog_info()
    if CONFIG.l0_snapshot:
        _snapshot(CONFIG.l0_snapshot, CONFIG.l0_snapshot_id)


def frozen_record(kind, key, assembly=None):
    from .local import current_releases_only
    if current_releases_only() or not CONFIG.l0_snapshot:
        return None
    snap, paths = _pinned_layer.get() or _snapshot(CONFIG.l0_snapshot, CONFIG.l0_snapshot_id)
    if assembly and assembly != snap.manifest["assembly"]:
        return None
    path = paths.get((kind, key))
    if not path:
        return None
    body = snap.read(path)[1]
    record = json.loads(body)
    if record.get("status") == "local_miss":
        return None
    ctx = current()
    for archived in record.get("provenance", {}).get("sources", []):
        source = dict(archived)
        source["origin_backend"] = source.get("backend", "local" if source.get("method") == "LOCAL" else "remote")
        source["backend"] = "local"
        if source["method"] != "LOCAL" and source.get("input_class") != "S0":
            # Older snapshots predate field classification; preserve their response digest.
            parts = urlsplit(source["url"])
            source["url"] = parts._replace(path="", query="", fragment="", netloc=parts.netloc.rsplit("@", 1)[-1]).geturl()
            source.pop("body", None)
            source.pop("request_sha256", None)
        if source not in ctx.sources:
            sha = source["response_sha256"]
            if ctx.capture:
                ctx.capture(sha, snap.read(f"sources/{sha}.bin")[1])
            ctx.sources.append(source)
    # Keep inherited versions scoped to their original record in a mixed local panel.
    ctx.data_versions.setdefault("layer0_record_versions", {})[hashlib.sha256(body).hexdigest()] = record.get("provenance", {}).get("data_versions", {})
    observe("Biomount snapshot", snap.prefix, "verified frozen record", body,
            layer0_snapshot_id=snap.id, layer0_data_origin=snap.manifest["data_origin"])
    if kind == "protein":
        fasta = snap.read(path.rsplit("/", 1)[0] + "/" + record["file"])[1]
        if hashlib.sha256(fasta).hexdigest() != record["sha256"]:
            raise ValueError("local protein evidence digest mismatch")
        return fasta.decode("utf-8")
    return {k: v for k, v in record.items() if k != "provenance"}
