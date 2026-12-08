"""Read-only Layer 0 gene identities, user-supplied HGNC exports and local evidence."""

import csv
import hashlib
import io
import json
from functools import lru_cache
from importlib import resources
from pathlib import Path

from .config import CONFIG
from .fetch import LocalMiss, current


def data_file(name):
    return resources.files("biomount").joinpath("data").joinpath(name)


def observe(name, url, artifact, value, **versions):
    """Capture the exact local extract used, including in an explicitly requested freeze."""
    ctx = current()
    body = value if isinstance(value, bytes) else json.dumps(value, ensure_ascii=True, sort_keys=True, separators=(",", ":")).encode()
    sha = hashlib.sha256(body).hexdigest()
    source = {"name": name, "url": url, "method": "LOCAL", "artifact": artifact, "response_sha256": sha}
    if source not in ctx.sources:
        if ctx.capture:
            ctx.capture(sha, body)
        ctx.sources.append(source)
    ctx.data_versions.update(versions)


@lru_cache(maxsize=2)
def _genes(path, modified, size):
    if path:
        data = Path(path).read_bytes()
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
        ensembl = [v for v in row["ensembl_gene_id"].split("|") if v]
        record = {"symbol": row["symbol"], "name": row["name"], "hgnc_id": row["hgnc_id"],
                  "entrez_id": int(row["entrez_id"]) if row["entrez_id"].isdigit() else None,
                  "ensembl_gene_ids": ensembl, "ensembl_gene_id": ensembl[0] if len(ensembl) == 1 else None,
                  "aliases": [v for v in (row.get("alias_symbol") or "").split("|") if v],
                  "scope": "local_gene_identity"}
        records.append(record)
        for key in (row["symbol"], row["hgnc_id"], row["entrez_id"], *ensembl):
            if key:
                identifiers.setdefault(key.upper(), []).append(record)
    if not records:
        raise ValueError("empty local gene catalog")
    return records, identifiers, hashlib.sha256(data).hexdigest(), provider, url


def catalog():
    if CONFIG.hgnc_tsv:
        path = Path(CONFIG.hgnc_tsv)
        info = path.stat()
        return _genes(str(path.resolve()), info.st_mtime_ns, info.st_size)
    return _genes(None, None, None)


def _capture(rows):
    _, _, sha, provider, url = catalog()
    for row in rows:
        link = url + str(row["entrez_id"]) if provider == "MyGene.info" else url
        observe(provider, link, "local gene identity", row, local_gene_catalog_sha256=sha)


def lookup(term):
    _, by_id, _, _, _ = catalog()
    key = term.upper()
    if key.startswith("ENSG"):
        key = key.split(".")[0]
    matches = by_id.get(key, [])
    if len(matches) != 1:
        raise LocalMiss("No unique identity in the selected gene catalog.")
    _capture(matches)
    return dict(matches[0])


def search(term, size):
    rows = catalog()[0]
    token = term.casefold()
    hits = [r for r in rows if token in r["symbol"].casefold() or token in r["name"].casefold()
            or token in {str(v).casefold() for v in (r["entrez_id"], r["hgnc_id"], *r["ensembl_gene_ids"], *r["aliases"])}]
    hits.sort(key=lambda r: (r["symbol"].casefold() != token, r["symbol"]))
    selected = hits[:size]
    if not selected:
        raise LocalMiss()
    _capture(selected)
    return selected


@lru_cache(maxsize=2)
def _snapshot(directory, expected):
    from .snapshots import Snapshot
    snap = Snapshot(directory, expected)
    snap.verify()
    index = json.loads(snap.read("evidence.json")[1])
    paths = {}
    for entry in index["records"]:
        for key in [entry["identifier"], *entry.get("aliases", ()), entry.get("vrs_id")]:
            if key:
                paths.setdefault((entry["kind"], key), entry["path"])
    for vid, group in index.get("alleles", {}).items():
        paths["variant", group["spdi"]] = paths["variant", vid]
    return snap, paths


def prepare():
    catalog()
    if CONFIG.l0_snapshot:
        _snapshot(CONFIG.l0_snapshot, CONFIG.l0_snapshot_id)


def frozen_record(kind, key, assembly=None):
    if not CONFIG.l0_snapshot:
        return None
    snap, paths = _snapshot(CONFIG.l0_snapshot, CONFIG.l0_snapshot_id)
    if assembly and assembly != snap.manifest["assembly"]:
        return None
    path = paths.get((kind, key))
    if not path:
        return None
    body = snap.read(path)[1]
    record = json.loads(body)
    ctx = current()
    for source in record.get("provenance", {}).get("sources", []):
        if source not in ctx.sources:
            sha = source["response_sha256"]
            if ctx.capture:
                ctx.capture(sha, snap.read(f"sources/{sha}.bin")[1])
            ctx.sources.append(source)
    # Keep inherited versions scoped to their original record in a mixed local panel.
    ctx.data_versions.setdefault("layer0_record_versions", {})[path] = record.get("provenance", {}).get("data_versions", {})
    observe("Biomount snapshot", snap.prefix + path, "verified frozen record", body,
            layer0_snapshot_id=snap.id, layer0_data_origin=snap.manifest["data_origin"])
    if kind == "protein":
        fasta = snap.read(path.rsplit("/", 1)[0] + "/" + record["file"])[1]
        if hashlib.sha256(fasta).hexdigest() != record["sha256"]:
            raise ValueError("local protein evidence digest mismatch")
        return fasta.decode("utf-8")
    return {k: v for k, v in record.items() if k != "provenance"}
