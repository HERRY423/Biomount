"""Finite project catalogs used by live resources and frozen snapshots."""

from __future__ import annotations

import hashlib
import json
import re
from dataclasses import dataclass, field
from functools import cached_property
from pathlib import Path

from .resources import ResourceNotFound, _releases, dossier_markdown, gene_dossier
from .tools import UNIPROT_ACC, parse_vcflike, protein_sequence, variant_annotate
from .reference import Sequence
from . import variants as alleles

JSON = "application/json"
PROJECT_FORMAT = "biomount.project.v1"
# Frozen paths use uppercase keys. HGNC includes names such as C4B_2
# and HOXA@. An at sign is only valid at the very end of a symbol.
GENE_KEY = r"[A-Z0-9][A-Z0-9._-]*@?"
WINDOWS_DEVICES = {"CON", "PRN", "AUX", "NUL", *(f"{p}{i}" for p in ("COM", "LPT") for i in range(1, 10))}


def json_bytes(value):
    return (json.dumps(value, sort_keys=True, ensure_ascii=False, indent=2, allow_nan=False) + "\n").encode("utf-8")


def gene_key(raw):
    """Use one canonical key for a project path and a rule's gene selector."""
    if isinstance(raw, str) and raw.isascii():
        key = raw.strip().upper()
        if re.fullmatch(GENE_KEY, key) and not key.endswith(".") and key.split(".")[0] not in WINDOWS_DEVICES:
            return key
    raise ValueError("invalid genes identifier")


def _identifier(kind, raw, assembly):
    if not isinstance(raw, str):
        raise ValueError(f"{kind} identifier must be a string")
    value = raw.strip().upper()
    if kind == "proteins" and UNIPROT_ACC.fullmatch(value):
        return value
    if kind == "genes":
        return gene_key(raw)
    if kind == "variants":
        if alleles.SPDI.fullmatch(value):
            edit = alleles.parse_edit(value, assembly)
            if edit.deleted == edit.inserted or (edit.deleted == 0 and not edit.inserted):
                raise ValueError("project variants must change the reference")
            return f"{edit.contig.accession}:{edit.start}:{edit.deleted}:{edit.inserted}"
        parsed = parse_vcflike(value)
        if parsed:
            chrom, pos, ref, alt = parsed
            if chrom.isdigit() and 1 <= int(chrom) <= 22:
                chrom = str(int(chrom))
            elif chrom not in ("X", "Y", "MT"):
                raise ValueError(f"invalid chromosome: {chrom}")
            if pos > 0 and ref != alt:
                return f"{chrom}-{pos}-{ref}-{alt}"
    raise ValueError(f"invalid {kind} identifier: {raw!r}")


@dataclass(frozen=True)
class Project:
    name: str
    assembly: str
    genes: tuple
    variants: tuple
    proteins: tuple

    privacy: str = "open"
    sample_derived: tuple = ()
    allow_public_ids: bool = False
    literature: tuple = ()

    drift: dict = field(default_factory=dict)

    papers: tuple = ()
    discovery_sha256: str | None = None
    source_root: Path | None = field(default=None, compare=False, repr=False)

    spatial: tuple = ()
    transcriptomes: tuple = ()

    @classmethod
    def parse(cls, spec, *, source_root=None):
        from .drift_schema import PROJECT_FIELDS, settings
        fields = {"format", "name", "assembly", "genes", "variants", "proteins", "privacy", "sample_derived", "allow_public_ids", "literature", "papers", "discovery_sha256", "spatial", "transcriptomes"}
        if not isinstance(spec, dict) or set(spec) - fields - PROJECT_FIELDS or spec.get("format") != PROJECT_FORMAT:
            raise ValueError(f"expected {PROJECT_FORMAT} and known project fields")
        name, assembly = spec.get("name"), spec.get("assembly")
        if not isinstance(name, str) or not re.fullmatch(r"[a-z0-9][a-z0-9-]*", name):
            raise ValueError("project name must be a lowercase ASCII slug")
        if name.upper() in WINDOWS_DEVICES:
            raise ValueError("project name is reserved on Windows")
        if assembly not in ("GRCh37", "GRCh38"):
            raise ValueError("assembly must be GRCh37 or GRCh38")
        selections = []
        for kind in ("genes", "variants", "proteins"):
            values = spec.get(kind, [])
            if not isinstance(values, list):
                raise ValueError(f"{kind} must be an array")
            selections.append(tuple(sorted({_identifier(kind, raw, assembly) for raw in values})))
        literature = spec.get("literature", [])
        if not isinstance(literature, list):
            raise ValueError("literature must be an array of network names")
        if literature:
            from .local.literature import network_name
            literature = sorted({network_name(value) for value in literature})
        literature = tuple(literature)
        from .local.pubmed import pmid
        papers = spec.get("papers", [])
        if not isinstance(papers, list):
            raise ValueError("papers must be a list of PMIDs")
        papers = tuple(sorted({pmid(value) for value in papers}))
        discovery = spec.get("discovery_sha256")
        if discovery is not None and (not isinstance(discovery, str) or not re.fullmatch("[0-9a-f]{64}", discovery)):
            raise ValueError("invalid discovery receipt SHA-256")
        from .local.projections import identifier
        spatial = spec.get("spatial", [])
        if not isinstance(spatial, list):
            raise ValueError("spatial must be an array of section identifiers")
        spatial = tuple(sorted({identifier(section) for section in spatial}))
        studies = spec.get("transcriptomes", [])
        if not isinstance(studies, list):
            raise ValueError("transcriptomes must be an array of study identifiers")
        studies = tuple(sorted({identifier(k) for k in studies}))
        if not any(selections) and not literature and not papers and not spatial and not studies:
            raise ValueError("a project must select at least one gene, variant, protein, paper, literature network, spatial section or RNA study")
        from .policy import mode_name
        privacy = mode_name(spec.get("privacy", "open"))
        sample = spec.get("sample_derived", ["transcriptomes"] if studies else [])
        if not isinstance(sample, list) or any(k not in ("genes", "variants", "proteins", "literature", "papers", "spatial", "transcriptomes") for k in sample):
            raise ValueError("sample_derived must list genes, variants, proteins, literature, papers, spatial or transcriptomes")
        public = spec.get("allow_public_ids", False)
        if not isinstance(public, bool):
            raise ValueError("allow_public_ids must be a boolean")
        return cls(name, assembly, *selections, privacy, tuple(sorted(set(sample))), public, literature, settings(spec),
                   papers, discovery, source_root, spatial, studies)

    @classmethod
    def load(cls, path):
        path = Path(path).resolve()
        return cls.parse(json.loads(path.read_text(encoding="utf-8-sig")), source_root=path.parent)

    def spec(self):
        return {**self.drift, **({"transcriptomes": list(self.transcriptomes)} if self.transcriptomes else {}),
                **({"spatial": list(self.spatial)} if self.spatial else {}), **({"papers": list(self.papers)} if self.papers else {}),
                **({"discovery_sha256": self.discovery_sha256} if self.discovery_sha256 else {}), **({"privacy": self.privacy} if self.privacy != "open" else {}),
                **({"sample_derived": list(self.sample_derived)} if self.sample_derived or self.transcriptomes else {}),
                **({"allow_public_ids": True} if self.allow_public_ids else {}),
                **({"literature": list(self.literature)} if self.literature else {}),
                "format": PROJECT_FORMAT, "name": self.name, "assembly": self.assembly,
                "genes": list(self.genes), "variants": list(self.variants), "proteins": list(self.proteins)}

    @property
    def prefix(self):
        return f"bio://project/{self.name}/"

    @cached_property
    def variant_catalog(self):
        groups = {}
        for item in self.variants:
            edit = alleles.parse_edit(item, self.assembly)
            sequence = Sequence(edit.contig, capture=False)
            identity = alleles.identify(edit, sequence)
            key = alleles.representative(identity, sequence) if identity.get("vrs_id") else item
            entry = groups.setdefault(key, {"aliases": [], "identity": identity})
            entry["aliases"].append(item)
        return groups

    def groups(self):
        yield "releases", "releases.json", {"releases.json": JSON}
        for symbol in self.genes:
            base = f"gene/{symbol}/"
            yield "gene", symbol, {base + "record.json": JSON, base + "summary.md": "text/markdown"}
        for variant in self.variant_catalog:
            slug = variant if len(variant) <= 120 and ":" not in variant else "sha256-" + hashlib.sha256(variant.encode()).hexdigest()
            yield "variant", variant, {f"variant/{self.assembly}/{slug}/annotation.json": JSON}
        for accession in self.proteins:
            base = f"protein/{accession}/"
            yield "protein", accession, {base + "sequence.fasta": "text/x-fasta", base + "evidence.json": JSON}
        for ident in self.spatial:
            from .spatial_analysis import VIEWS
            from .spatial_frames import VIEWS as REGISTERED
            base = f"spatial/{ident}/"
            yield "spatial", ident, {base + "record.json": JSON, **{base + p: mime for p, mime in {**VIEWS, **REGISTERED}.items()}}
        for ident in self.transcriptomes:
            from .rna_analysis import OPTIONAL, VIEWS
            from .local.pathways import VIEWS as DERIVED, ISSUES
            base = f"transcriptome/{ident}/"
            views = {p: mime for group in (VIEWS, DERIVED, ISSUES, *OPTIONAL.values()) for p, mime in group.items()}
            yield "transcriptome", ident, {base + "record.json": JSON, **{base + p: mime for p, mime in views.items()}}
        for ident in self.papers:
            yield "paper", ident, {f"paper/{ident}/record.json": JSON}
        for name in self.literature:
            from .local import LITERATURE_MIME as MIME
            base = f"literature/{name}/"
            yield "literature", name, {base + "network.json": JSON, base + "references.bib": MIME["bibtex"],
                                       base + "references.ris": MIME["ris"]}

    def evidence_index(self, observed=None):
        records, identities = [], {}
        for kind, key, files in self.groups():
            path = next(p for p in files if p.endswith(".json"))
            record = {"kind": kind, "identifier": key, "path": path}
            if kind == "variant":
                entry = self.variant_catalog[key]
                record["aliases"] = sorted(entry["aliases"])
                identity = entry["identity"] if observed is None else observed.get(key, {})
                vid = identity.get("vrs_id")
                if vid:
                    group = identities.setdefault(vid, {"spdi": identity["spdi"], "paths": [], "aliases": []})
                    if group["spdi"] != identity["spdi"]:
                        raise ValueError("conflicting contextual SPDI for a VRS identity")
                    group["paths"].append(path)
                    group["aliases"] = sorted(set(group["aliases"]) | set(record["aliases"]))
                    record["vrs_id"] = vid
            records.append(record)
        return {"project": self.name, "assembly": self.assembly, "records": records, "alleles": identities}

    @cached_property
    def path_index(self):
        """Resolve a mounted project path without walking the panel on every read."""
        index = {path: (kind, key, mime) for kind, key, files in self.groups() for path, mime in files.items()}
        for path in ("project.json", "evidence.json", "status.json"):
            index[path] = ("project", path, JSON)
        if self.discovery_sha256:
            index["discovery.json"] = ("project", "discovery.json", JSON)
        return index

    def live_gene(self, path):
        match = re.fullmatch(r"gene/([^/]+)/live\.json", path)
        if match and self.assembly == "GRCh38" and f"gene/{match[1]}/record.json" in self.path_index:
            from .local.catalog import current_catalog
            if current_catalog():
                return match[1]
        return None

    def has_resource(self, uri):
        if not uri.startswith(self.prefix):
            return False
        path = uri[len(self.prefix):]
        return (self._listed(path, {}) if path in self.path_index else self.live_gene(path) is not None)

    def _listed(self, path, available):
        kind, key, _ = self.path_index[path]
        if kind not in ("spatial", "transcriptome") or path.endswith("/record.json"):
            return True
        from .local.projections import published_views
        if (kind, key) not in available:
            available[kind, key] = published_views(kind, key, self.assembly)
        return path.rsplit("/", 1)[-1] in available[kind, key]

    def list_resources(self):
        available = {}
        files = {path: entry[2] for path, entry in self.path_index.items() if self._listed(path, available)}
        from .local.catalog import current_catalog
        if self.assembly == "GRCh38" and current_catalog():
            files.update({f"gene/{sym}/live.json": JSON for sym in self.genes})
        return [{"uri": self.prefix + path, "name": path, "mimeType": mime} for path, mime in files.items()]

    def read(self, uri, ctx):
        from .policy import mount
        with mount(project=self):
            return self._read(uri, ctx)

    def _read(self, uri, ctx):
        if not uri.startswith(self.prefix):
            raise ResourceNotFound(uri)
        path = uri[len(self.prefix):]
        if path == "status.json":
            from .resources import _status
            return JSON, json_bytes(_status()).decode()
        if path == "project.json":
            return JSON, json_bytes(self.spec()).decode()
        if path == "discovery.json" and self.discovery_sha256:
            from .discovery import read_receipt
            return JSON, read_receipt(self)[0].decode("utf-8")
        if path == "evidence.json":
            return JSON, json_bytes(self.evidence_index()).decode()
        from .local import catalog
        entry = self.path_index.get(path)
        symbol = self.live_gene(path) if entry is None else None
        if symbol:
            value = acquire("gene", symbol, self.assembly)
            if not value["gene"].get("summary"):
                from . import policy
                from .tools import gene_class
                from .fetch import Request, fetch, q
                mounted = policy.current()
                sensitivity = gene_class(symbol)
                if mounted.mode == "open" or (mounted.mode == "private" and mounted.public_ids and sensitivity == "S0"):
                    result = fetch(Request(q("https://mygene.info/v3/query", q="symbol:" + symbol, species="human",
                                             fields="symbol,summary", size=1), "MyGene.info", input_class=sensitivity))
                    hit = next((h for h in result.get("hits", []) if h.get("symbol") == symbol), {})
                    value["gene"]["summary"] = hit.get("summary")
                    value["gene"].setdefault("components", {})["refseq_summary"] = {"status": "ok" if hit.get("summary") else "not_found"}
            return JSON, json_bytes({**value, "provenance": ctx.provenance()}).decode()
        if entry is None:
            raise ResourceNotFound(uri)
        kind, key, mime = entry
        if kind == "gene" and self.assembly == "GRCh38":
            local = catalog.current_catalog()
            if local:
                try:
                    return catalog.read(local, key, path.rsplit("/", 1)[1])
                except ResourceNotFound:
                    pass
        value = acquire(kind, key, self.assembly)
        return mime, render(kind, key, path, value, ctx.provenance()).decode("utf-8")


def acquire(kind, key, assembly):
    if kind in ("spatial", "transcriptome"):
        from .local.spatial import section
        from .local.rna import study
        record, tables = (section if kind == "spatial" else study)(key, assembly)
        return {"record": record, "tables": tables}
    if kind == "paper":
        from .local.pubmed import record
        return record(key)
    if kind == "gene":
        from .local import catalog, current_releases_only
        path = catalog.current_catalog() if assembly == "GRCh38" and not current_releases_only() else None
        if path:
            try:
                return catalog.dossier(path, key)
            except ResourceNotFound:
                pass
        return gene_dossier(key, assembly)
    if kind == "variant":
        return variant_annotate({"variant": key, "build": assembly})
    if kind == "protein":
        return protein_sequence({"protein": key}).text
    if kind == "literature":
        from .local.literature import project_files
        return project_files(key)
    return _releases(assembly)


def render(kind, key, path, value, provenance):
    if kind in ("spatial", "transcriptome"):
        if not path.endswith("/record.json"):
            table = value["tables"].get(path.rsplit("/", 1)[-1])
            if table is None:
                raise ResourceNotFound(path)
            return table.encode()
        value = value["record"]
    if kind == "literature":
        if path.endswith((".bib", ".ris")):
            return value["ris" if path.endswith(".ris") else "bibtex"].encode("utf-8")
        value = value["record"]
    if path.endswith("summary.md"):
        return dossier_markdown(value, provenance).encode("utf-8")
    if kind == "protein":
        data = value.encode("utf-8")
        if path.endswith("sequence.fasta"):
            return data
        value = {"accession": key, "file": "sequence.fasta", "sha256": hashlib.sha256(data).hexdigest(),
                 "size": len(data)}
    return json_bytes({**value, "provenance": provenance})
