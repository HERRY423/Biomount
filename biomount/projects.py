"""Finite project catalogs used by live resources and frozen snapshots."""

from __future__ import annotations

import hashlib
import json
import re
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path

from .resources import ResourceNotFound, _releases, dossier_markdown, gene_dossier
from .tools import UNIPROT_ACC, parse_vcflike, protein_sequence, variant_annotate
from .reference import Sequence
from . import variants as alleles

JSON = "application/json"
PROJECT_FORMAT = "biomount.project.v1"
WINDOWS_DEVICES = {"CON", "PRN", "AUX", "NUL", *(f"{p}{i}" for p in ("COM", "LPT") for i in range(1, 10))}


def json_bytes(value):
    return (json.dumps(value, sort_keys=True, ensure_ascii=False, indent=2, allow_nan=False) + "\n").encode("utf-8")


def _identifier(kind, raw, assembly):
    if not isinstance(raw, str):
        raise ValueError(f"{kind} identifier must be a string")
    value = raw.strip().upper()
    if kind == "proteins" and UNIPROT_ACC.fullmatch(value):
        return value
    if kind == "genes" and re.fullmatch(r"[A-Z0-9][A-Z0-9.-]*", value) and not value.endswith("."):
        if value.split(".")[0] not in WINDOWS_DEVICES:
            return value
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

    @classmethod
    def parse(cls, spec):
        fields = {"format", "name", "assembly", "genes", "variants", "proteins"}
        if not isinstance(spec, dict) or set(spec) - fields or spec.get("format") != PROJECT_FORMAT:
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
        if not any(selections):
            raise ValueError("a project must select at least one gene, variant or protein")
        return cls(name, assembly, *selections)

    @classmethod
    def load(cls, path):
        return cls.parse(json.loads(Path(path).read_text(encoding="utf-8-sig")))

    def spec(self):
        return {"format": PROJECT_FORMAT, "name": self.name, "assembly": self.assembly,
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

    def list_resources(self):
        files = {"project.json": JSON, "evidence.json": JSON}
        for _, _, group in self.groups():
            files.update(group)
        return [{"uri": self.prefix + path, "name": path, "mimeType": mime} for path, mime in files.items()]

    def read(self, uri, ctx):
        if not uri.startswith(self.prefix):
            raise ResourceNotFound(uri)
        path = uri[len(self.prefix):]
        if path == "project.json":
            return JSON, json_bytes(self.spec()).decode()
        if path == "evidence.json":
            return JSON, json_bytes(self.evidence_index()).decode()
        for kind, key, files in self.groups():
            if path in files:
                value = acquire(kind, key, self.assembly)
                rendered = render(kind, key, path, value, ctx.provenance())
                return files[path], rendered.decode("utf-8")
        raise ResourceNotFound(uri)


def acquire(kind, key, assembly):
    if kind == "gene":
        return gene_dossier(key, assembly)
    if kind == "variant":
        return variant_annotate({"variant": key, "build": assembly})
    if kind == "protein":
        return protein_sequence({"protein": key}).text
    return _releases(assembly)


def render(kind, key, path, value, provenance):
    if path.endswith("summary.md"):
        return dossier_markdown(value, provenance).encode("utf-8")
    if kind == "protein":
        data = value.encode("utf-8")
        if path.endswith("sequence.fasta"):
            return data
        value = {"accession": key, "file": "sequence.fasta", "sha256": hashlib.sha256(data).hexdigest(),
                 "size": len(data)}
    return json_bytes({**value, "provenance": provenance})
