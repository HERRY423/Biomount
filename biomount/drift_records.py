"""Read verified evidence, recover legacy extracts, and match identities without guessing."""

import hashlib
import json
import re
import struct
import zlib
from collections import defaultdict
from dataclasses import dataclass
from functools import cached_property

from . import clinvar_index, clinvar_variants
from .drift_capture import entity_identity, sequence_digest
from .reference import chromosome
from .variants import parse_vcflike


def body(snap, path):
    return json.loads(snap.read(path)[1])


def stable_id(value):
    return re.sub(r"\.\d+$", "", value) if isinstance(value, str) else value


def unique_matches(old, new, keys):
    """Prefer stronger keys. Never use an alias to override disagreeing primary IDs."""
    left, right = set(range(len(old))), set(range(len(new)))
    old_keys, new_keys = [keys(r) for r in old], [keys(r) for r in new]
    matches = []
    depth = max((len(k) for k in old_keys + new_keys), default=0)
    for level in range(depth):
        x, y = defaultdict(list), defaultdict(list)
        for indices, allkeys, groups in ((left, old_keys, x), (right, new_keys, y)):
            for i in indices:
                if allkeys[i][level]:
                    groups[allkeys[i][level]].append(i)
        for k in sorted(x.keys() & y.keys()):
            if len(x[k]) != 1 or len(y[k]) != 1:
                continue
            i, j = x[k][0], y[k][0]
            if any(a and b and a != b for a, b in zip(old_keys[i][:level], new_keys[j][:level])):
                continue
            matches.append((old[i], new[j]))
            left.remove(i)
            right.remove(j)
    return matches, [old[i] for i in sorted(left)], [new[i] for i in sorted(right)]


@dataclass
class Record:
    side: object
    kind: str
    key: str
    path: str
    data: dict
    ordinal: int

    @cached_property
    def identity(self):
        return entity_identity(self.kind, self.key, self.data)

    @cached_property
    def ref(self):
        sha = self.side.snap.files[self.path]["sha256"]
        return {"record": "sha256:" + sha if self.side.private else self.path, "sha256": sha}

    @cached_property
    def entity(self):
        if self.side.private:
            return {"type": self.kind, "label": f"{self.kind}-{self.ordinal:05d}"}
        return {"type": self.kind, "label": self.key, **self.identity}

    def keys(self):
        ident = self.identity
        if self.kind == "gene":
            return ident.get("hgnc_id"), stable_id(ident.get("ensembl_gene_id"))
        if self.kind == "variant":
            ref = ident.get("spdi")
            if not ref:
                rows = self.data.get("results", [])
                if (len(rows) == 1 and rows[0].get("ref_check") in ("ok", "match")
                        and rows[0].get("annotation_status") != "ref_mismatch" and rows[0].get("normalization_status") != "ref_mismatch"):
                    vcf = parse_vcflike(self.key or "")
                    if vcf and len(vcf[2]) == len(vcf[3]) == 1:
                        chrom, pos, deleted, inserted = vcf
                        accession = chromosome(self.side.assembly, chrom).accession
                        ref = f"{accession}:{pos-1}:{deleted}:{inserted}"
            return ident.get("vrs_id"), ref
        if self.kind == "transcriptome":
            study = (ident["study_namespace"], ident["study_accession"]) if "study_accession" in ident else None
            return study, (self.side.spec.get("name"), self.key)
        if self.kind == "spatial":
            physical = (ident["section_namespace"], ident["section_accession"]) if "section_accession" in ident else None
            return physical, (self.side.spec.get("name"), self.key)
        return self.key, None

    @cached_property
    def recorded_versions(self):
        direct = self.data.get("provenance", {}).get("data_versions") or {}
        versions = dict(direct)
        datasets = dict(direct.get("datasets", {}))
        inherited, sources = defaultdict(list), defaultdict(list)
        pending = list(direct.get("layer0_record_versions", {}).values())
        while pending:
            layer = pending.pop()
            pending.extend(layer.get("layer0_record_versions", {}).values())
            for name, details in layer.get("datasets", {}).items():
                sources[name].append(details)
            for key, val in layer.items():
                if key not in ("datasets", "layer0_record_versions") and val is not None:
                    inherited[key].append(val)
        # Snapshot reuse can combine independent archived records. Only an
        # unambiguous inherited version can fill a gap in this record's provenance.
        for target, candidates in ((versions, inherited), (datasets, sources)):
            for key, values in candidates.items():
                if target.get(key) is None and all(v == values[0] for v in values):
                    target[key] = values[0]
        versions["datasets"] = datasets
        return versions

    def version(self, name):
        versions = self.recorded_versions
        ds = versions["datasets"]
        if name == "clinvar-counts":
            name = "clinvar-variants" if self.data.get("clinvar_count_method") == "variant_summary_assembly_exact_class" else "clinvar"
        elif name == "clinvar" and self.data.get("clinvar_variants"):
            name = "clinvar-variants"
        if name and name.startswith("gnomad-sites:"):
            freq = self.data.get("population_frequency") or {}
            stratum = name.partition(":")[2]
            covered = freq.get("coverage", {}).get(stratum) or ""
            components = covered.removeprefix("reported_in_").split("_and_") if covered.startswith("reported_in_") else [stratum]
            keys = [(k, f"gnomad-sites:{freq.get('dataset')}:{k}") for k in components]
            slices = {k: ds[key] for k, key in keys if key in ds}
            if slices:
                return {"data_version": freq.get("gnomad_sites_release"), "slices": slices}
            return freq.get("gnomad_sites_release")
        if name in ds:
            info = ds[name]
            fingerprints = sorted(info.get("files", {}).values())
            return {"release": info["release"], "source_sha256": fingerprints} if fingerprints else info.get("release")
        if name == "clinvar-variants":
            return (self.data.get("clinvar_variants") or {}).get("release")
        if name == "gnomad-sites":
            return (self.data.get("population_frequency") or {}).get("gnomad_sites_release")
        keys = {"hgnc": ("local_gene_catalog_sha256",), "clinvar": ("clinvar_variant_summary_tsv_sha256",),
                "clinvar-counts": ("clinvar_variant_summary_tsv_sha256",), "vep": ("local_vep", "vep_cache_version", "ensembl_release"),
                "gnomad-constraint": ("gnomad_constraint_release",), "uniprot-human": ("uniprot_release",)}
        for key in keys.get(name, ()):
            if versions.get(key) is not None:
                return versions[key]
        if name == "gnomad-constraint":
            return (self.data.get("gnomad_constraint") or {}).get("gnomad_constraint_release")
        return None

    @cached_property
    def clinical(self):
        new = self.data.get("clinvar_variants")
        if new is not None:
            if new.get("format") != clinvar_variants.FORMAT or new.get("assembly") != self.side.assembly:
                raise ValueError("invalid ClinVar evidence format or assembly")
            return new
        old_classes = {"pathogenic": "P", "likely_pathogenic": "LP", "vus": "VUS"}
        for source in self.data.get("provenance", {}).get("sources", []):
            if source.get("artifact") != "gene-specific index extract" or source.get("name") != "NCBI ClinVar":
                continue
            extract = body(self.side.snap, "sources/" + source["response_sha256"] + ".bin")
            if extract.get("format") != clinvar_index.FORMAT or extract.get("gene") not in (self.key, self.identity.get("symbol")):
                continue
            ids = extract["variation_ids"]
            rows = [{"variation_id": vid, "clnsig_class": old_classes[label], "legacy_pointer": f"/variation_ids/{label}/{i}",
                     "source_sha256": source["response_sha256"]} for label, group in ids.items()
                    for i, vid in enumerate(group) if label in old_classes]
            return {"rows": rows, "format": clinvar_index.FORMAT, "complete_release": False}
        return None

    @cached_property
    def clinical_pointers(self):
        pointers = {}
        for i, row in enumerate((self.clinical or {}).get("rows", [])):
            if "legacy_pointer" in row:
                location = {"pointer": row["legacy_pointer"], "source_sha256": row["source_sha256"]}
            else:
                location = {"pointer": f"/clinvar_variants/rows/{i}"}
            pointers[row["variation_id"]] = {**self.ref, **location}
        return pointers

    def proves_absent(self, vid):
        evidence = self.clinical or {}
        sha = evidence.get("membership_sha256")
        if not evidence.get("complete_release") or not sha:
            return False
        path = "sources/" + sha + ".bin"
        if path not in self.side.snap.manifest["evidence"][self.path]:
            raise ValueError("ClinVar release membership lacks a verified source")
        if sha not in self.side.memberships:
            data = zlib.decompress(self.side.snap.read(path)[1])
            if len(data) % 8:
                raise ValueError("invalid ClinVar release membership")
            self.side.memberships[sha] = data
        packed = self.side.memberships[sha]
        # Binary search in the packed, big-endian sorted uint64 array, also on Python 3.9.
        wanted = struct.pack(">Q", vid)
        lo, hi = 0, len(packed)//8
        while lo < hi:
            mid = (lo + hi) // 2
            if packed[8*mid:8*mid+8] < wanted:
                lo = mid + 1
            else:
                hi = mid
        return packed[8*lo:8*lo+8] != wanted

    def protein_digest(self):
        filename = self.data.get("file")
        if not filename:
            return None
        path = self.path.rpartition("/")[0] + "/" + filename
        _, raw = self.side.snap.read(path)
        if hashlib.sha256(raw).hexdigest() != self.data.get("sha256"):
            raise ValueError("protein sequence digest disagrees with frozen evidence")
        return sequence_digest(raw.decode("ascii"))


class Side:
    def __init__(self, snap, private=False):
        self.snap, self.private = snap, private
        self.assembly = snap.manifest["assembly"]
        self.spec = body(snap, "project.json")
        if self.spec.get("assembly") != self.assembly:
            raise ValueError("snapshot manifest and project assemblies differ")
        self.memberships, self.references = {}, {}
        self.compared_paths = set()
        index = body(snap, "evidence.json")["records"]
        paths = {r["path"] for r in index}
        if len(paths) != len(index) or paths != set(snap.manifest["evidence"]):
            raise ValueError("project index does not cover all frozen evidence exactly once")
        self.records = []
        for i, entry in enumerate(sorted(index, key=lambda r: r["path"]), 1):
            kind, path = entry["kind"], entry["path"]
            if kind == "releases":
                continue
            if kind not in ("gene", "variant", "protein", "literature", "paper", "spatial", "transcriptome"):
                raise ValueError("unrecognized frozen entity type")
            record = Record(self, kind, entry.get("identifier"), path, body(snap, path), i)
            self.records.append(record)
            for acc, sha in (record.data.get("clinvar_variants") or {}).get("references", {}).items():
                self._reference(acc, sha)
            if kind == "variant":
                for row in record.data.get("results", []):
                    spdi = row.get("spdi")
                    reference = row.get("vrs", {}).get("location", {}).get("sequenceReference", {}).get("refgetAccession")
                    for refget in (row.get("refget"), reference):
                        if spdi and refget:
                            self._reference(spdi.partition(":")[0], refget)
                for src in record.data.get("provenance", {}).get("sources", []):
                    if src.get("artifact") == "reference sequence interval":
                        ref = body(snap, "sources/" + src["response_sha256"] + ".bin")
                        self._reference(ref["accession"], ref["refget"])

    @cached_property
    def clinical_locations(self):
        by_id = defaultdict(list)
        for record in self.records:
            if record.kind in ("gene", "variant"):
                for row in (record.clinical or {}).get("rows", []):
                    by_id[record.kind, row["variation_id"]].append((record, row))
        return by_id

    def _reference(self, accession, refget):
        if self.references.setdefault(accession, refget) != refget:
            raise ValueError("conflicting reference refget digests for the same accession")
