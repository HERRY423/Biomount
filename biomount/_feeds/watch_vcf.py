"""Resolve VCF alleles against one pinned set of local releases."""

from collections import Counter
from contextlib import ExitStack, closing
import re

from . import clinvar_variants, execution, local, variants
from .assemblies import ToolInputError
from .reference import Sequence, chromosome

_BASES = re.compile("[ACGT]+", re.I | re.ASCII)
_COORD = re.compile("[1-9][0-9]{0,9}")


def _unsupported(alt):
    if len(alt) == 1 and alt in "ACGTacgt":
        return None
    if alt == "*":
        return "spanning_deletion"
    if alt in ("<NON_REF>", "<*>"):
        return "non_ref"
    if alt == ".":
        return "no_alternate"
    if alt.startswith("<") and alt.endswith(">"):
        return "symbolic_sv"
    if "[" in alt or "]" in alt or alt.startswith(".") or alt.endswith("."):
        return "breakend"
    if len(alt) > variants.MAX_EDIT or not _BASES.fullmatch(alt):
        return "unsupported_allele"
    return None


class LocalAlleles(ExitStack):
    """One read transaction per scan. Retain counts, never genotype or sample fields."""

    def __init__(self, assembly, sources):
        super().__init__()
        self.assembly = assembly
        self.sources = sources
        self.sequences = {}
        self.db = None
        self.index_checked = False
        self.window = None
        self.last_block = {}
        self.contigs = {}
        self.failures = Counter()
        self.stats = {"assembly": assembly, "vrs_version": "2.0", "records": 0, "provided_identifiers": 0,
                      "alleles": 0, "multiallelic_records": 0, "partial_records": 0,
                      "normalized": 0, "clinvar_links": 0, "clinvar_index_missing": 0, "clinvar_unmapped": 0,
                      "failures": self.failures}

    def _sequence(self, contig):
        if contig not in self.sequences:
            if not self.sequences:
                self.reference = local.selected("reference:" + self.assembly, local_only=True)
                if self.reference:
                    self.stats["reference_version_sha256"] = execution.digest(self.reference.version)
            self.sequences[contig] = self.enter_context(Sequence.pinned(contig, self.reference))
        return self.sequences[contig]

    def _miss(self, reason):
        self.failures[reason] += 1
        return []

    def _open_index(self):
        self.index_checked = True
        self.dataset = local.selected("clinvar-variants", local_only=True)
        if not self.dataset:
            return
        self.stats["clinvar_version_sha256"] = execution.digest(self.dataset.version)
        stamp = local._stamp(self.dataset.index)
        local._verified_index(self.dataset.index, self.dataset.meta["index"]["sha256"], stamp)
        self.db = self.enter_context(closing(self.dataset.connect()))
        self.db.execute("BEGIN")
        clinvar_variants._complete(self.db, self.dataset, self.assembly)
        self.callback(self._check_index, stamp)
        self.has_vrs = any(self.db.execute(
            f"SELECT 1 FROM {table} WHERE assembly=? AND vrs_id IS NOT NULL LIMIT 1",
            (self.assembly,)).fetchone() for table in ("variants", "alternatives"))

    def _possible_snv(self, chrom, pos):
        # Most bases have no placement. Preserve all VRS aliases and indel
        # candidates. Only the absence of both indexes can rule out an SNV.
        if self.has_vrs:
            return True
        block = (pos - 1) // 65536
        if self.window != (chrom, block):
            # Fall back to indexed point lookups on unsorted input instead of
            # repeatedly loading whole windows for a handful of scattered sites.
            if block <= self.last_block.get(chrom, -1):
                return True
            self.last_block[chrom] = block
            args = self.assembly, chrom, block * 65536 + 1, (block + 1) * 65536
            self.positions = {n for table in ("variants", "alternatives") for n, in self.db.execute(
                f"SELECT pos_vcf FROM {table} WHERE assembly=? AND chrom=? AND pos_vcf BETWEEN ? AND ?", args)}
            self.window = chrom, block
        return pos in self.positions

    def _clinvar(self, edit, allele):
        if not self.index_checked:
            self._open_index()
        if self.db is None:
            self.stats["clinvar_index_missing"] += 1
            return []
        coords = (edit.contig.chrom, edit.start + 1, edit.deleted, edit.inserted)
        rows = clinvar_variants._rows(self.db, self.assembly, vcf=coords, vrs=allele["vrs_id"],
                                      spdi=allele["spdi"], sequence=self._sequence)
        if not rows:
            self.stats["clinvar_unmapped"] += 1
        return rows

    def _check_index(self, stamp):
        if local._stamp(self.dataset.index) != stamp:
            raise ValueError("ClinVar index changed during VCF scan")

    def resolve(self, columns, refs):
        self.stats["records"] += 1
        if len(columns) < 8:
            return self._miss("malformed_row")
        chrom, pos, _, ref, raw = columns[:5]
        if refs:
            self.stats["provided_identifiers"] += 1
        if "," not in raw:
            self.stats["alleles"] += 1
            reason = _unsupported(raw)
            if reason:
                self.stats["partial_records"] += int(bool(refs))
                self._miss(reason)
            return refs if reason or refs else self._resolve_one(chrom, pos, ref, raw, single=True)
        alts = raw.split(",")
        self.stats["alleles"] += len(alts)
        self.stats["multiallelic_records"] += 1
        # Row annotations are leads, never evidence for every ALT. Resolve
        # multiallelic rows independently and deduplicate leads on this line.
        result = dict.fromkeys(refs)
        gap = False
        for alt in alts:
            reason = _unsupported(alt)
            if reason:
                self._miss(reason)
                gap = True
            else:
                leads = self._resolve_one(chrom, pos, ref, alt)
                gap |= not leads
                result.update(dict.fromkeys(leads))
        if result and gap:
            self.stats["partial_records"] += 1
        return list(result)

    def _resolve_one(self, chrom, pos, ref, alt, *, single=False):
        if not _COORD.fullmatch(pos) or len(ref) > variants.MAX_EDIT or not _BASES.fullmatch(ref):
            return self._miss("unsupported_allele")
        try:
            if chrom not in self.contigs:
                if len(chrom) > 24:
                    return self._miss("unsupported_allele")
                contig = chromosome(self.assembly, chrom)
                self.contigs[chrom] = contig, self._sequence(contig)
            contig, seq = self.contigs[chrom]
            edit = variants.Edit(contig, int(pos) - 1, ref.upper(), alt.upper())
            # An unambiguous substitution never shifts. A verified negative
            # placement needs no VRS serialization if no feed can consume it.
            # None means one uncovered identifier, never a reference miss.
            if (single and len(ref) == len(alt) == 1 and edit.deleted != edit.inserted
                    and "clinvar" in self.sources and "gnomad" not in self.sources
                    and seq._stream is not None and seq.read(edit.start, edit.end) == edit.deleted):
                if not self.index_checked:
                    self._open_index()
                if self.db is not None and not self._possible_snv(contig.chrom, edit.start + 1):
                    self.stats["normalized"] += 1
                    self.stats["clinvar_unmapped"] += 1
                    return None
            allele = variants.identify(edit, seq)
        except ToolInputError:
            return self._miss("invalid_coordinate")
        if allele["status"] != "normalized":
            return self._miss(allele["status"])
        self.stats["normalized"] += 1
        result = []
        if "clinvar" in self.sources:
            rows = self._clinvar(edit, allele)
            if len(rows) > 1 or any(
                v.get("vrs_id") != allele["vrs_id"] for row in rows for v in row.get("source_rows", [])
            ):
                return self._miss("ambiguous_variation")
            if rows:
                result.append(f"VCV{rows[0]['variation_id']:09d}")
                self.stats["clinvar_links"] += 1
        if "gnomad" in self.sources or not result:
            result.append(allele["vrs_id"])
        return result
