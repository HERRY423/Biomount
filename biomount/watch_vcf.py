"""Resolve unannotated, biallelic VCF rows against local reference bases only."""

from collections import Counter
from contextvars import copy_context
import re

from . import clinvar_variants, execution, fetch, local, variants
from .assemblies import ToolInputError
from .reference import Sequence


class LocalAlleles:
    """One resolver per stream scan. Retain counts, not sequences or sample fields."""

    def __init__(self, assembly, sources):
        self.assembly = assembly
        self.sources = sources
        self.failures = Counter()
        self.stats = {"assembly": assembly, "vrs_version": "2.0", "records": 0, "provided_identifiers": 0,
                      "normalized": 0, "clinvar_links": 0, "clinvar_index_missing": 0, "clinvar_unmapped": 0,
                      "failures": self.failures}

    def _miss(self, reason):
        self.failures[reason] += 1
        return []

    def _clinvar(self, edit, allele):
        # extract() normally records observations in the active call. Use a
        # disposable context so a large private cohort never accumulates there.
        fetch.start_call(None)
        dataset = local.selected("clinvar-variants")
        if not dataset:
            self.stats["clinvar_index_missing"] += 1
            return []
        self.stats["clinvar_version_sha256"] = execution.digest(dataset.version)
        coords = (edit.contig.chrom, edit.start + 1, edit.deleted, edit.inserted)
        data = clinvar_variants.extract(dataset, self.assembly, vcf=coords, vrs=allele["vrs_id"], spdi=allele["spdi"])
        if not data["rows"]:
            self.stats["clinvar_unmapped"] += 1
        return data["rows"]

    def resolve(self, columns, refs):
        self.stats["records"] += 1
        # Preserve the previous explicit-identifier semantics. Do not turn an
        # annotation into a verified allele, nor use rsIDs or genotype fields.
        if refs:
            self.stats["provided_identifiers"] += 1
            return refs
        if len(columns) < 8:
            return self._miss("malformed_row")
        chrom, pos, _, ref, alt = columns[:5]
        if (not re.fullmatch(r"(?:chr)?(?:[0-9]{1,2}|[XYM]|MT)", chrom, re.I)
                or not re.fullmatch("[1-9][0-9]{0,9}", pos)
                or any(len(s) > variants.MAX_EDIT or not re.fullmatch("[acgtACGT]+", s) for s in (ref, alt))):
            return self._miss("unsupported_allele")
        try:
            edit = variants.parse_edit("-".join((chrom, pos, ref, alt)), self.assembly)
            allele = variants.identify(edit, Sequence(edit.contig, online=False, capture=False))
        except ToolInputError:
            return self._miss("invalid_coordinate")
        if allele["status"] != "normalized":
            return self._miss(allele["status"])
        self.stats["normalized"] += 1
        result = []
        if "clinvar" in self.sources:
            rows = copy_context().run(self._clinvar, edit, allele)
            if len(rows) > 1 or any(
                v.get("vrs_id") != allele["vrs_id"] for row in rows for v in row.get("source_rows", [])
            ):
                return self._miss("ambiguous_variation")
            if rows:
                result.append(f"VCV{rows[0]['variation_id']:09d}")
                self.stats["clinvar_links"] += 1
        # A normalized ID with no corresponding notice remains uncovered.
        if "gnomad" in self.sources or not result:
            result.append(allele["vrs_id"])
        return result
