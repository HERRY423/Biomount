"""Resolve VCF alleles against one pinned set of local releases."""

from bisect import bisect_left, bisect_right
from collections import Counter
from contextlib import ExitStack, closing
import hashlib
import json
import re

from . import clinvar_variants, execution, local, variants
from .assemblies import ToolInputError
from .reference import Sequence, chromosome

_BASES = re.compile("[ACGT]+", re.I | re.ASCII)
_COORD = re.compile("[1-9][0-9]{0,9}")
_PROBE_SHA256 = "11573d90144c61665ea323214572e67934730a486d590b017cc403c55a3d2e0c"


def assembly_probes(assembly):
    """One-based reference differences reproduced by scripts/assembly_probes.py."""
    from .local_knowledge import data_file
    table = data_file("assembly-probes.tsv").read_text(encoding="ascii")
    if hashlib.sha256(table.encode("ascii")).hexdigest() != _PROBE_SHA256:
        raise ValueError("assembly probe integrity check failed")
    header, *rows = table.splitlines()
    column = header.split("\t").index(assembly)
    probes = {}
    for row in rows:
        fields = row.split("\t")
        probes.setdefault(fields[0], []).append((int(fields[1]), fields[column]))
    return probes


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


class DeltaAlleles:
    """Resolve review leads from a verified change set without opening a genome or a variant DB."""

    def __init__(self, assembly, leads):
        self.db = leads.db
        self.projection = leads.info.get("allele_projection", False)
        self.assembly = assembly
        self.failures = Counter()
        self.stats = {"assembly": assembly, "mode": "observatory", "records": 0, "provided_identifiers": 0,
                      "alleles": 0, "multiallelic_records": 0, "partial_records": 0, "normalized": 0,
                      "clinvar_links": 0, "literal_links": 0, "no_delta_match": 0, "probe_overlaps": 0,
                      "negative_scope": "ref_unverified_genomewide", "failures": self.failures}
        self.block = None
        self.probes = {}
        self.gaps = {}
        self.row_gap = False

    def select_assembly(self, assembly):
        self.stats["assembly"] = self.assembly = assembly
        self.block = None
        self.probes = assembly_probes(assembly) if assembly else {}
        self.gaps.clear()
        if not assembly:
            return
        for chrom, start, end in self.db.execute(
                "SELECT chrom,start,end FROM gaps WHERE assembly=? ORDER BY chrom,start", (assembly,)):
            starts, ends = self.gaps.setdefault(chrom, ([], []))
            # The prefix maximum handles nested and intersecting intervals.
            starts.append(start)
            ends.append(max(end, ends[-1] if ends else 0))

    def _gap(self, chrom, pos, end):
        starts, ends = self.gaps.get(chrom, ((), ()))
        i = bisect_right(starts, end)
        return i > 0 and ends[i - 1] >= pos

    def _sites(self, chrom, pos, ref):
        from .observatory_sources import _LIMIT
        # A padded REF can extend past the block, with the source placement
        # another window length beyond that. Index by first signed base.
        block = (pos - 1) // 65536
        if (chrom, block) != self.block:
            spans = []
            query = "SELECT id,coord FROM sites WHERE assembly=? AND chrom=? AND pos BETWEEN ? AND ?"
            args = self.assembly, chrom, block * 65536 + 1 - _LIMIT, (block + 1) * 65536 + 2 * _LIMIT
            for rid, data in self.db.execute(query, args):
                site = json.loads(data)
                window = site.get("window")
                start = window["start"] + 1 if window else site["pos_vcf"]
                bases = window["bases"] if window else site["ref_vcf"]
                spans.append((start, bases, "@site/" + str(rid), site))
            self.spans = sorted(spans, key=lambda item: item[0])
            self.starts = [item[0] for item in self.spans]
            self.block = chrom, block
        left = bisect_left(self.starts, pos - _LIMIT + 1)
        right = bisect_left(self.starts, pos + len(ref))
        for i in range(left, right):
            start, bases, key, site = self.spans[i]
            lo, hi = max(pos, start), min(pos + len(ref), start + len(bases))
            if lo < hi:
                yield key, site, ref[lo - pos:hi - pos] == bases[lo - start:hi - start]

    def _coordinate(self, chrom, pos, ref):
        from .observatory_sources import _LIMIT
        from .reference import CONTIGS
        if not self.assembly:
            return None, "assembly_required"
        if not self.probes:
            self.select_assembly(self.assembly)
        if not _COORD.fullmatch(pos) or len(chrom) > 24 or not chrom.isascii():
            return None, "invalid_coordinate"
        try:
            contig = chromosome(self.assembly, chrom)
        except ToolInputError:
            other = "GRCh37" if self.assembly == "GRCh38" else "GRCh38"
            if (other, chrom.upper().removeprefix("CHR")) in CONTIGS:
                raise ValueError("assembly_mismatch_suspected: incompatible primary chromosome accession") from None
            return None, "unknown_contig"
        chrom, pos = contig.chrom, int(pos)
        end = pos + len(ref) - 1
        # A probe observes the REF once per record. An unusable ALT or an
        # oversized edit must never suppress a conflicting assembly signal.
        for locus, base in self.probes.get(chrom, ()):
            if pos <= locus <= end:
                self.stats["probe_overlaps"] += 1
                observed = ref[locus - pos]
                if observed in "ACGT" and observed != base:
                    raise ValueError("assembly_mismatch_suspected: VCF REF conflicts with a reference probe")
        if end > contig.length:
            return None, "invalid_coordinate"
        if len(ref) > _LIMIT or not _BASES.fullmatch(ref):
            return None, "uncovered_requires_fasta"
        sites = []
        for key, site, agrees in self._sites(chrom, pos, ref):
            if not agrees:
                return None, "ref_mismatch"
            sites.append((key, site))
        return (chrom, pos, sites), None

    def _resolve_one(self, coordinate, ref, alt):
        from .observatory_sources import _LIMIT, window_identity
        chrom, pos, sites = coordinate
        if ref == alt:
            return (), "invalid_coordinate"
        if len(alt) > _LIMIT:
            return (), "uncovered_requires_fasta"
        gap = self._gap(chrom, pos, pos + len(ref) - 1)
        reason = _unsupported(alt)
        if reason:
            return (), "uncovered_requires_fasta" if gap else reason
        hits = set()
        literals = []
        snv = len(ref) == len(alt) == 1
        normalized = None
        needs_window = not snv
        for key, site in sites:
            w = site.get("window")
            if not w:
                if len(site["ref_vcf"]) == len(site["alt_vcf"]) == 1:
                    literals.append((key, site))
                else:
                    gap = True
                continue
            # A padded substitution may be anchored at a different POS.
            if snv and (w["vrs_start"], w["vrs_end"]) != (pos - 1, pos):
                continue
            needs_window = True
            if normalized is None:
                normalized = window_identity(site, pos, ref, alt)
        if normalized:
            # A placement anywhere in a repeat needs both terminators. Use
            # the entire justified interval when testing coarse exclusions.
            flank = int(len(ref) != len(alt))
            gap |= self._gap(chrom, normalized["vrs_start"] + 1 - flank, normalized["vrs_end"] + flank)
            hits.update(key for key, site in sites
                        if site.get("window", {}).get("vrs_id") == normalized["vrs_id"])
        elif needs_window:
            gap = True
        # A neighboring signed window may have verified the padding of a
        # substitution whose older observation only supplied a literal SNV.
        if literals and (snv or (normalized and len(ref) == len(alt))):
            start, deleted, inserted = variants._trim(pos - 1, ref, alt)
            hits.update(key for key, site in literals if
                        (site["pos_vcf"], site["ref_vcf"], site["alt_vcf"]) == (start + 1, deleted, inserted))
        self.stats["normalized"] += int(bool(normalized))
        self.stats["literal_links"] += int(bool(hits) and not normalized)
        self.stats["clinvar_links"] += int(bool(hits))
        if gap:
            return hits, "uncovered_requires_fasta"
        # Older observations may lack coordinates. Keep available leads, but
        # never infer a complete negative from a partially projected history.
        if not self.projection:
            return hits, "allele_projection_missing"
        if not hits:
            self.stats["no_delta_match"] += 1
        return hits, None

    def frozen(self, record):
        """Use the same assembly and coverage guards for an explicit project allele."""
        parsed = variants.parse_vcflike(record.key)
        slug = record.key if len(record.key) <= 120 else "sha256-" + hashlib.sha256(record.key.encode()).hexdigest()
        if not parsed or record.path != f"variant/{self.assembly}/{slug}/annotation.json":
            return None
        rows = record.data.get("results") or ()
        if len(rows) > 1:
            return None
        if rows:
            row = rows[0]
            if (row.get("input", record.key) != record.key
                    or any(row.get(k, self.assembly) != self.assembly for k in ("assembly", "reference_assembly"))
                    or any(row.get(k) in ("ref_mismatch", "mismatch")
                           for k in ("ref_check", "annotation_status", "normalization_status"))):
                return None
        chrom, pos, ref, alt = parsed
        return self.resolve([chrom, str(pos), ".", ref, alt, ".", ".", "."], [])

    def resolve(self, columns, refs):
        self.row_gap = False
        self.stats["records"] += 1
        if len(columns) >= 4:
            ref = columns[3].upper()
            coordinate, error = self._coordinate(columns[0], columns[1], ref)
        if len(columns) < 8:
            self.failures["malformed_row"] += 1
            self.row_gap = True
            return []
        self.stats["provided_identifiers"] += int(bool(refs))
        alts = columns[4].upper().split(",")
        self.stats["alleles"] += len(alts)
        self.stats["multiallelic_records"] += int(len(alts) > 1)
        leads = set(refs)
        multiplicity = Counter(alts) if len(alts) > 1 else None
        for alt in alts:
            if error:
                hits, reason = (), error
            elif multiplicity and multiplicity[alt] > 1:
                hits, reason = (), "duplicate_alternate"
            else:
                hits, reason = self._resolve_one(coordinate, ref, alt)
            if reason:
                self.failures[reason] += 1
            self.row_gap |= bool(reason) or not hits
            leads.update(hits)
        if leads and self.row_gap:
            self.stats["partial_records"] += 1
        return sorted(leads)
