"""Contextual SPDI and GA4GH VRS 2.0 Alleles on one explicit reference sequence."""

import hashlib
import json
import re
from dataclasses import dataclass
from math import isqrt

from .assemblies import ToolInputError
from .fetch import LocalMiss, UpstreamError
from .reference import Contig, Sequence, chromosome, truncated

VCFLIKE = re.compile(r"^(?:chr)?([0-9]{1,2}|X|Y|MT|M)[-:_\s]+(\d+)[-:_\s]+([ACGTN]+)[-:_\s>/]+([ACGTN]+)$", re.I)
SPDI = re.compile(r"^(NC_\d+\.\d+):(\d+):([ACGTN]*|\d+):([ACGTN]*)$", re.I)
MAX_EDIT = 10000


def parse_vcflike(value):
    match = VCFLIKE.fullmatch(value.strip())
    if match:
        chrom, pos, ref, alt = match.groups()
        return ("MT" if chrom.upper() == "M" else chrom.upper()), int(pos), ref.upper(), alt.upper()
    return None


@dataclass(frozen=True)
class Edit:
    contig: Contig
    start: int
    deleted: object
    inserted: str

    @property
    def end(self):
        return self.start + (self.deleted if isinstance(self.deleted, int) else len(self.deleted))


def parse_edit(value, assembly):
    spdi = SPDI.fullmatch(value.strip())
    if spdi:
        name, position, deleted, inserted = spdi.groups()
        start = int(position)
        deleted = int(deleted) if deleted.isdigit() else deleted.upper()
    else:
        vcf = parse_vcflike(value)
        if not vcf:
            raise ToolInputError("expected chrom-pos-ref-alt or versioned genomic SPDI")
        name, position, deleted, inserted = vcf
        start = position - 1
    edit = Edit(chromosome(assembly, name), start, deleted, inserted.upper())
    if start < 0 or edit.end > edit.contig.length:
        raise ToolInputError("allele outside the selected reference")
    if max(edit.end-start, len(edit.inserted)) > MAX_EDIT:
        raise ToolInputError(f"small-allele limit is {MAX_EDIT} bases")
    return edit


def _trim(start, ref, alt):
    n = min(len(ref), len(alt))
    suffix = 0
    while suffix < n and ref[-1-suffix] == alt[-1-suffix]:
        suffix += 1
    if suffix:
        ref, alt = ref[:-suffix], alt[:-suffix]
    prefix = 0
    while prefix < min(len(ref), len(alt)) and ref[prefix] == alt[prefix]:
        prefix += 1
    return start + prefix, ref[prefix:], alt[prefix:]


def footprint(spdi, contig):
    """Reference bases at all justified placements, including both indel flanks."""
    _, offset, ref, alt = spdi.split(":")
    start = int(offset)
    flank = int(len(ref) != len(alt))
    return max(0, start - flank), min(contig.length, start + len(ref) + flank)


def _object_digest(value):
    encoded = json.dumps(value, sort_keys=True, separators=(",", ":")).encode("ascii")
    return truncated(hashlib.sha512(encoded))


def _vrs(c, start, end, state):
    location = {"type": "SequenceLocation", "start": start, "end": end,
                "sequenceReference": {"type": "SequenceReference", "refgetAccession": c.refget}}
    loc_digest = _object_digest(location)
    allele_id = "ga4gh:VA." + _object_digest({"type": "Allele", "location": loc_digest, "state": state})
    return {"type": "Allele", "id": allele_id, "location": {**location, "id": "ga4gh:SL." + loc_digest},
            "state": state}


class UncertainReference(ValueError):
    pass


def _base(sequence, position):
    b = sequence.read(position, position+1)
    if b not in ("A", "C", "G", "T"):
        raise UncertainReference("ambiguous reference base")
    return b


def _expand(sequence, start, ref, alt):
    seed = ref or alt
    end = start + len(ref)
    left, right = start, end
    while left and _base(sequence, left-1) == seed[(left-start-1) % len(seed)]:
        left -= 1
        if start-left > MAX_EDIT:
            raise UncertainReference("repeat extends beyond the normalization budget")
    while right < sequence.contig.length and _base(sequence, right) == seed[(right-end) % len(seed)]:
        right += 1
        if right-end > MAX_EDIT:
            raise UncertainReference("repeat extends beyond the normalization budget")
    if sequence.contig.chrom == "MT" and (left == 0 or right == sequence.contig.length):
        raise UncertainReference("indel touches the circular reference origin")
    if start-left + right-end + max(len(ref), len(alt)) > MAX_EDIT:
        raise UncertainReference("fully justified allele exceeds the small-allele limit")
    # Both sides were just inspected. Read them from their individual cached spans.
    before = "".join(_base(sequence, i) for i in range(left, start))
    after = "".join(_base(sequence, i) for i in range(end, right))
    return left, before+ref+after, before+alt+after


def _state(ref, alt, seed_length, deletion):
    unit = seed_length if deletion else None
    if seed_length and not deletion and ref:
        factors = {f for i in range(1, isqrt(seed_length)+1) if seed_length % i == 0 for f in (i, seed_length//i)}
        extra = alt[len(ref):]
        for d in sorted(factors, reverse=True):
            if d <= len(ref) and all(v == ref[-d+i%d] for i, v in enumerate(extra)):
                unit = d
                break
    if unit:
        return {"type": "ReferenceLengthExpression", "length": len(alt), "repeatSubunitLength": unit}
    return {"type": "LiteralSequenceExpression", "sequence": alt}


def normalize(edit, sequence):
    ref = sequence.read(edit.start, edit.end)
    if "N" in edit.inserted or not re.fullmatch("[ACGT]*", ref) or (isinstance(edit.deleted, str) and "N" in edit.deleted):
        return {"status": "ambiguous_sequence"}
    if isinstance(edit.deleted, str) and ref != edit.deleted:
        return {"status": "ref_mismatch"}
    if ref == edit.inserted:
        return {"status": "no_change"}
    start, ref, alt = _trim(edit.start, ref, edit.inserted)
    deletion, seed_length = not alt, 0
    if not ref or not alt:
        seed_length = len(ref or alt)
        start, ref, alt = _expand(sequence, start, ref, alt)
    vrs = _vrs(edit.contig, start, start+len(ref), _state(ref, alt, seed_length, deletion))
    return {"status": "normalized", "spdi": f"{edit.contig.accession}:{start}:{ref}:{alt}",
            "vrs_id": vrs["id"], "vrs_version": "2.0", "vrs": vrs}


def identify(edit, sequence=None):
    try:
        return normalize(edit, sequence or Sequence(edit.contig, online=True))
    except LocalMiss:
        return {"status": "local_miss"}
    except (UpstreamError, UncertainReference):
        return {"status": "reference_unavailable"}


def as_vcf(edit, sequence):
    ref = sequence.read(edit.start, edit.end) if isinstance(edit.deleted, int) else edit.deleted
    start, alt = edit.start, edit.inserted
    if not ref or not alt:
        if start:
            anchor = _base(sequence, start-1)
            start, ref, alt = start-1, anchor+ref, anchor+alt
        else:
            anchor = _base(sequence, edit.end)
            ref, alt = ref+anchor, alt+anchor
    return edit.contig.chrom, start+1, ref, alt


def representative(result, sequence):
    spdi = result["spdi"]
    _, pos, ref, alt = spdi.split(":")
    start, ref, alt = _trim(int(pos), ref, alt)
    try:
        fields = as_vcf(Edit(sequence.contig, start, ref, alt), sequence)
        return "-".join(map(str, fields))
    except (LocalMiss, UncertainReference, ToolInputError):
        return spdi
