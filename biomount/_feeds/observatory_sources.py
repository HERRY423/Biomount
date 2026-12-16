"""Streaming, closed projections of local public reference files for the observatory."""

from contextlib import ExitStack
import csv
from datetime import date
from functools import lru_cache
import gzip
import hashlib
from importlib import resources
import io
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET
import zlib

from . import variants
from .clinvar_variants import STAR_TABLE
from .execution import digest
from .reference import CONTIGS, Sequence

REQUIRED = {
    "mane": {"symbol", "HGNC_ID", "RefSeq_nuc", "Ensembl_nuc", "MANE_status"},
    "hgnc": {"hgnc_id", "symbol", "name", "status"},
    "retractions": {"Record ID", "OriginalPaperDOI", "OriginalPaperPubMedID", "RetractionNature", "RetractionDate"},
}
CATEGORIES = {
    "Benign", "Likely benign", "Benign/Likely benign", "Uncertain significance", "Likely pathogenic",
    "Pathogenic", "Pathogenic/Likely pathogenic", "Conflicting classifications of pathogenicity",
    "Conflicting interpretations of pathogenicity", "Pathogenic, low penetrance", "Likely pathogenic, low penetrance",
    "Established risk allele", "Likely risk allele", "Uncertain risk allele", "drug response", "association",
    "risk factor", "protective", "affects", "other", "not provided", "no classification for the single variant",
    "no interpretation for the single variant",
}
EVENTS = {s.casefold(): s for s in ("Retraction", "Correction", "Expression of Concern", "Reinstatement")}
MANE_STATUS = {"MANE Select", "MANE Plus Clinical"}
HGNC_STATUS = {"Approved", "Entry Withdrawn", "Symbol Withdrawn"}
AGGREGATES = {"GermlineClassification", "OncogenicityClassification", "SomaticClinicalImpact", "NoClassification"}
BODY_TYPES = {"ClassifiedRecord": "classified", "InterpretedRecord": "interpreted", "IncludedRecord": "included"}
HASH = re.compile(r"sha256:[a-f0-9]{64}")
HGNC = re.compile(r"HGNC:[1-9][0-9]{0,11}")
SYMBOL = re.compile(r"[A-Za-z0-9][A-Za-z0-9._@-]{0,79}")
REFSEQ = re.compile(r"N[MR]_[0-9]{1,15}(?:\.[1-9][0-9]{0,7})?")
ENSEMBL = re.compile(r"ENST[0-9]{1,15}(?:\.[1-9][0-9]{0,7})?(?:_PAR_Y)?")
ENSEMBL_GENE = re.compile(r"ENSG[0-9]{1,15}(?:\.[1-9][0-9]{0,7})?")
# The older SICI form contains an AID segment in angle brackets. Preserve
# the full identifier without opening the field to arbitrary markup.
DOI = re.compile(r"10\.[0-9]{4,9}/(?:[-._;()/:a-z0-9+]{1,144}"
                 r"<[0-9a-z.-]{1,24}::aid-[-a-z0-9.]{1,40}>[a-z0-9.;)-]{1,24}|[-._;()/:a-z0-9+]{1,240})")
NUMBER = re.compile(r"[1-9][0-9]{0,11}")


@lru_cache(maxsize=1)
def _stars():
    with (resources.files("biomount") / "data" / STAR_TABLE).open(encoding="utf-8") as stream:
        return {r["review_status"]: int(r["stars"]) for r in csv.DictReader(stream, delimiter="\t")}


def _fact(value, allowed):
    """Retain changes in unfamiliar provider labels without copying arbitrary text."""
    if value is None or _matches(value, allowed):
        return value
    return "sha256:" + hashlib.sha256(value.encode()).hexdigest()


def _matches(value, allowed):
    if not isinstance(value, str):
        return False
    return bool(allowed.fullmatch(value)) if isinstance(allowed, re.Pattern) else value in allowed


def _date(value):
    if not value:
        return None
    # Retraction Watch uses US month/day/year, sometimes followed by the time.
    short = value.split(" ", 1)[0]
    try:
        if re.fullmatch(r"[0-9]{1,2}/[0-9]{1,2}/[0-9]{4}", short):
            m, d, y = map(int, short.split("/"))
            return date(y, m, d).isoformat()
        return date.fromisoformat(short).isoformat()
    except ValueError:
        return _fact(value, ())


def _identifier(value, pattern):
    if not value or value.lower() in ("0", "-", "na", "n/a", "unavailable"):
        return None
    if pattern is DOI:
        value = re.sub(r"^https?://(?:dx\.)?doi\.org/", "", value.lower())
    return _fact(value, pattern)


def _project(source, row):
    if source == "mane":
        status = row["MANE_status"].replace("_", " ")
        if not status or not row["Ensembl_nuc"]:
            raise ValueError("missing MANE transcript or status")
        return row["RefSeq_nuc"].partition(".")[0], {
            "hgnc_id": _identifier(row["HGNC_ID"], HGNC),
            "symbol": row["symbol"],
            "refseq_nuc": row["RefSeq_nuc"],
            "ensembl_nuc": row["Ensembl_nuc"],
            "mane_status": _fact(status, MANE_STATUS),
        }
    if source == "hgnc":
        if not row["status"]:
            raise ValueError("missing HGNC status")
        return row["hgnc_id"], {
            "symbol": row["symbol"],
            "status": _fact(row["status"], HGNC_STATUS),
            "ensembl_gene_id": _identifier(row.get("ensembl_gene_id"), ENSEMBL_GENE),
        }
    if not row["RetractionNature"]:
        raise ValueError("missing Retraction Watch event type")
    event = row["RetractionNature"]
    return row["Record ID"], {
        "nature": EVENTS.get(event.casefold()) or _fact(event, ()),
        "original_doi": _identifier(row["OriginalPaperDOI"], DOI),
        "original_pmid": _identifier(row["OriginalPaperPubMedID"], NUMBER),
        "notice_doi": _identifier(row.get("RetractionDOI"), DOI),
        "notice_pmid": _identifier(row.get("RetractionPubMedID"), NUMBER),
        "original_date": _date(row.get("OriginalPaperDate")),
        "notice_date": _date(row["RetractionDate"]),
    }


def _table(source, stream):
    with io.TextIOWrapper(stream, encoding="utf-8-sig", newline="") as text:
        reader = csv.reader(text, delimiter="," if source == "retractions" else "\t", strict=True)
        header = [v.strip() for v in next(reader, [])]
        if header:
            header[0] = header[0].removeprefix("#")
        # The Crossref export currently ends in "Notes," with a blank final cell.
        padding = source == "retractions" and header[-1:] == [""]
        if padding:
            header.pop()
        if not REQUIRED[source] <= set(header) or len(set(header)) != len(header) or "" in header:
            raise ValueError(f"missing or duplicate {source} columns")
        for cells in reader:
            if padding and len(cells) == len(header) + 1 and cells[-1] == "":
                cells.pop()
            if len(cells) != len(header):
                raise ValueError(f"wrong {source} field count on line {reader.line_num}")
            yield _project(source, {k: v.strip() for k, v in zip(header, cells)})


def _text(node, name):
    values = node.findall(name)
    if not values:
        return None
    if len(values) > 1 or len(values[0]):
        raise ValueError(f"invalid ClinVar {name}")
    return (values[0].text or "").strip() or None


def _classification(body):
    groups = body.findall("Classifications")
    legacy = body.findall("Interpretations")
    if len(groups) + len(legacy) != 1:
        raise ValueError("expected one ClinVar aggregate classification set")
    if legacy:
        values = legacy[0].findall("Interpretation")
        clinical = [x for x in values if x.get("Type", "Clinical significance") == "Clinical significance"]
        other = [(x.get("Type"), _text(x, "Description")) for x in values if x not in clinical]
        if len(clinical) > 1:
            raise ValueError("ambiguous legacy ClinVar interpretations")
        review = _text(body, "ReviewStatus")
        if not review and clinical:
            review = _text(clinical[0], "ReviewStatus")
        if not values or not review:
            raise ValueError("missing legacy ClinVar interpretation or review status")
        return _text(clinical[0], "Description") if clinical else None, review, other
    found = {}
    for item in groups[0]:
        status = _text(item, "ReviewStatus")
        if not status or item.tag in found or item.tag not in AGGREGATES:
            raise ValueError("missing or ambiguous ClinVar review status")
        found[item.tag] = (_text(item, "Description"), status)
    # VCV 2.6 requires Classifications, but each of its four children is optional.
    if not found and not any(body.find(tag) is not None for tag in ("SimpleAllele", "Haplotype", "Genotype")):
        raise ValueError("empty ClinVar aggregate record")
    description, review = found.pop("GermlineClassification", (None, None))
    return description, review, found


def _submitters(node):
    value = node.get("NumberOfSubmitters") if node is not None else None
    if value is not None and not re.fullmatch(r"[0-9]{1,12}", value):
        raise ValueError("invalid ClinVar submitter count")
    return int(value) if value is not None else None


# Coordinates are only exact literal candidates until the publisher attaches a
# RefGet-verified sequence. Never infer the build from a position or an SCV.
_LIMIT = 2_000
_DNA = re.compile(rf"[ACGT]{{1,{_LIMIT}}}")
_SPDI = re.compile(r"NC_[0-9]{6}\.[0-9]{1,3}:[0-9]{1,9}:(?:[ACGT]{0,2000}|[0-9]{1,9}):[ACGT]{0,2000}")
_HGVS = re.compile(r"(?:NC_[0-9]{6}\.[0-9]{1,3}:[gm]|N[MR]_[0-9]{1,12}\.[0-9]{1,4}:[cn])\."
                   r"[-*]?[0-9]{1,9}(?:[+-][0-9]{1,9})?(?:_[-*]?[0-9]{1,9}(?:[+-][0-9]{1,9})?)?"
                   r"(?:[ACGT]>[ACGT]|(?:delins|del|ins|dup|inv)[ACGT]{0,2000})")
_ALLELE = {"allele_id", "coordinates", "requires_full_fasta", "canonical_spdi", "hgvs"}
_COORDINATE = {"assembly", "chrom", "pos_vcf", "ref_vcf", "alt_vcf"}
_INTERVAL = {"assembly", "chrom", "start", "end"}
_TUMOR = {
    "SomaticClinicalImpact": ("somatic_clinical_impact", {
        "no classification for the single variant",
        "Tier I - Strong", "Tier II - Potential", "Tier III - Unknown", "Tier III - Uncertain",
        "Tier IV - Benign/Likely benign", "Tier IV - Benign or Likely Benign", "not provided",
    }),
    "OncogenicityClassification": ("oncogenicity_classification", {
        "no classification for the single variant",
        "Oncogenic", "Likely oncogenic", "Oncogenic/Likely oncogenic",
        "Uncertain significance", "Likely benign", "Benign",
        "Conflicting classifications of oncogenicity", "not provided",
    }),
}


def _primary(item):
    assembly, chrom = item.get("assembly"), item.get("chrom")
    if isinstance(assembly, str) and isinstance(chrom, str):
        c = CONTIGS.get((assembly, chrom))
        if c and c.chrom == chrom:
            return c


def _literal(contig, pos, ref, alt):
    return (type(pos) is int and pos > 0 and _matches(ref, _DNA) and _matches(alt, _DNA)
            and pos + len(ref) - 1 <= contig.length and ref != alt)


def _placement(loc, contig):
    """Return a bounded literal or a conservative one-based closed interval."""
    site = {"assembly": contig.assembly, "chrom": contig.chrom}
    bounds, malformed = {}, False
    uncertain = ("outerStart", "outerStop", "innerStart", "innerStop")
    for name in (*uncertain, "start", "stop", "positionVCF", "display_start", "display_stop"):
        raw = loc.get(name, "")
        if NUMBER.fullmatch(raw) and int(raw) <= contig.length:
            bounds[name] = int(raw)
        elif name in loc.attrib:
            malformed = True
    if not bounds:
        return None
    pos = bounds.get("positionVCF")
    ref, alt = loc.get("referenceAlleleVCF"), loc.get("alternateAlleleVCF")
    lo, hi = min(bounds.values()), max(bounds.values())
    length = loc.get("variantLength", "0")
    size = int(length) if re.fullmatch("[0-9]{1,12}", length) else None
    reversed_span = bounds.get("start", lo) > bounds.get("stop", hi) + 1
    # A short VCF anchor cannot override imprecise boundaries or an oversized SV.
    if (not malformed and not reversed_span and _literal(contig, pos, ref, alt)
            and not any(k in bounds for k in uncertain) and size is not None and size <= _LIMIT and hi - lo < _LIMIT):
        return dict(site, pos_vcf=pos, ref_vcf=ref, alt_vcf=alt)
    if pos and ref:
        hi = max(hi, pos + len(ref) - 1)
    if size and size > _LIMIT:
        hi = max(hi, bounds.get("start", lo) + size - 1)
    if contig.chrom == "MT" and (reversed_span or hi > contig.length):
        # A single linear interval between the endpoints would omit the origin.
        lo, hi = 1, contig.length
    return dict(site, start=lo, end=min(hi, contig.length))


def _allele(body, identifier):
    alleles = body.findall("SimpleAllele")
    if not alleles:
        return {}
    if len(alleles) != 1 or any(body.find(tag) is not None for tag in ("Haplotype", "Genotype")):
        raise ValueError("ambiguous ClinVar allele")
    allele, = alleles
    if allele.get("VariationID", identifier) != identifier:
        raise ValueError("ClinVar allele belongs to another VariationID")
    number = allele.get("AlleleID")
    if not number or not allele.get("VariationID"):
        return {}  # No defensible binding. Preserve the VCV summary only.
    if not NUMBER.fullmatch(number):
        raise ValueError("invalid ClinVar AlleleID")
    coordinates, gaps = [], []
    for loc in allele.iterfind("Location/SequenceLocation"):
        site = {"assembly": loc.get("Assembly"), "chrom": loc.get("Chr")}
        contig = _primary(site)
        if not contig or loc.get("Accession", contig.accession) != contig.accession:
            continue  # including alternate scaffolds on the same assembly
        placement = _placement(loc, contig)
        if placement:
            (coordinates if "pos_vcf" in placement else gaps).append(placement)
    spdi = _text(allele, "CanonicalSPDI")
    primary = {_primary(site).accession for site in (*coordinates, *gaps)}
    names = set()
    for expression in allele.iterfind("HGVSlist/HGVS/NucleotideExpression"):
        value = _text(expression, "Expression")
        mane = expression.get("MANESelect") == "true" or expression.get("MANEPlusClinical") == "true"
        if _matches(value, _HGVS) and (value.partition(":")[0] in primary or mane):
            names.add(value)
    return {"allele_id": int(number), "coordinates": coordinates, "requires_full_fasta": gaps,
            "canonical_spdi": spdi if _matches(spdi, _SPDI) and spdi.partition(":")[0] in primary else None,
            "hgvs": sorted(names)}


class _Window:
    """Allow variants.identify to read only the signed bases, including both repeat terminators."""

    def __init__(self, contig, window):
        self.contig = contig
        self.start, self.bases = window["start"], window["bases"]

    def read(self, start, end):
        lo, hi = start - self.start, end - self.start
        if not 0 <= lo <= hi <= len(self.bases):
            raise variants.UncertainReference("normalization left the signed window")
        return self.bases[lo:hi]


def _identify(sequence, pos, ref, alt):
    edit = variants.Edit(sequence.contig, pos - 1, ref, alt)
    result = variants.identify(edit, sequence)
    if result["status"] == "normalized":
        loc = result["vrs"]["location"]
        # Repeat expansion can push the alternate allele past the cap while
        # both the original literal and the reference span still fit.
        if loc["end"] - loc["start"] + len(alt) - len(ref) > _LIMIT:
            return None
        return {"vrs_id": result["vrs_id"], "vrs_start": loc["start"], "vrs_end": loc["end"]}


def _bounded_window(window, contig):
    return (isinstance(window, dict) and type(window.get("start")) is int
            and _matches(window.get("bases"), _DNA)
            and 0 <= window["start"] <= contig.length - len(window["bases"]))


def window_identity(coordinate, pos, ref, alt):
    """Return VRS identity and span only when the verified window encloses the entire edit."""
    contig, window = _primary(coordinate), coordinate.get("window")
    if not (contig and _literal(contig, pos, ref, alt) and _bounded_window(window, contig)):
        return None
    normalized = _identify(_Window(contig, window), pos, ref, alt)
    if normalized and window["start"] < normalized["vrs_start"] and (
            normalized["vrs_end"] < window["start"] + len(window["bases"])):
        return normalized


def window_vrs(coordinate, pos, ref, alt):
    """Normalize a one-based VCF allele inside an already verified observation. None means uncovered."""
    identity = window_identity(coordinate, pos, ref, alt)
    return identity and identity["vrs_id"]


def _valid_window(coord, contig):
    w = coord["window"]
    if not (_bounded_window(w, contig) and set(w) == {"start", "bases", "vrs_id", "vrs_start", "vrs_end"}
            and type(w["vrs_start"]) is int and type(w["vrs_end"]) is int
            and w["start"] < w["vrs_start"] <= w["vrs_end"] < w["start"] + len(w["bases"])):
        return False
    result = _identify(_Window(contig, w), coord["pos_vcf"], coord["ref_vcf"], coord["alt_vcf"])
    return result is not None and all(w[k] == v for k, v in result.items())


def _valid_allele(fields):
    number, names, spdi = fields["allele_id"], fields["hgvs"], fields["canonical_spdi"]
    if not (type(number) is int and 0 < number < 10**12 and isinstance(names, list)
            and all(_matches(x, _HGVS) for x in names) and names == sorted(set(names))
            and (spdi is None or _matches(spdi, _SPDI))):
        return False
    for field in ("coordinates", "requires_full_fasta"):
        if not isinstance(fields[field], list):
            return False
        for item in fields[field]:
            c = _primary(item) if isinstance(item, dict) else None
            if not c:
                return False
            if field == "coordinates":
                if not (set(item) in (_COORDINATE, _COORDINATE | {"window"})
                        and _literal(c, item["pos_vcf"], item["ref_vcf"], item["alt_vcf"])
                        and ("window" not in item or _valid_window(item, c))):
                    return False
            elif not (set(item) == _INTERVAL and type(item["start"]) is int and
                      type(item["end"]) is int and 1 <= item["start"] <= item["end"] <= c.length):
                return False
    primary = {_primary(site).accession for site in (*fields["coordinates"], *fields["requires_full_fasta"])}
    return all(x.partition(":")[0] in primary for x in (spdi, *names) if x and x.startswith("NC_"))


def _unresolved_span(seq, lo, hi, ref, alt):
    """Bound both sides of a failed indel, even when expansion stopped on the first side."""
    start, deleted, inserted = variants._trim(lo, ref, alt)
    if deleted and inserted:
        return lo, hi
    end, seed = start + len(deleted), deleted or inserted
    length = seq.contig.length

    def reach(bases, motif):
        # Keep the first nonmatching or uncertain base inside the exclusion.
        for i, base in enumerate(bases):
            if base != motif[i % len(motif)]:
                return i + 1
        # No terminator within the normalization budget. We cannot exclude
        # any of the remaining positions in this direction.
        return None

    left = reach(seq.read(max(0, start - variants.MAX_EDIT), start)[::-1], seed[::-1])
    right = reach(seq.read(end, min(length, end + variants.MAX_EDIT)), seed)
    if seq.contig.chrom == "MT" and (left is None or right is None):
        return 0, length
    return (0 if left is None else min(lo, start - left),
            length if right is None else max(hi, end + right))


def _attach(fields, sequences):
    kept, gaps = [], fields["requires_full_fasta"]
    for coord in fields["coordinates"]:
        # A checkpoint must never supply a ready-made window, even when the
        # local publisher lacks this chromosome and keeps a literal.
        if not isinstance(coord, dict) or set(coord) != _COORDINATE:
            raise ValueError("expected a raw ClinVar coordinate")
        c = _primary(coord)
        pos, ref, alt = coord["pos_vcf"], coord["ref_vcf"], coord["alt_vcf"]
        if not c or not _literal(c, pos, ref, alt):
            raise ValueError("invalid ClinVar coordinate")
        seq = sequences(c)
        lo, hi = pos - 1, pos - 1 + len(ref)
        if seq._stream is None:
            # Sequence.pinned may fall back to tiny demo windows. They are
            # not complete, RefGet-verified chromosomes. Keep literals only.
            kept.append(coord)
            if len(ref) == len(alt) == 1:
                continue
        else:
            normalized = _identify(seq, pos, ref, alt)
            if normalized:
                lo, hi = min(lo, normalized["vrs_start"] - 1), max(hi, normalized["vrs_end"] + 1)
                if 0 <= lo < hi <= c.length and hi - lo <= _LIMIT:
                    bases = seq.read(lo, hi)
                    if _matches(bases, _DNA):
                        kept.append(dict(coord, window=dict(normalized, start=lo, bases=bases)))
                        continue
            elif len(ref) != len(alt):
                lo, hi = _unresolved_span(seq, lo, hi, ref, alt)
        gaps.append(dict(assembly=c.assembly, chrom=c.chrom, start=max(1, lo + 1), end=min(c.length, hi)))
    fields["coordinates"] = kept


def with_reference_windows(rows):
    """Enrich changed ClinVar records only, with one verified local handle per chromosome."""
    from .local import selected

    with ExitStack() as stack:
        handles = {}

        def sequences(contig):
            if contig not in handles:
                dataset = selected("reference:" + contig.assembly, local_only=True)
                handles[contig] = stack.enter_context(Sequence.pinned(contig, dataset))
            return handles[contig]

        for row in rows:
            if row["source"] == "clinvar":
                row = row.copy()
                for side in ("before", "after"):
                    if row[side] is not None:
                        fields = json.loads(row[side])
                        if fields.get("coordinates"):
                            _attach(fields, sequences)
                            row[side] = json.dumps(fields, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
            yield row
        if handles and all(seq._stream is None for seq in handles.values()):
            raise ValueError("--reference-windows requires a matching local RefGet chromosome")


def _tumor_reviews():
    return _stars().keys() | {"criteria provided, multiple submitters"}


def _archive(node, legacy_clinvar):
    identifier, version = node.get("VariationID", ""), node.get("Version", "")
    if not NUMBER.fullmatch(identifier) or not NUMBER.fullmatch(version):
        raise ValueError("invalid ClinVar VariationID or Version")
    key = node.get("Accession")
    bodies = [child for child in node if child.tag in BODY_TYPES]
    if len(bodies) != 1 or node.get("RecordType") not in (None, BODY_TYPES[bodies[0].tag]):
        raise ValueError("missing or inconsistent ClinVar aggregate record")
    description, review, other = _classification(bodies[0])
    review = review.casefold() if review else None
    if node.find("RecordStatus") is None:
        raise ValueError("missing ClinVar RecordStatus")
    extra = {} if legacy_clinvar else _allele(bodies[0], identifier)
    if not legacy_clinvar and isinstance(other, dict):
        for tag, (name, allowed) in _TUMOR.items():
            if tag in other:
                label, status = other[tag]
                extra[name] = _fact(label, allowed)
                extra[name + "_review_status"] = _fact(status.casefold(), _tumor_reviews())
    return key, {
        **extra,
        "variation_id": int(identifier),
        "version": int(version),
        "vcv": f"{key}.{version}",
        "record_status": _text(node, "RecordStatus") or "current",
        "record_type": BODY_TYPES[bodies[0].tag],
        "classification": _fact(description, CATEGORIES),
        "review_status": _fact(review, _stars()),
        "review_stars": _stars().get(review),
        "vcv_submitters": _submitters(node),
        "germline_submitters": _submitters(bodies[0].find("Classifications/GermlineClassification")),
        "other_classifications_sha256": digest(other) if other else None,
    }


def _xml(stream, legacy_clinvar):
    depth = 0
    for event, elem in ET.iterparse(stream, events=("start", "end")):
        if event == "start":
            elem.tag = elem.tag.rsplit("}", 1)[-1]
            depth += 1
            if depth == 1:
                root = elem
                if root.tag not in ("ClinVarVariationRelease", "ClinVarVCVRelease", "ClinVarResult-Set", "VariationArchive"):
                    raise ValueError("expected a ClinVar VCV XML release")
                level = 1 if root.tag == "VariationArchive" else 2
            if (depth == level) != (elem.tag == "VariationArchive"):
                raise ValueError("unexpected ClinVar release element")
        else:
            if depth == level:
                yield _archive(elem, legacy_clinvar)
                root.clear()
            elif elem.tag in ("ClinicalAssertion", "ClinicalAssertionList", "RCVList", "Haplotype", "Genotype") or (
                    elem.tag == "SimpleAllele" and depth != level + 2):
                # Never use an SCV, RCV or component allele to fill a missing VCV summary.
                elem.clear()
            depth -= 1


LABELS = {
    "mane": {"hgnc_id": HGNC, "mane_status": MANE_STATUS},
    "hgnc": {"status": HGNC_STATUS, "ensembl_gene_id": ENSEMBL_GENE},
    "retractions": {"nature": EVENTS.values(), "original_doi": DOI, "notice_doi": DOI, "original_pmid": NUMBER, "notice_pmid": NUMBER},
    "clinvar": {"classification": CATEGORIES},
}
EXACT = {
    "mane": {"symbol": SYMBOL, "refseq_nuc": REFSEQ, "ensembl_nuc": ENSEMBL},
    "hgnc": {"symbol": SYMBOL},
    "retractions": {},
    "clinvar": {"record_status": {"current", "previous", "deleted", "replaced"}, "record_type": set(BODY_TYPES.values())},
}
ADDITIONAL = {
    "mane": set(), "hgnc": set(), "retractions": {"original_date", "notice_date"},
    "clinvar": {"variation_id", "version", "vcv", "review_status", "review_stars",
                "vcv_submitters", "germline_submitters", "other_classifications_sha256"},
}


def validate_record(source, key, fields):
    """Check the exact public projection again when reading stored records."""
    if not isinstance(source, str) or source not in EXACT or not isinstance(fields, dict) or not isinstance(key, str):
        raise ValueError("invalid observatory record")
    expected = EXACT[source].keys() | LABELS[source].keys() | ADDITIONAL[source]
    if source == "clinvar":
        if "allele_id" in fields:
            expected |= _ALLELE
        for name, _ in _TUMOR.values():
            if name in fields:
                expected.update((name, name + "_review_status"))
    if set(fields) != expected:
        raise ValueError(f"invalid {source} projection columns")
    for k, rule in EXACT[source].items():
        if not _matches(fields[k], rule):
            raise ValueError(f"invalid {source} {k}")
    for k, rule in LABELS[source].items():
        value = fields[k]
        if value is None and k not in ("nature", "status", "mane_status"):
            continue
        if not (_matches(value, rule) or _matches(value, HASH)):
            raise ValueError(f"invalid {source} {k}")
    if source == "clinvar":
        if "allele_id" in fields and not _valid_allele(fields):
            raise ValueError("invalid ClinVar allele projection")
        for name, allowed in _TUMOR.values():
            if name in fields:
                value, status = fields[name], fields[name + "_review_status"]
                if not (fields["other_classifications_sha256"]
                        and (value is None or _matches(value, allowed) or _matches(value, HASH))
                        and (_matches(status, _tumor_reviews()) or _matches(status, HASH))):
                    raise ValueError("invalid ClinVar somatic projection")
        vid, version = fields["variation_id"], fields["version"]
        review, stars = fields["review_status"], fields["review_stars"]
        other = fields["other_classifications_sha256"]
        valid = (
            type(vid) is int and 0 < vid < 10**12 and key == f"VCV{vid:09d}"
            and type(version) is int and 0 < version < 10**12 and fields["vcv"] == f"{key}.{version}"
            and all(n is None or type(n) is int and 0 <= n < 10**12
                    for n in (fields["vcv_submitters"], fields["germline_submitters"]))
            and (review is not None or (fields["classification"] is None and fields["germline_submitters"] is None))
            and (review is None or _matches(review, _stars()) or _matches(review, HASH))
            and (stars is None or type(stars) is int) and stars == _stars().get(review)
            and (other is None or _matches(other, re.compile(r"[a-f0-9]{64}")))
        )
    elif source == "mane":
        valid = key == fields["refseq_nuc"].partition(".")[0]
    elif source == "hgnc":
        valid = HGNC.fullmatch(key)
    else:
        valid = NUMBER.fullmatch(key) and all(
            v is None or isinstance(v, str) and (_matches(v, HASH) or _date(v) == v)
            for v in (fields["original_date"], fields["notice_date"])
        )
    if not valid:
        raise ValueError(f"inconsistent {source} key or fields")


def iter_records(source: str, path: Path, *, legacy_clinvar=False):
    """Read to EOF before publishing. A trailing parse or gzip error invalidates the whole input."""
    if not isinstance(source, str) or source not in EXACT:
        raise ValueError("unknown observatory source")
    with Path(path).open("rb") as raw:
        yield from _iter_stream(source, raw, legacy_clinvar)


def _iter_stream(source, raw, legacy_clinvar=False):
    count = 0
    try:
        with gzip.GzipFile(fileobj=raw) if raw.peek(2)[:2] == b"\x1f\x8b" else raw as stream:
            rows = _xml(stream, legacy_clinvar) if source == "clinvar" else _table(source, stream)
            for key, fields in rows:
                validate_record(source, key, fields)
                count += 1
                yield key, fields
    except (ET.ParseError, csv.Error, EOFError, gzip.BadGzipFile, zlib.error) as exc:
        raise ValueError(f"invalid or truncated {source} input") from exc
    if not count:
        raise ValueError(f"empty {source} input")
