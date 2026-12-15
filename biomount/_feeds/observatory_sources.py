"""Streaming, closed projections of local public reference files for the observatory."""

import csv
from datetime import date
from functools import lru_cache
import gzip
import hashlib
from importlib import resources
import io
from pathlib import Path
import re
import xml.etree.ElementTree as ET
import zlib

from .clinvar_variants import STAR_TABLE
from .execution import digest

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


def _archive(node):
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
    return key, {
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


def _xml(stream):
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
                yield _archive(elem)
                root.clear()
            elif elem.tag in ("ClinicalAssertion", "ClinicalAssertionList", "SimpleAllele", "Haplotype", "Genotype"):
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
    if set(fields) != EXACT[source].keys() | LABELS[source].keys() | ADDITIONAL[source]:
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


def iter_records(source: str, path: Path):
    """Read to EOF before publishing. A trailing parse or gzip error invalidates the whole input."""
    if not isinstance(source, str) or source not in EXACT:
        raise ValueError("unknown observatory source")
    count = 0
    try:
        with Path(path).open("rb") as raw:
            with gzip.GzipFile(fileobj=raw) if raw.peek(2)[:2] == b"\x1f\x8b" else raw as stream:
                rows = _xml(stream) if source == "clinvar" else _table(source, stream)
                for key, fields in rows:
                    validate_record(source, key, fields)
                    count += 1
                    yield key, fields
    except (ET.ParseError, csv.Error, EOFError, gzip.BadGzipFile, zlib.error) as exc:
        raise ValueError(f"invalid or truncated {source} input") from exc
    if not count:
        raise ValueError(f"empty {source} input")
