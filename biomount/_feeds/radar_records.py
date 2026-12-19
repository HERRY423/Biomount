"""Public release comparisons. Keep the reported labels alongside the review reason."""

import csv
from datetime import date
import re

from . import observatory_sources as identifiers

_CIVIC = ("molecular_profile_id", "evidence_type", "evidence_level", "evidence_direction",
          "significance", "source_type", "citation_id", "is_flagged")
_LOCATION = re.compile(r"GRCh3[78]:(?:[1-9]|1[0-9]|2[012]|X|Y|MT)-[1-9][0-9]{0,8}-([ACGT]{1,200})-([ACGT]{1,200})")
_BANDS = {
    "pathogenic": "pathogenic", "likely pathogenic": "pathogenic",
    "pathogenic/likely pathogenic": "pathogenic",
    "benign": "benign", "likely benign": "benign", "benign/likely benign": "benign",
    "uncertain significance": "uncertain",
    "conflicting interpretations of pathogenicity": "conflict",
    "conflicting classifications of pathogenicity": "conflict",
    "not provided": "unclassified", "no classification for the single variant": "unclassified",
    "no interpretation for the single variant": "unclassified",
    "no classifications from unflagged records": "unclassified",
}
_TIERS = {"pathogenic", "benign", "uncertain"}


def _label(raw):
    if raw is None:
        return None, ()
    terms = {term.strip().casefold() for term in re.split("[,;]", raw)}
    bands = {_BANDS[t] for t in terms if t in _BANDS}
    # Unknown qualifiers remain visible. Never turn a compound into a consensus
    # when even one extra term was added, lost or changed.
    if len(bands) != 1:
        # Two different mixtures must not collapse to the same empty
        # qualifier list. Keep all terms for conservative comparison.
        return "other", tuple(sorted(terms))
    return next(iter(bands)), tuple(sorted(terms - _BANDS.keys()))


def clinical_change(old, new):
    """Separate broad germline bands from exact-label and conflict history."""
    a, x = _label(old)
    b, y = _label(new)
    if a is None or b is None:
        return "comparison_missing"
    if b == "conflict":
        return "persistent_conflict" if a == b else "new_conflict"
    if a == "conflict":
        return "conflict_to_tier" if b in _TIERS else "conflict_unresolved"
    if old == new:
        return "stable"
    if (a, x) == (b, y):
        return "same_band" if a in _TIERS else "terminology_only"
    if x != y or "other" in (a, b):
        return "other_change"
    if "unclassified" in (a, b):
        return "classification_availability"
    return "tier_shift"


def allele_key(assembly, chrom, pos, ref, alt):
    return f"{assembly}:{chrom.removeprefix('chr')}-{pos}-{ref}-{alt}"


GAP_REASONS = ("no_eligible_record", "ambiguous", "identity_changed", "label_outside_codebook")


def consecutive_months(months):
    if not isinstance(months, list) or not 3 <= len(months) <= 24:
        return False
    values = []
    for month in months:
        if not isinstance(month, str) or not re.fullmatch(r"[1-9][0-9]{3}-(0[1-9]|1[0-2])", month):
            return False
        values.append(int(month[:4])*12 + int(month[-2:]))
    return all(b == a+1 for a, b in zip(values, values[1:]))


def _valid_history(event, months):
    """Validate a change against all monthly observations or stop at the first missing comparison."""
    rows = event.get("history")
    if not isinstance(rows, list) or not 2 <= len(rows) <= len(months):
        return False
    if any(not isinstance(r, list) or len(r) != 2 or r[0] != m for m, r in zip(months, rows)):
        return False
    if (rows[0][1], rows[-1][1]) != (event["before"], event["after"]):
        return False
    gap = event["kind"] == "history_gap"
    if gap:
        if rows[-1][1] is not None or event.get("gap") not in GAP_REASONS:
            return False
        rows = rows[:-1]
    elif "gap" in event or len(rows) != len(months):
        return False
    bands = [_BANDS.get(x.casefold()) if isinstance(x, str) else None for _, x in rows]
    if not set(bands) <= _TIERS | {"conflict"}:
        return False
    if gap:
        return True
    if len(set(bands)) == 1:
        return False
    expected = ("intermediate_change" if bands[0] == bands[-1]
                else clinical_change(event["before"], event["after"]))
    return event["kind"] == expected


def _direction(key, event, fields):
    """A disputed relation is searchable at either end. Neither end is a status label."""
    record, target = event.get("record_doi"), event.get("target_doi")
    fields = fields | {"record_doi", "target_doi", "reason"}
    if not (all(isinstance(k, str) and identifiers.DOI.fullmatch(k) for k in (record, target))
            and record != target and event.get("notice") is None and event["id"] == f"pair:{record} {target}"
            and event.get("reason") in ("opposing_links", "notice_as_target", "unclear_heading")):
        return False
    if key.startswith("doi:"):
        return set(event) == fields and key[4:] in (record, target)
    pmid = event.get("target_pmid")
    return (set(event) == fields | {"via", "target_pmid"} and event["via"] == "pmc-identifiers"
            and isinstance(pmid, str) and identifiers.NUMBER.fullmatch(pmid) and key == "PMID:" + pmid)


def valid_event(key, event, months=None):
    """Check the public namespace, event type and values before rendering a match."""
    def text(value):
        return isinstance(value, str) and 0 < len(value) <= 1024 and value.isprintable()

    source, name, kind = (event.get(k) for k in ("source", "id", "kind"))
    if not all(map(text, (source, name, kind))):
        return False
    if source == "retractions":
        if "origin" in event:
            # A Crossref update identifies two DOIs. A PMID lookup must also
            # identify the original work and the independent identifier source.
            notice = event.get("notice")
            fields = {"source", "id", "kind", "date", "notice", "origin"}
            if not (event["origin"] == "crossref-publisher"
                    and text(event.get("date")) and date.fromisoformat(event["date"]).isoformat() == event["date"]):
                return False
            if kind == "notice_direction":
                return _direction(key, event, fields)
            if not (kind == "retraction" and text(notice) and identifiers.DOI.fullmatch(notice)
                    and name == "doi:" + notice):
                return False
            if key.startswith("doi:"):
                return set(event) == fields and key != name and bool(identifiers.DOI.fullmatch(key[4:]))
            original, pmid = event.get("original_doi"), event.get("original_pmid")
            return (set(event) == fields | {"via", "original_doi", "original_pmid"}
                    and event["via"] == "pmc-identifiers" and text(original) and original != notice
                    and identifiers.DOI.fullmatch(original) and text(pmid) and identifiers.NUMBER.fullmatch(pmid)
                    and key == "PMID:" + pmid)
        if set(event) != {"source", "id", "kind", "date", "notice"} or not text(event["date"]):
            return False
        prefix, _, value = key.partition(":")
        return ((prefix == "doi" and identifiers.DOI.fullmatch(value)
                 or prefix == "PMID" and identifiers.NUMBER.fullmatch(value)) and identifiers.NUMBER.fullmatch(name)
                and kind in ("correction", "expression_of_concern", "retraction", "reinstatement")
                and date.fromisoformat(event["date"]).isoformat() == event["date"]
                and (event["notice"] is None or text(event["notice"]) and (
                    identifiers.DOI.fullmatch(event["notice"]) or identifiers.HASH.fullmatch(event["notice"]))))
    fields = {"source", "id", "kind", "before", "after"}
    if not fields <= event.keys() or source != "clinvar" and event.keys() != fields:
        return False
    a, b = event["before"], event["after"]
    if source == "clinvar":
        location = _LOCATION.fullmatch(key)
        allele = event.get("allele_id")
        if months is not None:
            # A timeline is tied to one exact build and locus. A VCV by itself
            # cannot select an assembly or disambiguate a coordinate change.
            return (location and location[1] != location[2] and re.fullmatch(r"VCV[0-9]{9,12}", name)
                    and event.keys() <= fields | {"allele_id", "hgnc", "history", "gap"}
                    and identifiers.NUMBER.fullmatch(str(allele))
                    and ("hgnc" not in event or text(event["hgnc"])) and _valid_history(event, months))
        return (event.keys() <= fields | {"allele_id", "hgnc"}
                and re.fullmatch(r"VCV[0-9]{9,12}", name)
                and (allele is None or identifiers.NUMBER.fullmatch(str(allele)))
                and ("hgnc" not in event or text(event["hgnc"]))
                and (key == name or location and location[1] != location[2] and allele is not None and a and b)
                and (a is None or text(a)) and (b is None or text(b)) and (a or b)
                and clinical_change(a, b) == kind
                and kind not in ("stable", "same_band", "terminology_only", "persistent_conflict"))
    if source == "mane":
        return (kind == "select" and identifiers.HGNC.fullmatch(name)
                and all(isinstance(side, list) and (not side or len(side) == 2 and all(map(text, side))
                        and identifiers.REFSEQ.fullmatch(side[0]) and identifiers.ENSEMBL.fullmatch(side[1]))
                        for side in (a, b))
                and any(key == x.partition(".")[0] for x in a + b))
    if source == "hgnc":
        if not text(a) or key not in (name, "gene:" + a):
            return False
        targets = (isinstance(b, list) and all(text(x) and identifiers.HGNC.fullmatch(x) for x in b)
                   and b == sorted(set(b)))
        if kind == "ambiguous_symbol":
            return name == a and key == "gene:" + a and targets and bool(b)
        return (identifiers.HGNC.fullmatch(name) and
                (kind == "renamed" and text(b) and identifiers.SYMBOL.fullmatch(b) and a != b
                 or kind == "symbol_absent" and b is None or kind == "withdrawn" and (text(b) or targets)
                 or kind == "merged_split" and targets))
    if source == "civic":
        expected = "evidence_added" if a is None else "evidence_absent" if b is None else "evidence_changed"
        return (re.fullmatch(r"CIViC:EID[1-9][0-9]{0,11}", name) and kind == expected and a != b
                and all(x is None or isinstance(x, dict) and set(x) == set(_CIVIC)
                        and all(map(text, x.values())) and x["is_flagged"] in ("true", "false")
                        and x["evidence_level"] in ("A", "B", "C", "D", "E") for x in (a, b))
                and (key == name or any(x and x.get("source_type") == "PubMed"
                                        and key == "PMID:" + x.get("citation_id", "") for x in (a, b))))
    return False


def civic_table(path):
    """Read the accepted ClinicalEvidenceSummaries export without importing prose."""
    keep = _CIVIC
    rows = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t", strict=True)
        header = reader.fieldnames or []
        if len(set(header)) != len(header) or not {*keep, "evidence_status", "evidence_id"} <= set(header):
            raise ValueError("invalid CIViC evidence header")
        for r in reader:
            key = r["evidence_id"]
            if (None in r or None in r.values() or not re.fullmatch(r"[1-9][0-9]*", key or "")
                    or key in rows or r["evidence_status"] != "accepted"
                    or r["is_flagged"] not in ("true", "false")
                    or r["evidence_level"] not in ("A", "B", "C", "D", "E")
                    or any(not r[k].isprintable() or len(r[k]) > 160 for k in keep)):
                raise ValueError("ambiguous or invalid CIViC evidence item")
            rows[key] = {k: r[k] for k in keep}
    if not rows:
        raise ValueError("empty CIViC evidence table")
    return rows


def civic_delta(before, after):
    a, b = civic_table(before), civic_table(after)
    for key in sorted(a.keys() | b.keys()):
        old, new = a.get(key), b.get(key)
        if old == new:
            continue
        kind = "added" if not old else "absent" if not new else "changed"
        aliases = ["CIViC:EID" + key]
        for row in (old, new):
            if row and row["source_type"] == "PubMed" and row["citation_id"].isdecimal():
                aliases.append("PMID:" + row["citation_id"])
        yield sorted(set(aliases)), dict(source="civic", id=aliases[0], kind="evidence_" + kind,
                                        before=old, after=new)
