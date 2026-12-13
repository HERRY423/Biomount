"""Offline independent reference for a fixed public VCV panel. No imports from Biomount."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET

PANEL = Path(__file__).resolve().parents[2] / "benchmarks/results/recheck-vcv-pairs.json"
PIN = "ea8bd3553638a69b90d8375b5776e0f5a038543e7b1674e6b4f367431a3653d9"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=clinvar&rettype=vcv&retmode=xml&id="
ALTERNATE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=clinvar&id={}&rettype=vcv&retmode=xml"
# Closed vocabulary of this panel only. Never infer a score for a new review label.
STARS = {
    "no assertion criteria provided": 0,
    "criteria provided, conflicting classifications": 1,
    "criteria provided, single submitter": 1,
    "criteria provided, multiple submitters, no conflicts": 2,
}
CLASS = {
    "Pathogenic": "P", "Likely pathogenic": "LP", "Pathogenic/Likely pathogenic": "P/LP",
    "Uncertain significance": "VUS", "Likely benign": "LB", "Benign": "B",
    "Conflicting classifications of pathogenicity": "conflicting",
}
KEY = ("id", "allele", "assembly", "chrom", "pos", "ref", "alt")


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def digest(value):
    return sha(json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False).encode())


def panel():
    raw = PANEL.read_bytes()
    if sha(raw) != PIN:
        raise ValueError("unexpected fixed panel digest")
    return json.loads(raw)["pairs"]


def one(node, path):
    hits = node.findall(path)
    if len(hits) != 1:
        raise ValueError("expected exactly one " + path)
    return hits[0]


def extract(raw, accession):
    """Read only the aggregate germline classification. An RCV or SCV is a different target."""
    if (len(raw) > 32 * 1024 * 1024 or b"<!DOCTYPE" in raw or b"\x00" in raw
            or not re.fullmatch(r"VCV[0-9]{9,}\.[1-9][0-9]*", accession)):
        raise ValueError("invalid VCV input")
    root = ET.fromstring(raw)
    if root.tag != "ClinVarResult-Set" or len(root) != 1:
        raise ValueError("expected a single ClinVar result")
    v = one(root, "VariationArchive")
    base, version = accession.split(".")
    record = one(v, "ClassifiedRecord")
    allele = one(record, "SimpleAllele")
    vid = str(int(base[3:]))
    if (v.get("Accession") != base or v.get("Version") != version or v.get("VariationID") != vid
            or allele.get("VariationID") != vid or v.get("RecordType") != "classified"):
        raise ValueError("wrong VariationArchive accession, version, type or identity")
    # Six panel pairs have no GRCh38 variant coordinates. Their GeneList
    # chromosome explains the legacy projection, never a variant placement.
    path = "Location/SequenceLocation[@Assembly='GRCh38']"
    located = bool(allele.findall(path))
    loc = one(allele, path if located else "GeneList/Gene/" + path)
    vcf = ("positionVCF", "referenceAlleleVCF", "alternateAlleleVCF")
    pos, ref, alt = [loc.attrib[k] for k in vcf] if located else [None] * 3
    germline = one(record, "Classifications/GermlineClassification")
    genes = sorted(g.attrib["Symbol"] for g in allele.findall("GeneList/Gene"))
    row = {
        "id": int(vid), "accession": accession, "allele": allele.attrib["AlleleID"], "genes": genes,
        "class": one(germline, "Description").text, "review": one(germline, "ReviewStatus").text,
        "date": germline.get("DateLastEvaluated"), "submitters": germline.get("NumberOfSubmitters"),
        "assembly": loc.attrib["Assembly"], "chrom": loc.attrib["Chr"], "pos": pos, "ref": ref, "alt": alt,
    }
    return {"fields": row, "archive_last_updated": v.get("DateLastUpdated"),
            "placement_basis": "variant_vcf" if located else "gene_chromosome_only",
            "record_status": v.findtext("RecordStatus"), "sha256": sha(raw), "bytes": len(raw)}


def expected(a, b, gene):
    """Compare raw strings first. Codes below are used only to check reported observations."""
    if (any(a[k] != b[k] for k in KEY) or any(gene not in x["genes"] for x in (a, b))
            or int(a["accession"].split(".")[1]) >= int(b["accession"].split(".")[1])):
        raise ValueError("pair has different identities, gene or non-increasing versions")
    if any(x["class"] not in CLASS or x["review"] not in STARS for x in (a, b)):
        raise ValueError("unrecognized aggregate classification or review status")
    before, after = STARS[a["review"]], STARS[b["review"]]
    passed = [a["class"] == b["class"], (before >= 2) == (after >= 2)]
    return {"id": a["accession"].split(".")[0], "versions": [a["accession"], b["accession"]], "panel_gene": gene,
            "classification": [CLASS[x["class"]] for x in (a, b)], "stars": [before, after],
            "current": all(passed), "status": "still_holds" if all(passed) else "now_false",
            "failed_premises": [i for i, holds in enumerate(passed, 1) if not holds]}


def _attempts(directory, wanted):
    logs = (directory / "attempts.jsonl").read_bytes()
    good, failures, attempted = {}, [], set()
    for line in logs.splitlines():
        item = json.loads(line)
        key = item["accession"]
        if key not in wanted or item["url"] not in (EFETCH + key, ALTERNATE.format(key)):
            raise ValueError("unexpected EFetch request")
        attempted.add(key)
        if item["ok"] is True:
            if key in good and (item["sha256"], item["size"]) != (good[key]["sha256"], good[key]["size"]):
                raise ValueError("conflicting successful EFetch responses")
            good[key] = item
        elif item["ok"] is False:
            failures.append({"accession": key, "error": item["error"]})
        else:
            raise ValueError("invalid EFetch result")
    if attempted != wanted:
        raise ValueError("incomplete attempts log")
    available = {p.stem for p in (directory / "raw").glob("*.xml")}
    if available != good.keys():
        raise ValueError("raw XML files differ from successful EFetch requests")
    return good, {"attempts_sha256": sha(logs), "requests": len(logs.splitlines()),
                  "failed_requests": failures, "unavailable": sorted(wanted - available)}


def read_sources(directory, pairs):
    original = {p[k]["accession"]: p[k] for p in pairs for k in ("a", "b")}
    records, issues = {}, []
    good, log = _attempts(directory, set(original))
    for key in sorted(good):
        path = directory / "raw" / (key + ".xml")
        if path.is_symlink() or path.stat().st_size > 32 * 1024 * 1024:
            raise ValueError("unexpected XML file")
        raw = path.read_bytes()
        if sha(raw) != good[key]["sha256"] or len(raw) != good[key]["size"]:
            raise ValueError("XML bytes differ from the EFetch log")
        try:
            record = extract(raw, key)
        except (ET.ParseError, ValueError, KeyError) as exc:
            issues.append({"accession": key, "invalid_xml": str(exc)})
            continue
        records[key] = {**record, "source_url": good[key]["url"]}
        for field, value in original[key].items():
            found = record["fields"][field]
            if value != found:
                issues.append({"accession": key, "field": field, "archive": value, "xml": found})
    return records, {**log, "verified_versions": len(records), "differences": issues,
                     "placement_basis": dict(Counter(r["placement_basis"] for r in records.values()))}


def reference(pairs, directory):
    records, log = read_sources(directory, pairs) if directory else ({}, None)
    cases = []
    for p in pairs:
        a, b = p["a"], p["b"]
        keys = a["accession"], b["accession"]
        observed = all(key in records for key in keys)
        if observed:
            a, b = (records[k]["fields"] for k in keys)
        cases.append({**expected(a, b, p["panel_gene"]), "basis": "two_xml" if observed else "locked_fields"})
    return {"format": "independent-vcv.v1", "human_review": False, "panel_sha256": PIN,
            "scope": "unchanged classification and same side of the two-star threshold",
            "sources": log, "revisions": records, "cases": cases,
            "basis": dict(Counter(r["basis"] for r in cases)), "statuses": dict(Counter(r["status"] for r in cases)),
            "changed_classes": sum(1 in r["failed_premises"] for r in cases),
            "changed_stars": sum(r["stars"][0] != r["stars"][1] for r in cases),
            "crossed_review_threshold": sum(2 in r["failed_premises"] for r in cases)}


def compare(cases, report):
    """Read the candidate only after fixing every reference label."""
    body = dict(report)
    supplied = body.pop("evaluation_id")
    if (body.get("format") != "biomount.claim-evaluation.v1" or supplied != digest(body)
            or body.get("redacted") is not False or body.get("contains_sample_data") is not False):
        raise ValueError("expected a self-consistent public evaluation")
    by_id = {r["id"]: r for r in report["claims"]}
    if len(by_id) != len(report["claims"]) or set(by_id) != {c["id"] for c in cases}:
        raise ValueError("unexpected case identity or duplicate evaluation")
    differences = []
    counts = {}
    for ref in cases:
        key = ref["id"]
        actual = by_id[key]
        reasons = []
        if actual["baseline"] is not True or actual["current"] is not ref["current"]:
            reasons.append("truth")
        for col in ("status", "failed_premises"):
            if digest(actual[col]) != digest(ref[col]):
                reasons.append(col)
        terms = actual["premises"]
        if len(terms) != 2:
            raise ValueError("expected exactly two premises")
        op = ">=" if ref["stars"][0] >= 2 else "<"
        for n, (field, attr, comparator, target) in enumerate([
            ("clinvar.classification", "classification", "==", ref["classification"][0]),
            ("clinvar.review_status", "stars", op, 2),
        ], 1):
            term = terms[n - 1]
            if (term["field"] != field or term["op"] != comparator or digest(term["value"]) != digest(target)
                    or term["variation_id"] != int(key[3:]) or term["record"] != f"gene/{ref['panel_gene']}/record.json"):
                reasons.append("rule_" + attr)
            for index, side in enumerate(("baseline", "current")):
                selected = term[side] or {}
                if (digest(selected.get("actual")) != digest(ref[attr][index])
                        or selected.get("pass") is not (index == 0 or n not in ref["failed_premises"])):
                    reasons.append(side + "_" + attr)
        group = counts.setdefault(ref["basis"], {"pairs": 0, "matched": 0})
        group["pairs"] += 1
        if reasons:
            differences.append({"id": key, "fields": reasons})
        else:
            group["matched"] += 1
    return {"evaluation_id": supplied, "by_basis": counts, "differences": differences,
            "matched": len(cases) - len(differences), "pairs": len(cases)}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--capture", type=Path, help="raw/*.xml and attempts.jsonl for the fixed public IDs")
    source.add_argument("--archive-only", action="store_true", help="use only pinned field projections")
    parser.add_argument("--evaluation", type=Path, help="existing public claims.json to compare")
    parser.add_argument("--out", type=Path, required=True, help="new local reference JSON")
    args = parser.parse_args(argv)
    result = reference(panel(), args.capture)
    if args.evaluation:
        result["comparison"] = compare(result["cases"], json.loads(args.evaluation.read_bytes()))
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2, sort_keys=True, ensure_ascii=False)
        f.write("\n")
    summary = {k: v for k, v in result.items() if k not in ("cases", "sources", "revisions")}
    log = result["sources"] or {}
    summary.update(verified_versions=len(result["revisions"]), source_differences=len(log.get("differences", [])))
    print(json.dumps(summary, indent=2))
    return int(bool(summary["source_differences"] or result.get("comparison", {}).get("differences")
                    or (args.capture and log["unavailable"])))


if __name__ == "__main__":
    raise SystemExit(main())
