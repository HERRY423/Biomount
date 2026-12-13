"""Trace one condition-specific RCV in the archived ClinVar releases preceding variant_summary."""

import argparse
import csv
from datetime import date
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
BASE = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/xml/RCV_xml_old_format/archive/"
ACCESSION = "RCV000019714"
TOKEN = ACCESSION.encode()
LIMIT = 64 << 20


def encoded(value):
    return (json.dumps(value, sort_keys=True, indent=2, ensure_ascii=False) + "\n").encode()


def record(block):
    node = ET.fromstring(block)
    assertion, = node.findall("ReferenceClinVarAssertion")
    key, = assertion.findall("ClinVarAccession")
    if key.get("Acc") != ACCESSION:
        return None
    measures = assertion.findall("MeasureSet/Measure")
    if key.get("Type") != "RCV" or len(measures) != 1 or measures[0].get("ID") != "33127":
        raise ValueError("unexpected reference allele in APP RCV")
    group = assertion.find("ClinicalSignificance")
    if group is None:
        raise ValueError("missing aggregate classification group")
    stop = b"</ReferenceClinVarAssertion>"
    raw = block[block.index(b"<ReferenceClinVarAssertion"):block.index(stop) + len(stop)]
    return {"accession": key.get("Acc"), "version": key.get("Version"), "measure_id": measures[0].get("ID"),
            "status": assertion.findtext("RecordStatus"),
            "trait": assertion.findtext("TraitSet/Trait/Name/ElementValue"),
            "classification": group.findtext("Description"), "review_text": group.findtext("ReviewStatus"),
            "assertion_sha256": hashlib.sha256(raw).hexdigest()}


def scan(path, item):
    # The frozen NCBI releases use unprefixed, non-nested ClinVarSet elements.
    # Only decode complete candidate elements. Never search for an ID in unrelated submissions.
    name = path.name
    if (not re.fullmatch(r"ClinVarFullRelease_201[345]-[01]\d[a]?\.xml\.gz", name)
            or BASE + name[19:23] + "/" + name != item["url"] or path.is_symlink()
            or path.stat().st_size != item["bytes"]):
        raise ValueError("unexpected RCV source")
    with path.open("rb") as stream:
        checksum = hashlib.sha256()
        while block := stream.read(1 << 20):
            checksum.update(block)
    if checksum.hexdigest() != item["sha256"]:
        raise ValueError("RCV source digest mismatch")
    closing = b"</ClinVarSet>"
    tail, total, found = b"", 0, []
    with gzip.open(path, "rb") as stream:
        header = stream.read(1 << 20)
        tag = re.search(rb'<ReleaseSet\s+[^>]+>', header)
        if not tag or b"<!DOCTYPE" in header:
            raise ValueError("unrecognized release header")
        root = ET.fromstring(tag.group() + b"</ReleaseSet>")
        when = date.fromisoformat(root.attrib["Dated"]).isoformat()
        if root.attrib["Type"].lower() != "full":
            raise ValueError("not a full legacy release")
        chunk = header
        while chunk:
            block = tail + chunk
            end = block.rfind(closing)
            if end != -1:
                end += len(closing)
                total += block.count(closing, 0, end)
                if block.find(TOKEN, 0, end) != -1:
                    for candidate in block[:end].split(closing):
                        if TOKEN not in candidate:
                            continue
                        start = candidate.index(b"<ClinVarSet")
                        entry = record(candidate[start:] + closing)
                        if entry is not None:
                            found.append(entry)
                tail = block[end:]
            else:
                tail = block
            if len(tail) > LIMIT:
                raise ValueError("oversized XML element")
            chunk = stream.read(4 << 20)
    if not total or tail.strip() != b"</ReleaseSet>" or len(found) > 1:
        raise ValueError("incomplete or ambiguous legacy RCV source")
    return {"name": name, "xml_dated": when, "released": item["released"], "downloaded_utc": item["downloaded_utc"],
            "url": item["url"], "sha256": item["sha256"], "archive_bytes": item["bytes"],
            "clinvar_sets": total, "reference": found[0] if found else None}


def files(entries):
    out = io.StringIO()
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    keys = ("accession", "version", "measure_id", "trait", "classification", "review_text")
    w.writerow(["filename", "xml_dated", "directory_released", "downloaded_utc", "groups", *keys])
    for x in entries:
        w.writerow([x["name"], x["xml_dated"], x["released"], x["downloaded_utc"], x["clinvar_sets"],
                    *((x["reference"] or {}).get(k) for k in keys)])
    return {"rcv.json": encoded(entries), "rcv.tsv": out.getvalue().encode()}


def main():
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument("--archives", type=Path, help="directory of original legacy RCV XML gzip files")
    target = p.add_mutually_exclusive_group(required=True)
    target.add_argument("--verify", type=Path)
    target.add_argument("--out", type=Path)
    args = p.parse_args()
    catalog = json.loads((HERE / "legacy.json").read_bytes())
    releases = sorted(catalog, key=lambda k: catalog[k]["released"])
    if args.archives:
        entries = [scan(args.archives / name, catalog[name]) for name in releases]
    elif args.verify:
        entries = json.loads((args.verify / "rcv.json").read_bytes())
    else:
        p.error("building requires --archives")
    if len(entries) != len(releases) or len(releases) != 22:
        raise ValueError("incomplete legacy inventory")
    for entry, name in zip(entries, releases):
        source = catalog[name]
        if (entry["name"] != name or entry["archive_bytes"] != source["bytes"]
                or any(entry[k] != source[k] for k in ("sha256", "url", "released", "downloaded_utc"))
                or source.get("projection_sha256") != hashlib.sha256(encoded(entry)).hexdigest()):
            raise ValueError("different historical RCV projection")
    if args.verify:
        if any((args.verify / name).read_bytes() != raw for name, raw in files(entries).items()):
            raise ValueError("legacy report differs from replay")
    else:
        args.out.mkdir(mode=0o700, parents=True)
        for name, raw in files(entries).items():
            (args.out / name).write_bytes(raw)
    print(json.dumps({"archives": len(entries), "matches": sum(e["reference"] is not None for e in entries),
                      "archive_bytes": sum(e["archive_bytes"] for e in entries), "replayed_raw": bool(args.archives)}))


if __name__ == "__main__":
    main()
