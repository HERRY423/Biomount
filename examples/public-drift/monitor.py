"""Fixed ClinVar sentinel. Only fetch() uses the network. Build in a separate offline process."""

import argparse
import hashlib
import json
from pathlib import Path
import sys
import time
from urllib.error import URLError
from urllib.request import Request, urlopen
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parents[2]
REFERENCE = ROOT / "benchmarks/results/recheck-vcv-pairs.json"
REFERENCE_SHA256 = "ea8bd3553638a69b90d8375b5776e0f5a038543e7b1674e6b4f367431a3653d9"
ENDPOINT = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=clinvar&rettype=vcv&retmode=xml&id="


def panel(*, replay=False):
    raw = REFERENCE.read_bytes()
    if hashlib.sha256(raw).hexdigest() != REFERENCE_SHA256:
        raise ValueError("review the public reference before changing the fixed panel")
    rows = json.loads(raw)["pairs"]
    # Six historical VCVs lack allele-level VCF positions. Gene coordinates are not allele placements.
    return rows if replay else [r for r in rows if all(r["a"][k] for k in ("chrom", "pos", "ref", "alt"))]


def read_record(raw, old):
    doc = ElementTree.fromstring(raw)
    (archive,) = doc.findall("VariationArchive")
    acc = f"VCV{old['id']:09d}"
    allele = archive.find("ClassifiedRecord/SimpleAllele")
    group = archive.find("ClassifiedRecord/Classifications/GermlineClassification")
    if (
        archive.get("Accession") != acc
        or archive.get("VariationID") != str(old["id"])
        or archive.findtext("RecordStatus") != "current"
        or allele is None
        or allele.get("AlleleID") != old["allele"]
        or group is None
    ):
        raise ValueError(f"unresolved ClinVar identity or classification at {acc}")
    (loc,) = [
        s
        for s in allele.findall("Location/SequenceLocation")
        if s.get("Assembly") == "GRCh38" and s.get("positionVCF")
    ]
    version = int(archive.attrib["Version"])
    observed = {
        "id": old["id"],
        "accession": f"{acc}.{version}",
        "allele": allele.get("AlleleID"),
        "genes": sorted({g.attrib["Symbol"] for g in allele.findall("GeneList/Gene")}),
        "class": group.findtext("Description"),
        "review": group.findtext("ReviewStatus"),
        "date": group.get("DateLastEvaluated"),
        "submitters": group.get("NumberOfSubmitters"),
        "assembly": loc.get("Assembly"),
        "chrom": loc.get("Chr"),
        "pos": loc.get("positionVCF"),
        "ref": loc.get("referenceAlleleVCF"),
        "alt": loc.get("alternateAlleleVCF"),
    }
    if any(observed[k] != old[k] for k in ("assembly", "chrom", "pos", "ref", "alt")) or not observed["class"]:
        raise ValueError(f"changed placement or missing classification at {acc}")
    return observed


def fetch(directory):
    # No project, environment-configured URL or input list can change the outgoing identifiers.
    directory.mkdir(mode=0o700, parents=True, exist_ok=True)
    for pair in panel():
        old = pair["a"]
        acc = f"VCV{old['id']:09d}"
        dest = directory / (acc + ".xml")
        request = Request(ENDPOINT + acc, headers={"User-Agent": "Biomount-public-evidence-monitor/1"})
        for attempt in range(3):
            time.sleep(0.4 if attempt == 0 else 2**attempt)
            try:
                with urlopen(request, timeout=40) as response:
                    raw = response.read(16 * 1024 * 1024)
                read_record(raw, old)
                dest.write_bytes(raw)
                break
            except (URLError, TimeoutError, ElementTree.ParseError) as exc:
                if attempt == 2:
                    raise ValueError(f"public capture failed at {acc}") from exc


def build(work, inputs, observed, out):
    sys.path.insert(0, str(ROOT))
    from benchmarks.recheck_vcv import validate, offline_cli

    pairs = panel(replay=not inputs)
    work.mkdir(mode=0o700, parents=True)
    if inputs:
        for pair in pairs:
            old = pair["a"]
            raw = (inputs / f"VCV{old['id']:09d}.xml").read_bytes()
            pair["b"] = read_record(raw, old)
            if int(pair["b"]["accession"].split(".")[1]) < int(old["accession"].split(".")[1]):
                raise ValueError("current VCV predates reference")
    capture = work / "pairs.json"
    capture.write_text(json.dumps({"pairs": pairs}, sort_keys=True))
    check = validate(capture, work)
    if check["discrepancies"]:
        raise ValueError("review discrepancies between provider fields and recheck")
    baseline = work / "frozen" / check["baseline"]
    current = work / "drift/snapshots" / check["current"]
    stream = "clinvar" if inputs else "clinvar-replay"
    result = offline_cli(
        work,
        "advisory",
        "build",
        "--baseline",
        baseline,
        "--current",
        current,
        "--observed",
        observed,
        "--public",
        "--stream",
        stream,
        "--source",
        "clinvar",
        "--out",
        out,
    )
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    actions.add_parser("fetch").add_argument("--out", type=Path, required=True)
    generate = actions.add_parser("build")
    source = generate.add_mutually_exclusive_group(required=True)
    source.add_argument("--inputs", type=Path)
    source.add_argument("--replay", action="store_true")
    generate.add_argument("--observed", required=True)
    generate.add_argument("--work", type=Path, required=True)
    generate.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.action == "fetch":
        fetch(args.out)
    else:
        build(args.work.resolve(), args.inputs, args.observed, args.out.resolve())
