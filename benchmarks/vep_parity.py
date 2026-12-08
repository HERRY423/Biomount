"""Compare two saved BioMount VEP responses locally, matching alleles and transcripts."""
import argparse
import json
import re
from pathlib import Path

ALLELE_FIELDS = ("assembly", "location", "ref_check", "annotation_status", "allele_string", "variant_class",
                 "most_severe_consequence", "normalization_status", "spdi", "vrs_id")


def _rows(path):
    data = json.loads(path.read_bytes())
    rows = data.get("structuredContent", data)["results"]
    keys = {(r["input"], r.get("allele")): r for r in rows}
    if len(rows) != len(keys):
        raise ValueError("duplicate output alleles; compare a batch of distinct inputs")
    return keys


def compare(local, remote):
    left, right = _rows(local), _rows(remote)
    if left.keys() != right.keys():
        raise ValueError("local and remote output alleles differ")
    results = []
    for key in left:
        a, b = left[key], right[key]
        changes = {k: [a.get(k), b.get(k)] for k in ALLELE_FIELDS if a.get(k) != b.get(k)}
        tx = [{t["transcript_id"]: t for t in r["transcripts"]} for r in (a, b)]
        shared = sorted(tx[0].keys() & tx[1].keys())
        deltas = {}
        for tid in shared:
            diffs = {}
            for field in ("allele", "consequence", "impact", "hgvsc", "hgvsp", "mane_select"):
                x, y = (v[tid].get(field) for v in tx)
                if field == "consequence":
                    x, y = sorted(x or []), sorted(y or [])
                if x != y:
                    difference = {"local": x, "remote": y}
                    if field in ("hgvsc", "hgvsp") and x and y:
                        difference["accession_version_only"] = (re.sub(r"\.\d+(?=:)", "", x, count=1) ==
                                                               re.sub(r"\.\d+(?=:)", "", y, count=1))
                    diffs[field] = difference
            if diffs:
                deltas[tid] = diffs
        results.append({"input": key[0], "allele": key[1], "allele_field_differences": changes,
                        "shared_transcripts": shared, "local_only_transcripts": sorted(tx[0].keys() - tx[1].keys()),
                        "remote_only_transcripts": sorted(tx[1].keys() - tx[0].keys()), "transcript_differences": deltas})
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("local", type=Path)
    parser.add_argument("remote", type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(args.local, args.remote), indent=2))
