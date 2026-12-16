"""Reproduce the packaged conflict probes from fixed public UCSC sequence intervals."""

import argparse
import hashlib
import json
from pathlib import Path
import sys
import time
from urllib.request import urlopen

SHA256 = "11573d90144c61665ea323214572e67934730a486d590b017cc403c55a3d2e0c"
# One-based starts on 1..22, X, Y and a second locus on 21.
STARTS = (55505647, 179424266, 37053568, 1803568, 112175639, 26092913,
          140753336, 128748315, 133729451, 87933147, 5227002, 25245350,
          32316461, 23813703, 48426484, 2126779, 7674220, 63123346,
          44908684, 10000000, 25891784, 42127941, 153296777, 2786989, 27264096)


def sequence(build, chrom, pos, cache):
    fields = dict(genome=f"hg{build}", chrom=f"chr{chrom}", start=pos - 1, end=pos + 999)
    if cache:
        data = (cache / f"{build}-{chrom}-{pos}.json").read_bytes()
    else:
        url = "https://api.genome.ucsc.edu/getData/sequence?" + "&".join(f"{k}={v}" for k, v in fields.items())
        time.sleep(0.25)
        with urlopen(url, timeout=30) as stream:
            if stream.geturl() != url:
                raise ValueError("unexpected UCSC response URL")
            data = stream.read(65537)
    row = json.loads(data)
    if any(row[k] != v for k, v in fields.items()) or len(row["dna"]) != 1000:
        raise ValueError("unexpected UCSC interval")
    return row["dna"].upper()


def table(cache):
    lines = ["chrom\tpos\tGRCh37\tGRCh38"]
    for chrom, pos in zip((*range(1, 23), "X", "Y", 21), STARTS):
        a, b = (sequence(build, chrom, pos, cache) for build in (19, 38))
        for start in range(0, 1000, 100):
            for i in range(start, start + 100):
                if a[i] != b[i] and a[i] in "ACGT" and b[i] in "ACGT":
                    lines.append(f"{chrom}\t{pos+i}\t{a[i]}\t{b[i]}")
                    break
            else:
                raise ValueError("no unambiguous mismatch")
    data = ("\n".join(lines) + "\n").encode("ascii")
    if hashlib.sha256(data).hexdigest() != SHA256:
        raise ValueError("assembly probe digest changed")
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--download", action="store_true", help="read 50 fixed public intervals from UCSC")
    mode.add_argument("--cache", type=Path, help="read saved BUILD-CHROM-START.json responses offline")
    sys.stdout.buffer.write(table(parser.parse_args().cache))
