"""Rebuild or verify the public identifier pool used by the transfer questions."""

import argparse
from collections import Counter
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re

from . import notice_replay, method_cases
from scripts.radar_inputs import pinned

POOL = Path(__file__).with_name("challenge_sources.json")


def rank(row):
    return sha256(str(row[0]).encode()).digest()


def projections(folder, notices):
    def select(release):
        path = pinned(folder, f"mane-{release}.txt.gz")
        with gzip.open(path, "rt", encoding="utf8") as f:
            return {r["HGNC_ID"]: (r["RefSeq_nuc"], r["Ensembl_nuc"])
                    for r in csv.DictReader(f, delimiter="\t") if r["MANE_status"] == "MANE Select"}

    old, new = select("1.4"), select("1.5")
    changed, stable = [], []
    for gene in sorted((old.keys() & new.keys()) - {row[0] for row in method_cases.MANE}):
        a, b = old[gene], new[gene]
        if not (re.fullmatch("HGNC:[1-9][0-9]*", gene) and b[0].startswith("NM_")):
            continue
        row = (gene, a[0], b[0], a[1], b[1])
        if a == b:
            stable.append(row)
        elif (a[1].split(".")[0] == b[1].split(".")[0] and a[1] != b[1]
              and a[0].split(".")[0] != b[0].split(".")[0]):
            changed.append(row)
    if len(changed) < 2:
        raise ValueError("missing changed MANE pairs")
    pool = dict(stable=sorted(stable, key=rank)[:48], changed=changed)
    rows = notice_replay.read_projection(notices, notice_replay.sources()[-1])
    duplicates = Counter(a for aliases, _ in rows.values() for a in aliases)
    mixed, singles = [], {"retraction": [], "reinstatement": [], "correction": []}
    for key, (aliases, r) in rows.items():
        if (len(aliases) != 2 or r["kind"] not in singles or not r["notice"]
                or not all(re.fullmatch(r"[./:A-Za-z0-9_-]+", a) for a in aliases+[r["notice"]])
                or "doi:"+r["notice"].lower() in duplicates):
            continue
        doi, pmid = aliases
        item = (key, doi[4:], pmid[5:], r["notice"], r["kind"].title())
        if key in {"38190", "24073"}:
            mixed.append(item)
        elif all(duplicates[a] == 1 for a in aliases) and key not in {r[0] for r in method_cases.RW}:
            singles[r["kind"]].append(item)
    if len(mixed) != 2 or any(len(rows) < 12 for rows in singles.values()):
        raise ValueError("missing publication records")
    pool.update({k: sorted(v, key=rank)[:12] for k, v in singles.items()}, mixed=sorted(mixed))
    return (json.dumps(pool, sort_keys=True, indent=2)+"\n").encode()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mane", type=Path)
    p.add_argument("notices", type=Path)
    p.add_argument("--out", type=Path, help="write a new file instead of verifying the pinned pool")
    a = p.parse_args()
    raw = projections(a.mane, a.notices)
    if a.out:
        with a.out.open("xb") as f:
            f.write(raw)
    elif raw != POOL.read_bytes():
        p.error("different public source projection")
    print(sha256(raw).hexdigest())
