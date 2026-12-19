"""Rebuild the entire verification cohort independently, then check an installed bm command.

Run with a new scratch directory and the nine pinned ClinVar archives. This
uses only the Python standard library. It imports neither Biomount nor the catalog code.
"""

import argparse
from collections import Counter
from contextlib import ExitStack
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

BANDS = {
    "Benign": "B",
    "Likely benign": "B",
    "Benign/Likely benign": "B",
    "Uncertain significance": "U",
    "Pathogenic": "P",
    "Likely pathogenic": "P",
    "Pathogenic/Likely pathogenic": "P",
    "Conflicting classifications of pathogenicity": "C",
    "Conflicting interpretations of pathogenicity": "C",
}
GAPS = ["no_eligible_record", "ambiguous", "identity_changed", "label_outside_codebook"]
VOCAB = [None] * 4 + list(BANDS)
CODES = {x.encode(): i for i, x in enumerate(VOCAB) if x}
BUILDS = ["GRCh37", "GRCh38"]
HEADER = "##fileformat=VCFv4.2\n##reference={}\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def digest(path):
    h = sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_release(path, pin):
    check(
        path.stat().st_size == pin["bytes"] and digest(path) == pin["sha256"], "unexpected input " + path.name
    )
    literal = re.compile(rb"[ACGT]{1,200}").fullmatch
    primary = {str(v).encode() for v in range(1, 23)} | {b"X", b"Y", b"MT"}
    with gzip.open(path, "rb") as source:
        header = next(source).rstrip(b"\r\n").split(b"\t")
        check(len(set(header)) == len(header), "duplicate columns")
        loc = [
            header.index(s)
            for s in [
                b"Assembly",
                b"Chromosome",
                b"PositionVCF",
                b"ReferenceAlleleVCF",
                b"AlternateAlleleVCF",
                b"#AlleleID",
                b"VariationID",
                b"HGNC_ID",
                b"ClinicalSignificance",
            ]
        ]
        for line in source:
            row = line.rstrip(b"\r\n").split(b"\t")
            if len(row) != len(header):
                raise ValueError("incomplete source row")
            assembly, chrom, pos, ref, alt, aid, vid, gene, clinical = (row[k] for k in loc)
            if (
                assembly not in (b"GRCh37", b"GRCh38")
                or chrom not in primary
                or not pos.isdigit()
                or not 0 < int(pos) < 300000000
                or not aid.isdigit()
                or not vid.isdigit()
                or not literal(ref)
                or not literal(alt)
                or ref == alt
                or not clinical
            ):
                continue
            yield (
                assembly + b":" + b"-".join((chrom, pos, ref, alt)),
                b"/".join((vid, aid, gene)),
                CODES.get(clinical, 3),
            )


def extract(src, pins, scratch):
    months = sorted(pins)
    check(months == ["2026-%02d" % i for i in range(4, 13)], "incorrect months")
    # Each site is enrolled from its baseline only. Repeated eligible rows
    # invalidate that month even if the next row has the same identity.
    locations = {}
    identities = []
    states = []
    for m in months:
        current = bytearray(len(locations))
        for site, ident, code in read_release(src / ("variant_summary_" + m + ".txt.gz"), pins[m]):
            i = locations.get(site)
            if i is None:
                if not states:
                    locations[site] = len(identities)
                    identities.append(ident)
                    current.append(code)
            elif current[i]:
                current[i] = 1
            else:
                current[i] = code if identities[i] == ident else 2
        states.append(current)
        print(m, len(locations), file=sys.stderr, flush=True)
    summary = {}
    with ExitStack() as ctx:
        outputs = {}
        for assembly in BUILDS:
            f = ctx.enter_context(gzip.open(scratch / (assembly + ".vcf.gz"), "xb", compresslevel=1))
            f.write(HEADER.format(assembly).encode())
            g = ctx.enter_context(
                gzip.open(scratch / (assembly + ".expected.jsonl.gz"), "xb", compresslevel=1)
            )
            outputs[assembly.encode()] = (f, g)
            summary[assembly] = Counter()
        for site, i in locations.items():
            track = [v[i] for v in states]
            if track[0] < 4:
                continue
            assembly, loc = site.split(b":", 1)
            f, g = outputs[assembly]
            stats = summary[assembly.decode()]
            stats["sites"] += 1
            chrom, pos, ref, alt = loc.split(b"-")
            f.write(b"\t".join((chrom, pos, b".", ref, alt, b".", b".", b".\n")))
            if track.count(track[0]) == len(months):
                continue
            seq = []
            gap = None
            for code in track:
                if code < 4:
                    gap = GAPS[code]
                    break
                seq.append(BANDS[VOCAB[code]])
            if gap:
                kind = "history_gap"
            elif len(set(seq)) == 1:
                continue
            elif seq[0] == seq[-1]:
                kind = "intermediate_change"
            elif seq[0] == "C":
                kind = "conflict_to_tier"
            elif seq[-1] == "C":
                kind = "new_conflict"
            else:
                kind = "tier_shift"
            vid, aid, hgnc = identities[i].decode().split("/", 2)
            history = [[m, VOCAB[c]] for m, c in zip(months, track[: len(seq) + int(bool(gap))])]
            item = dict(
                line=stats["sites"] + 3,
                matched=site.decode(),
                kind=kind,
                gap=gap,
                id="VCV%09d" % int(vid),
                allele_id=aid,
                hgnc=hgnc or None,
                before=history[0][1],
                after=history[-1][1],
                history=history,
            )
            stats["events"] += 1
            g.write((json.dumps(item, sort_keys=True, separators=(",", ":")) + "\n").encode())
    (scratch / "enrolled.json").write_text(json.dumps(summary, sort_keys=True))
    return summary


def source_pins(shards, pin):
    """Bind both the catalog and the independent oracle to the original nine archives."""
    directory = Path(__file__).parent
    ref = json.loads((directory / "series_reference.json").read_bytes())
    path = directory / "monthly_sources.json"
    check(digest(path) == ref["months_sha256"], "unexpected monthly source manifest")
    inputs = json.loads(path.read_bytes())
    data = (shards / "radar.json").read_bytes()
    check(sha256(data).hexdigest() == pin, "wrong catalog")
    observed = json.loads(data)["inputs"]
    check(
        set(inputs) == set(observed)
        and all(
            observed[m][k] == values[k]
            for m, values in inputs.items()
            for k in ("archive_date", "bytes", "sha256", "url")
        ),
        "mismatched monthly sources",
    )
    return inputs, ref["builds"]


def replay(scratch, shards, pin, bm, native):
    _, reference = source_pins(shards, pin)
    counts = json.loads((scratch / "enrolled.json").read_bytes())
    check(
        counts == {b: {k: reference[b][k] for k in ("sites", "events")} for b in BUILDS}, "altered enrollment"
    )
    summary, records = {}, {}
    env = {k: v for k, v in os.environ.items() if k not in {"PYTHONPATH", "VIRTUAL_ENV"}}
    for build in BUILDS:
        args = [
            bm,
            "--mode",
            "offline",
            "radar",
            str(scratch / (build + ".vcf.gz")),
            "--limit",
            "100000",
            "--json",
            "--shards",
            str(shards),
            "--expect",
            pin,
        ]
        if native:
            args += ["--native", str(native)]
        result = json.loads(subprocess.check_output(args, env=env, timeout=900))
        n = counts[build]["sites"]
        check(not result["omitted"] and result["inputs"][0]["sites"]["literal_alleles"] == n, "coverage")
        check(
            result["inputs"][0]["decoded_sha256"] == reference[build]["decoded_vcf_sha256"]
            and result["release"]["manifest_sha256"] == pin,
            "wrong VCF or release",
        )
        expected = {}
        h = sha256()
        with gzip.open(scratch / (build + ".expected.jsonl.gz"), "rb") as g:
            for line in g:
                r = json.loads(line)
                h.update(line)
                expected[r["line"]] = r
        check(h.hexdigest() == reference[build]["expected_sha256"], "changed expected answers")
        check(len(expected) == counts[build]["events"] == len(result["findings"]), "wrong number of findings")
        records[build] = {}
        gaps = Counter()
        kinds = Counter()
        for hit in result["findings"]:
            match = expected.pop(hit["line"], None)
            check(
                match and all(hit.get(k) == v for k, v in match.items()),
                "event mismatch line " + str(hit["line"]),
            )
            kinds[hit["kind"]] += 1
            if hit["kind"] == "intermediate_change":
                check(hit["id"] not in records[build], "duplicate return identity")
                records[build][hit["id"]] = (hit["allele_id"], hit.get("hgnc"), hit["history"])
            if hit["kind"] == "history_gap":
                gaps[hit["gap"]] += 1
        check(not expected and kinds == result["counts"], "missing findings or inconsistent totals")
        summary[build] = dict(
            checked=n,
            counts=result["counts"],
            unique_records=result["unique_records"],
            first_gaps=dict(gaps),
            matches=len(result["findings"]),
            negatives=n - len(result["findings"]),
            decoded_vcf_sha256=result["inputs"][0]["decoded_sha256"],
            expected_sha256=h.hexdigest(),
        )
    check(records["GRCh38"] == records["GRCh37"], "two-build return comparison failed")
    shared = records["GRCh38"]
    return dict(
        builds=summary,
        common_returns=len(shared),
        manifest_sha256=pin,
        return_paths_with_conflict=sum(any(BANDS[v] == "C" for m, v in item[2]) for item in shared.values()),
        scope="Aggregate labels in nine pinned files. Location counts across builds overlap.",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scratch", type=Path)
    p.add_argument("shards", type=Path)
    p.add_argument("--expect", required=True)
    p.add_argument("--bm", default="bm")
    p.add_argument("--native", type=Path)
    p.add_argument("--archives", type=Path, help="omit to reuse local validation files built by this script")
    a = p.parse_args()
    command = shutil.which(a.bm)
    check(command is not None, "missing bm")
    if a.archives:
        pins, _ = source_pins(a.shards, a.expect)
        check(not a.scratch.exists() and not a.scratch.is_symlink(), "choose a fresh scratch path")
        with tempfile.TemporaryDirectory(dir=a.scratch.parent) as temp:
            stage = Path(temp) / "cohort"
            stage.mkdir()
            extract(a.archives, pins, stage)
            stage.rename(a.scratch)
    print(json.dumps(replay(a.scratch, a.shards, a.expect, command, a.native), indent=2, sort_keys=True))
