"""Screen a pinned weekly observation by accession and by unannotated genomic site.

Read only the reviewed parent when deriving the expected decisions. The public
CLI handles three separate inputs. A position without a matching allele is
never used to infer a classification. No network or model is needed.
"""

import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from io import BytesIO, StringIO
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

from . import history

ASSEMBLIES = ("GRCh37", "GRCh38")
MATERIAL = {"tier_shift", "new_conflict", "conflict_to_tier"}
QUIET = {"stable", "no_label", "persistent_conflict", *history.NOISE}


def check(ok, why):
    if not ok:
        raise ValueError(why)


def canonical(value):
    return json.dumps(
        value, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False
    ).encode()


def digest(raw):
    return sha256(raw).hexdigest()


def observed(folder, pin):
    """Verify the parent binding and every ClinVar object, including unchanged clinical labels."""
    from pyarrow.parquet import ParquetFile

    manifest = (folder / "radar/radar.json").read_bytes()
    check(digest(manifest) == pin, "wrong catalog")
    origin = json.loads(manifest)["inputs"]["observatory"]
    root = folder / "observatory"
    parent = json.loads((root / "manifest.json").read_bytes())
    identifier = parent.pop("release_id")
    check(identifier == digest(canonical(parent)) == origin["release_id"], "different parent")
    data = parent["sources"]["clinvar"]
    check(parent["scope"] == "full" and data.get("allele_projection") is True, "need full allele projection")
    previous, counts = "", Counter()
    for block in data["objects"]:
        name = block["sha256"]
        check(re.fullmatch("[a-f0-9]{64}", name), "invalid object name")
        payload = (root / "objects" / (name + ".parquet")).read_bytes()
        check(len(payload) == block["bytes"] and digest(payload) == name, "different object")
        table = ParquetFile(BytesIO(payload))
        check(table.metadata.num_rows == block["rows"], "different row count")
        for batch in table.iter_batches(batch_size=4096):
            for row in batch.to_pylist():
                key = row["key"]
                check(
                    row["source"] == "clinvar" and re.fullmatch(r"VCV[0-9]{9,12}", key) and key > previous,
                    "bad accession or duplicate",
                )
                previous = key
                a, b = (json.loads(row[k]) if row[k] else {} for k in ("before", "after"))
                kind = "baseline_only" if not b else "current_only" if not a else "changed"
                check(row["change"] == kind and a != b, "incorrect change marker")
                counts[kind] += 1
                yield key, a, b
    expected = Counter({k: v for k, v in data["counts"].items() if k != "unchanged" and v})
    check(counts == expected, "incomplete observation")


def sites(record):
    return {
        (p["assembly"], p["chrom"].removeprefix("chr"), int(p["pos_vcf"]), p["ref_vcf"], p["alt_vcf"])
        for p in record.get("coordinates", [])
        if p["ref_vcf"] != p["alt_vcf"] and max(len(p["ref_vcf"]), len(p["alt_vcf"])) <= 200
    }


def project(rows, work):
    accessions, actions = [], {}
    shared = {k: {} for k in ASSEMBLIES}
    decisions, directed = Counter(), Counter()
    for key, a, b in rows:
        left, right = a.get("classification"), b.get("classification")
        kind = "no_label" if left is None and right is None else history.transition(left, right)
        decisions[kind] += 1
        accessions.append(key)
        allele = (b or a).get("allele_id")
        if kind not in QUIET:
            actions[key] = (key, kind, left, right, allele)
        if kind in MATERIAL:
            x, y = (history._parts(v)[0] for v in (left, right))
            directed[(x or "?") + "->" + (y or "?")] += 1
        if not a.get("allele_id") or a["allele_id"] != b.get("allele_id"):
            continue
        for build, chrom, pos, ref, alt in sites(a) & sites(b):
            ids = shared[build].setdefault((chrom, pos, ref, alt), [])
            if left and right and key in actions:
                ids.append(key)
    path = work / "accessions.qmd"
    path.write_bytes(("\n".join(accessions) + "\n").encode())
    # Each tuple binds a file, line, exact token, VCV, transition, both labels and allele ID.
    expected = {(1, i, key, *actions[key]) for i, key in enumerate(accessions, 1) if key in actions}
    inputs = [path]
    lengths = [len(accessions)]
    for j, build in enumerate(ASSEMBLIES, 2):
        vcf = work / (build + ".vcf")
        inputs.append(vcf)
        lengths.append(len(shared[build]))
        with vcf.open("wb") as stream:
            stream.write(
                f"##fileformat=VCFv4.2\n##reference={build}\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n".encode()
            )
            for line, (site, ids) in enumerate(sorted(shared[build].items()), 4):
                chrom, pos, ref, alt = site
                stream.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t.\n".encode())
                token = f"{build}:{chrom}-{pos}-{ref}-{alt}"
                expected.update((j, line, token, *actions[key]) for key in ids)
    return inputs, lengths, expected, decisions, directed


def transition_rows(events):
    """One row per accession, with *shared* site evidence from the verified CLI result."""
    coordinates = defaultdict(set)
    for file, _, token, key, kind, *_ in events:
        if file != 1 and kind in MATERIAL:
            coordinates[key, ASSEMBLIES[file - 2]].add(token)
    for file, _, _, key, kind, left, right, allele in sorted(events):
        if file != 1 or kind not in MATERIAL:
            continue
        bands = [history._parts(v)[0] or "?" for v in (left, right)]
        sites = ["|".join(sorted(coordinates[key, build])) for build in ASSEMBLIES]
        yield [key, str(allele) if allele else "", kind, *bands, left, right, *sites]


def export_transitions(events, path):
    """Validate all cells before opening a new output. Keep the original label text."""
    buf = StringIO()
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
    writer.writerow(["vcv", "allele_id", "kind", "from_band", "to_band", "before", "after", *ASSEMBLIES])
    rows = 0
    covered = Counter({build: 0 for build in ASSEMBLIES})
    for row in transition_rows(events):
        for cell in row:
            check(not re.search(r"[\x00-\x1f\x7f]|\A\s*(?:[=+@]|-.)", cell), "unsafe TSV cell")
        writer.writerow(row)
        rows += 1
        covered.update(build for build, sites in zip(ASSEMBLIES, row[-2:]) if sites)
    payload = buf.getvalue().encode("utf-8")
    with path.open("xb") as stream:
        stream.write(payload)
    return dict(rows=rows, with_shared_sites=covered, sha256=digest(payload))


def screen(folder, pin, executable, native=None, transitions=None):
    with tempfile.TemporaryDirectory() as temp:
        files, sizes, expected, decisions, directed = project(observed(folder, pin), Path(temp))
        check(len(expected) <= 100000, "too many expected events for a single report")
        cmd = [
            executable,
            "--mode",
            "offline",
            "radar",
            *files,
            "--shards",
            folder / "radar",
            "--expect",
            pin,
            "--limit",
            "100000",
            "--json",
        ]
        if native:
            cmd.extend(("--native", native))
        result = json.loads(subprocess.check_output(cmd, timeout=900))
        check(result["release"]["manifest_sha256"] == pin and not result["omitted"], "incomplete report")
        check(result["release"]["native"] is bool(native), "wrong search engine")
        check(len(result["inputs"]) == len(files), "missing input")
        by_source = {}
        for i, (path, total, info) in enumerate(zip(files, sizes, result["inputs"]), 1):
            check(info["decoded_sha256"] == digest(path.read_bytes()), "different file digest")
            check(info["file"] == i, "wrong file number")
            if i > 1:
                check(
                    info["sites"]["literal_alleles"] == total and info["assembly"] == ASSEMBLIES[i - 2],
                    "different site inventory",
                )
            hits = [row for row in expected if row[0] == i]
            check(Counter(row[4] for row in hits) == info["counts"], "different per-input action counts")
            by_source[path.name] = dict(
                rows=total,
                events=len(hits),
                hit_lines=len({row[1] for row in hits}),
                sha256=info["decoded_sha256"],
            )
        actual = set()
        for item in result["findings"]:
            check(item["source"] == "clinvar", "unexpected source")
            actual.add(
                tuple(
                    item[k] for k in ("file", "line", "matched", "id", "kind", "before", "after", "allele_id")
                )
            )
        mismatch = dict(
            missing=len(expected - actual),
            extra=len(actual - expected),
            repeated=len(result["findings"]) - len(actual),
        )
        check(not any(mismatch.values()), f"weekly clinical decisions differ {mismatch}")
        check(Counter(row[4] for row in actual) == result["counts"], "different action totals")
        export = {}
        if transitions is not None:
            export["transitions"] = export_transitions(actual, transitions)
        return dict(
            manifest_sha256=pin,
            inputs=by_source,
            accessions=decisions,
            directions=directed,
            direct_opposites=directed["B->P"] + directed["P->B"],
            mismatch=mismatch,
            verified_events=len(actual),
            ordered_sha256=digest(canonical(sorted(actual))),
            scope="Only changed parent rows and shared literal sites. Counts by assembly overlap.",
            **export,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="directory containing observatory/ and radar/")
    parser.add_argument("--expect", required=True, help="independently reviewed radar.json SHA-256")
    parser.add_argument("--bm", default="bm", help="trusted installed CLI")
    parser.add_argument("--native", type=Path, help="optional locally built search library")
    parser.add_argument("--transitions", type=Path, help="new TSV for tier shifts and conflict transitions")
    a = parser.parse_args()
    exe = shutil.which(a.bm)
    if not exe:
        parser.error("expected an installed bm executable")
    print(json.dumps(screen(a.folder, a.expect, exe, a.native, a.transitions), indent=2, sort_keys=True))
