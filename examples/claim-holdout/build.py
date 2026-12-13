"""Select a ClinVar holdout from the baseline alone, attach another archive and prepare blank forms offline."""

import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
from biomount.config import DEFAULT_GENES
from biomount.projects import json_bytes
from benchmarks.recheck_vcv import COLUMNS, REVIEW, classify

FORMAT = "biomount.claim-holdout.v1"
ARCHIVE = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/"
PREVIOUS = ROOT / "benchmarks/results/recheck-vcv-pairs.json"
PREVIOUS_SHA = "ea8bd3553638a69b90d8375b5776e0f5a038543e7b1674e6b4f367431a3653d9"
BASELINE = "variant_summary_2021-06.txt.gz"
FOLLOW_UP = ("variant_summary_2026-12.txt.gz", "variant_summary_2024-01.txt.gz")
GENES = sorted(DEFAULT_GENES)
SIZE = 50


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def excluded():
    raw = PREVIOUS.read_bytes()
    if sha(raw) != PREVIOUS_SHA:
        raise ValueError("the prior panel digest differs from the fixed exclusion list")
    rows = [p[side] for p in json.loads(raw)["pairs"] for side in ("a", "b")]
    return {int(r["id"]) for r in rows}, {int(r["allele"]) for r in rows}


def archive(path, baseline):
    if path.name not in ((BASELINE,) if baseline else FOLLOW_UP):
        raise ValueError("unexpected release filename")
    metadata = json.loads(Path(str(path) + ".json").read_bytes())
    source = {k: metadata[k] for k in ("url", "released", "bytes", "sha256", "rows")}
    date = datetime.fromisoformat(source["released"]).date().isoformat()
    year = path.name.split("_")[-1][:4]
    if (source["url"] != ARCHIVE + (year + "/" if year < "2025" else "") + path.name
            or date[:4] != year or path.stat().st_size != source["bytes"]):
        raise ValueError("incorrect source URL, release year or byte count")
    check = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            check.update(block)
    if check.hexdigest() != source["sha256"]:
        raise ValueError("archive SHA-256 mismatch")
    source["released_day"] = date
    return source, metadata.get("uncompressed_sha256")


def header_fields(raw):
    names = raw.decode("utf-8-sig").rstrip("\r\n").split("\t")
    if set((*COLUMNS, "Type")) - set(names) or len(set(names)) != len(names) or "VCV" in names:
        raise ValueError("expected variant_summary fields without VCV revision identifiers")
    return names


def fields(names, line):
    values = line.decode("utf-8").rstrip("\r\n").split("\t")
    if len(values) != len(names):
        raise ValueError("malformed variant_summary row")
    return dict(zip(names, values))


def eligible(row):
    ref, alt = row["ReferenceAlleleVCF"], row["AlternateAlleleVCF"]
    return (row["Type"] == "single nucleotide variant" and row["Assembly"] == "GRCh38"
            and row["GeneSymbol"] in GENES and re.fullmatch(r"[1-9]|1[0-9]|2[0-2]|X|Y", row["Chromosome"])
            and row["PositionVCF"].isdigit() and int(row["PositionVCF"]) > 0
            and ref in ("A", "C", "G", "T") and alt in ("A", "C", "G", "T") and ref != alt
            and classify(row["ClinicalSignificance"]) is not None and row["ReviewStatus"] in REVIEW)


def rank(vid, allele):
    return sha(f"{FORMAT}|{vid}|{allele}".encode("ascii"))


def choose(candidates, genes, size):
    """One lowest digest per gene. Fill remaining slots using global digest order."""
    ordered = sorted(candidates, key=lambda r: r["rank"])
    first = {}
    for entry in ordered:
        first.setdefault(entry["gene"], entry)
    if set(first) != set(genes) or len(ordered) < size or len(first) > size:
        raise ValueError(f"insufficient eligible baseline records, missing genes {sorted(set(genes) - set(first))}")
    chosen = list(first.values())
    chosen.extend(e for e in ordered if e is not first[e["gene"]])
    return chosen[:size]


def scan(path, selected=None):
    """Read every row and validate the complete release. Never open a second archive in selection mode."""
    baseline = selected is None
    source, expected = archive(path, baseline)
    blocked_ids, blocked_alleles = excluded()
    vids, alleles = Counter(), Counter()
    genes = {gene.encode("ascii") for gene in GENES}
    take = None if baseline else {str(vid).encode("ascii") for vid in selected}
    records = []
    raw = hashlib.sha256()
    with gzip.open(path, "rb") as stream:
        header = stream.readline()
        raw.update(header)
        names = header_fields(header)
        assembly, variant, allele_id, gene = [names.index(k) for k in ("Assembly", "VariationID", "#AlleleID", "GeneSymbol")]
        number = 1
        for number, line in enumerate(stream, 2):
            raw.update(line)
            cells = line.split(b"\t")
            if len(cells) != len(names):
                raise ValueError(f"unexpected column count at line {number}")
            if cells[assembly] != b"GRCh38" or (not baseline and cells[variant] not in take):
                continue
            vid, allele = int(cells[variant]), int(cells[allele_id])
            if baseline:
                vids[vid] += 1
                alleles[allele] += 1
                if (vid <= 0 or allele <= 0 or vid in blocked_ids or allele in blocked_alleles or cells[gene] not in genes
                        or not eligible(fields(names, line))):
                    continue
            records.append(dict(variation_id=vid, allele_id=allele, line=number, gene=cells[gene].decode(),
                                line_sha256=sha(line), raw=line))
    if number - 1 != source["rows"] or (expected and raw.hexdigest() != expected):
        raise ValueError("uncompressed SHA-256 or source row count mismatch")
    source["uncompressed_sha256"] = raw.hexdigest()
    if baseline:
        records = [r for r in records if vids[r["variation_id"]] == alleles[r["allele_id"]] == 1]
        source["eligible_by_gene"] = dict(Counter(r["gene"] for r in records))
        for r in records:
            r["rank"] = rank(r["variation_id"], r["allele_id"])
        records = choose(records, GENES, SIZE)
    data = header + b"".join(r.pop("raw") for r in records)
    source.update(records=records, slice_sha256=sha(data))
    return source, data


def publish(out, files):
    if out.exists() or out.is_symlink():
        raise ValueError("choose a new output directory")
    out.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        for name, data in files.items():
            (Path(tmp) / name).write_bytes(data)
        Path(tmp).rename(out)


def select(path, out, *, expect=None):
    source, data = scan(path)
    selection = {"format": FORMAT, "excluded_panel_sha256": PREVIOUS_SHA, "genes": GENES, "cases": SIZE,
                 "rank": "SHA256(biomount.claim-holdout.v1|VariationID|AlleleID)", "baseline": source}
    raw = json_bytes(selection)
    if expect is not None and sha(raw) != expect:
        raise ValueError("baseline draw differs from the fixed selection")
    publish(out, {"selection.json": raw, "baseline.tsv": data})
    return dict(selection_id=sha(raw), cases=SIZE, genes=len(GENES), eligible=sum(source["eligible_by_gene"].values()))


# Fixed before querying the second archive. This commits the input digest, exclusion set,
# draw order, claim identities, exact source lines and the complete baseline slice.
SELECTION_ID = "51386c296315d27b64849e0a04cb79152b9bfb43376b373019598734233e64a8"
FOLLOWUP_SHA = {
    FOLLOW_UP[0]: "7d914c8f4bb038110e3a3f79ae6771459a0c4df5b457f72a484fd16cc0cbf647",
    FOLLOW_UP[1]: "1a08aa8c12f6e2a43386ccb6f27d6c3e710c96bc623a1384f46fbc8ebf8c2994",
}


def baseline_files(directory):
    selection = (directory / "selection.json").read_bytes()
    data = (directory / "baseline.tsv").read_bytes()
    if sha(selection) != SELECTION_ID or sha(data) != json.loads(selection)["baseline"]["slice_sha256"]:
        raise ValueError("selection or baseline differs from fixed draw")
    return {"selection.json": selection, "baseline.tsv": data}


def attach(selection, path, out):
    files = baseline_files(selection)
    entries = json.loads(files["selection.json"])["baseline"]["records"]
    source, data = scan(path, {e["variation_id"] for e in entries})
    if source["sha256"] != FOLLOWUP_SHA[path.name]:
        raise ValueError("different follow-up archive")
    receipt = json_bytes(dict(format=FORMAT, selection_id=SELECTION_ID, current=source))
    publish(out, {**files, "followup.json": receipt, "current.tsv": data})
    return dict(selection_id=SELECTION_ID, sample_id=sha(receipt), cases=len(entries))


def verify_rows(source, data):
    if sha(data) != source["slice_sha256"]:
        raise ValueError("holdout slice digest mismatch")
    stream = io.BytesIO(data)
    header = header_fields(stream.readline())
    result = []
    for ref in source["records"]:
        line = stream.readline()
        row = fields(header, line)
        if (sha(line) != ref["line_sha256"] or not 2 <= ref["line"] <= source["rows"] + 1
                or row["Assembly"] != "GRCh38" or int(row["VariationID"]) != ref["variation_id"]
                or int(row["#AlleleID"]) != ref["allele_id"] or row["GeneSymbol"] != ref["gene"]):
            raise ValueError("source evidence and projected row differ")
        result.append(row)
    if stream.read():
        raise ValueError("untracked source rows")
    return result


def rules_for(rows):
    rules = []
    for row in rows:
        if not eligible(row):
            raise ValueError("ineligible baseline row")
        vid = int(row["VariationID"])
        selector = dict(variation_id=vid, record=f"gene/{row['GeneSymbol']}/record.json")
        rules.append({"id": f"VCV{vid:09d}", "all": [
            {**selector, "field": "clinvar.classification", "op": "==", "value": classify(row["ClinicalSignificance"])},
            {**selector, "field": "clinvar.review_status",
             "op": ">=" if REVIEW[row["ReviewStatus"]] >= 2 else "<", "value": 2},
        ]})
    return {"format": "biomount.claim.v2", "claims": rules}


def source_table(old, new, sources):
    """Keep the baseline denominator. Missing or multiple newer rows have no single value to display."""
    index = defaultdict(list)
    for row in new:
        index[row["VariationID"]].append(row)
    stream = io.StringIO()
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(["claim", "gene", "a_accession", "a_class", "a_review", "b_accession", "b_class", "b_review"])
    for row in old:
        key = f"VCV{int(row['VariationID']):09d}"
        matches = index[row["VariationID"]]
        cells = [key, row["GeneSymbol"]]
        for side, item in (("baseline", row), ("current", matches[0] if len(matches) == 1 else {})):
            day = sources[side]["released_day"]
            cells.extend([f"{key} [{day}]", item.get("ClinicalSignificance", ""), item.get("ReviewStatus", "")])
        writer.writerow(cells)
    return stream.getvalue().encode("utf-8")


def cli(work, *args):
    env = {k: v for k, v in os.environ.items() if not k.startswith("BIOMOUNT_")}
    env.update(BIOMOUNT_MODE="offline", BIOMOUNT_DATA_DIR=str(work / "data"),
               BIOMOUNT_CACHE_DIR=str(work / "cache"), BIOMOUNT_EGRESS_LEDGER=str(work / "ledger"))
    command = [sys.executable, "-m", "biomount.brief_cli", "--mode", "offline", *map(str, args)]
    output = subprocess.check_output(command, env=env, cwd=ROOT)
    return json.loads(output)


def replay(sample, out, expect):
    files = baseline_files(sample)
    files["followup.json"] = (sample / "followup.json").read_bytes()
    files["current.tsv"] = (sample / "current.tsv").read_bytes()
    receipt = json.loads(files["followup.json"])
    if (sha(files["followup.json"]) != expect or receipt["selection_id"] != SELECTION_ID
            or receipt["format"] != FORMAT or receipt["current"]["sha256"] not in FOLLOWUP_SHA.values()):
        raise ValueError("sample differs from expected holdout")
    sources = {"baseline": json.loads(files["selection.json"])["baseline"], "current": receipt["current"]}
    rows = {k: verify_rows(v, files[k + ".tsv"]) for k, v in sources.items()}
    if {r["VariationID"] for r in rows["current"]} - {r["VariationID"] for r in rows["baseline"]}:
        raise ValueError("unexpected follow-up VariationID")
    if out.exists() or out.is_symlink():
        raise ValueError("choose a new directory for the replay")
    out.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp) / "run"
        stage.mkdir(mode=0o700)
        raw = stage / "sample"
        raw.mkdir()
        for name, data in files.items():
            (raw / name).write_bytes(data)
        project = {"format": "biomount.project.v1", "name": "clinvar-holdout", "assembly": "GRCh38", "genes": GENES}
        (stage / "project.json").write_bytes(json_bytes(project))
        (stage / "rules.json").write_bytes(json_bytes(rules_for(rows["baseline"])))
        snapshots = {}
        for side, source in sources.items():
            private = Path(tmp) / side
            private.mkdir()
            use = []
            if rows[side]:
                tag = f"holdout-{source['released_day']}-{source['slice_sha256'][:12]}"
                cli(private, "admin", "data", "install", "clinvar-variants", "--input", raw / (side + ".tsv"),
                    "--release", tag, "--sha256", source["slice_sha256"], "--source-url", source["url"])
                use = ["--use", "clinvar-variants=" + tag]
            frozen = cli(private, "admin", "freeze", "--project", stage / "project.json",
                         "--store", stage / "snapshots", *use)
            snapshots[side] = frozen["snapshot_id"]
        blind = stage / "blind"
        check = cli(Path(tmp), "claim", "adjudicate", "prepare",
                    "--baseline", stage / "snapshots" / snapshots["baseline"],
                    "--current", stage / "snapshots" / snapshots["current"],
                    "--rules", stage / "rules.json", "--out", blind)
        if check["cases"] != SIZE or check["scored"]:
            raise ValueError("expected the full unscored panel")
        (blind / "source.tsv").write_bytes(source_table(rows["baseline"], rows["current"], sources))
        (blind / "sources.json").write_bytes(json_bytes(sources))
        (blind / "README.md").write_bytes((HERE / "review.md").read_bytes())
        result = dict(format=FORMAT, selection_id=SELECTION_ID, sample_id=expect, snapshots=snapshots, **check)
        report = {**result, "files": {p.relative_to(stage).as_posix(): sha(p.read_bytes())
                                       for p in [*blind.iterdir(), *raw.iterdir(), stage / "project.json", stage / "rules.json"]}}
        (stage / "manifest.json").write_bytes(json_bytes(report))
        stage.rename(out)
    return result


SAMPLE_ID = "1dd5a3b4bb59f5a4cc387cb0ffcf9d1f333990f56d93556ca53eaa50838d40b1"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    ops = parser.add_subparsers(dest="operation", required=True)
    for operation in ("select", "attach", "replay"):
        p = ops.add_parser(operation, allow_abbrev=False)
        p.add_argument("--out", type=Path, required=True, help="new local directory")
        if operation == "select":
            p.add_argument("--baseline", type=Path, required=True)
        if operation == "attach":
            p.add_argument("--selection", type=Path, required=True)
            p.add_argument("--current", type=Path, required=True)
        if operation == "replay":
            p.add_argument("--sample", type=Path, required=True)
            p.add_argument("--expect", default=SAMPLE_ID, help="sample ID from attach, defaults to the fixed 2026-12 draw")
    args = parser.parse_args(argv)
    if args.out.is_symlink():
        parser.error("refusing a symlink output")
    out = args.out.resolve()
    if args.operation == "select":
        result = select(args.baseline, out, expect=SELECTION_ID)
    elif args.operation == "attach":
        result = attach(args.selection, args.current, out)
    else:
        result = replay(args.sample, out, args.expect)
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
