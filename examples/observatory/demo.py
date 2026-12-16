"""Rehearse the public collection format without downloading or publishing data."""

import argparse
import gzip
import json
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "examples/hybrid-discovery/local"


def inputs(work):
    """Real archived APP and HGNC rows plus explicitly synthetic MANE and retraction tests."""
    for side, version in (("baseline", 2), ("current", 62)):
        folder = work / side
        folder.mkdir(parents=True, exist_ok=False)
        shutil.copyfile(DATA / f"clinvar-{version}.xml.gz", folder / "clinvar.xml.gz")
        shutil.copyfile(DATA / "hgnc.tsv", folder / "hgnc.tsv")
        transcript = "1" if side == "baseline" else "2"
        mane = ("#NCBI_GeneID\tsymbol\tHGNC_ID\tRefSeq_nuc\tEnsembl_nuc\tMANE_status\n"
                f"1\tDEMO\tHGNC:1\tNM_000001.{transcript}\tENST00000000001.1\tMANE Select\n")
        (folder / "mane.txt.gz").write_bytes(gzip.compress(mane.encode(), mtime=0))
        event = "1001" if side == "baseline" else "1002"
        (folder / "retractions.csv").write_text(
            "Record ID,OriginalPaperDOI,OriginalPaperPubMedID,RetractionNature,RetractionDate\n"
            "1000,10.0000/demo0,,Correction,2025-01-01\n"
            f"{event},10.0000/demo{event},,Retraction,2025-01-02\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    work = parser.parse_args().work.resolve()
    work.mkdir(mode=0o700, parents=True, exist_ok=False)
    inputs(work)
    args = ["--baseline", work / "baseline", "--current", work / "current"]
    cli = [sys.executable, "-m", "biomount.brief_cli", "--mode", "offline", "data", "observatory"]
    folder = work / "candidate"
    built = subprocess.check_output([*cli, "build", *args, "--observed", "2026-12-12", "--out", folder], cwd=ROOT)
    release = json.loads(built)
    result = json.loads(subprocess.check_output(
        [*cli, "verify", folder, "--expect", release["release_id"], "--rules", DATA.parent / "claims.json",
         *args], cwd=ROOT))
    expected = {"clinvar": (1, 0, 0, 0), "hgnc": (0, 0, 0, 1),
                "mane": (1, 0, 0, 0), "retractions": (0, 1, 1, 1)}
    fields = ("changed", "current_only", "baseline_only", "unchanged")
    if (not result["replayed"] or result["scope"] != "sample" or
            result["local_review"]["candidate_rule_ordinals"] != [1] or
            {s: tuple(c[k] for k in fields) for s, c in result["counts"].items()} != expected):
        raise ValueError("unexpected observatory replay")
    # These are controlled public examples. Never use a self-supplied pin
    # from an incoming archive to authenticate a third-party publication.
    study = work / "panel.vcf"
    study.write_text("##fileformat=VCFv4.2\n##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                     "21\t25891784\t.\tC\tT\t.\t.\t.\n", encoding="ascii")
    bibliography = work / "paper.bib"
    bibliography.write_text("@article{synthetic, doi={10.0000/demo0}}\n", encoding="ascii")
    for path in (study, bibliography):
        report = json.loads(subprocess.check_output(
            [*cli[:5], "watch", path, "--observatory", folder, "--expect", release["release_id"],
             "--allow-sample", "--show-local-labels", "--out", work / path.stem,
             "--html", work / (path.stem + ".html")], cwd=ROOT))
        if report["summary"]["review"] != 1 or report["summary"]["matches"]:
            raise ValueError("expected one unconfirmed lead per sample")
        if path == study and report["normalization"]["literal_links"] != 1:
            raise ValueError("expected an unannotated SNV lead")
        if path == bibliography and report.get("literature_notices") != {"Correction": 1}:
            raise ValueError("expected the unchanged correction")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
