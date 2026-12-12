"""Run a public replay and a two-row simulated private study in separate local data directories."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

from monitor import ROOT, REFERENCE


def run(work, candidate=None, expected=None):
    work.mkdir(mode=0o700, parents=True)
    if not candidate:
        candidate = work / "public-candidate"
        public = json.loads(
            subprocess.check_output(
                [
                    sys.executable,
                    str(Path(__file__).with_name("monitor.py")),
                    "build",
                    "--replay",
                    "--observed",
                    "2026-12-12",
                    "--work",
                    work / "producer",
                    "--out",
                    candidate,
                ],
                cwd=ROOT,
            )
        )
        expected = public["feed_id"]
        stream = "clinvar-replay"
    else:
        stream = "clinvar"
    # Everything below this line is performed by the recipient. The private slice is
    # constructed locally from two already archived records, independently of the public feed.
    private = work / "recipient"
    private.mkdir(mode=0o700)
    env = {k: v for k, v in os.environ.items() if not k.startswith("BIOMOUNT_")}
    env.update(
        BIOMOUNT_MODE="offline",
        BIOMOUNT_DATA_DIR=str(private / "data"),
        BIOMOUNT_CACHE_DIR=str(private / "cache"),
        BIOMOUNT_EGRESS_LEDGER=str(private / "ledger"),
    )

    def cli(*args):
        raw = subprocess.check_output([sys.executable, "-m", "biomount", *args], cwd=ROOT, env=env)
        return json.loads(raw) if raw else None

    records = sorted(
        [p["a"] for p in json.loads(REFERENCE.read_bytes())["pairs"] if p["panel_gene"] == "BRAF"],
        key=lambda r: r["id"],
    )
    if [r["id"] for r in records] != [587514, 598618]:
        raise ValueError("the example needs its two archived VCVs")
    table = private / "records.tsv"
    with table.open("w", encoding="utf-8") as out:
        out.write(
            "#AlleleID\tVariationID\tGeneSymbol\tAssembly\tChromosome\tPositionVCF\tReferenceAlleleVCF\t"
            "AlternateAlleleVCF\tClinicalSignificance\tReviewStatus\tNumberSubmitters\tLastEvaluated\tVCV\n"
        )
        for r in records:
            out.write(
                "\t".join(
                    [
                        r["allele"],
                        str(r["id"]),
                        "BRAF",
                        r["assembly"],
                        r["chrom"],
                        r["pos"],
                        r["ref"],
                        r["alt"],
                        r["class"],
                        r["review"],
                        r["submitters"],
                        r["date"],
                        r["accession"],
                    ]
                )
                + "\n"
            )
    cli(
        "data",
        "install",
        "clinvar-variants",
        "--release",
        "private-slice",
        "--input",
        table,
        "--source-url",
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=clinvar&rettype=vcv",
    )
    project = private / "project.json"
    project.write_text(
        json.dumps(
            {
                "format": "biomount.project.v1",
                "assembly": "GRCh38",
                "name": "private-example",
                "genes": ["BRAF"],
                "privacy": "private",
                "sample_derived": ["genes"],
                "claims": [
                    {
                        "id": "low-review-support",
                        "axis": "stars",
                        "supports": "down",
                        "evidence": ["gene/BRAF/record.json"],
                    }
                ],
            }
        )
    )
    snap = cli("freeze", "--project", project, "--store", private / "store")["directory"]
    readset = private / "reads.json"
    steps = []
    for i, claim in enumerate(("control", "review-stars")):
        selector = [
            "--snapshot",
            snap,
            "--read-set",
            readset,
            "gene/BRAF/record.json",
            "--pointer",
            f"/clinvar_variants/rows/{i}/stars",
        ]
        stars = cli("evidence", "read", *selector)
        cli("evidence", "cite", *selector, "--claim", claim)
        steps.append({"id": claim, "depends": [{"claim": claim, "field": "clinvar.review_status"}]})
    (private / "figure.tsv").write_text(f"VCV\tstars\nVCV000598618\t{stars}\n")
    steps.append({"id": "figure", "after": ["review-stars"], "claims": ["caption"], "outputs": ["figure.tsv"]})
    deps = private / "dependencies.json"
    deps.write_text(json.dumps({"format": "biomount.dependencies.v1", "steps": steps}))
    cli(
        "impact",
        "register",
        "--name",
        "study",
        "--snapshot",
        snap,
        "--read-set",
        readset,
        "--dependencies",
        deps,
        "--artifacts-root",
        private,
    )
    before = cli("impact", "history")
    cli(
        "advisory", "install", candidate, "--stream", stream, "--expect", expected, "--audit-all", private / "batch"
    )
    cli(
        "audit",
        "advisories",
        "--stream",
        stream,
        "--expect",
        expected,
        "--name",
        "study",
        "--show-local-labels",
        "--out",
        private / "review",
    )
    audit = json.loads((private / "review/audit.json").read_bytes())
    rows = [f for f in audit["findings"] if f["steps"]]
    if (
        before != cli("impact", "history")
        or len(rows) != 1
        or rows[0]["steps"] != ["step-2", "step-3"]
        or rows[0]["outputs"] != ["figure.tsv"]
        or rows[0]["claims"] != {"low-review-support": "WEAKENED", "review-stars": "REVIEW", "caption": "REVIEW"}
    ):
        raise ValueError("expected only the cited review change and its dependent table")
    print(json.dumps({k: audit[k] for k in ("feed_id", "audit_id", "summary")}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", required=True, type=Path)
    parser.add_argument("--candidate", type=Path, help="use a separately reviewed live-panel example")
    parser.add_argument("--expect", help="trusted digest for --candidate")
    args = parser.parse_args()
    if bool(args.candidate) != bool(args.expect):
        parser.error("supply --candidate and --expect together")
    run(args.work.resolve(), args.candidate.resolve() if args.candidate else None, args.expect)
