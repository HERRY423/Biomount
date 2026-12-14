"""Run a public replay and a two-row simulated private study in separate local data directories."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

from monitor import ROOT, panel


def install_slice(cli, private, side, release, *, gap=False):
    records = sorted(
        [p[side] for p in panel(replay=True) if p["panel_gene"] == "BRAF"],
        key=lambda r: r["id"],
    )
    if [r["id"] for r in records] != [587514, 598618]:
        raise ValueError("the example needs its two archived VCVs")
    if gap:
        records = records[:1]  # Model missing coverage, not a real withdrawal.
    table = private / ("records.tsv" if side == "a" else release + ".tsv")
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
        release,
        "--input",
        table,
        "--source-url",
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=clinvar&rettype=vcv",
    )


def run(work, candidate=None, expected=None, *, decisions=False):
    if candidate and decisions:
        raise ValueError("the decision exercise only accepts the bundled replay")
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

    def cli(*args, empty=False):
        context = env
        if empty:
            context = dict(env, BIOMOUNT_DATA_DIR=str(work / "empty-registry"),
                           BIOMOUNT_CACHE_DIR=str(work / "empty-cache"), BIOMOUNT_EGRESS_LEDGER=str(work / "empty-log"))
        raw = subprocess.check_output([sys.executable, "-m", "biomount", *args], cwd=ROOT, env=context)
        return json.loads(raw) if raw else None

    install_slice(cli, private, "a", "private-slice")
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
    # Both predicates use the same table. A stale table triggers review of both,
    # even if re-evaluation leaves one predicate true.
    captions = ["caption", "below-two", "at-least-one"] if decisions else ["caption"]
    steps.append({"id": "figure", "after": ["review-stars"], "claims": captions, "outputs": ["figure.tsv"]})
    deps = private / "dependencies.json"
    deps.write_text(json.dumps({"format": "biomount.dependencies.v1", "steps": steps}))
    rule_args = ("--rules", Path(__file__).with_name("decision-rules.json")) if decisions else ()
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
        *rule_args,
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
    labels = {"low-review-support": "WEAKENED", "review-stars": "REVIEW", "caption": "REVIEW"}
    if decisions:
        labels.update({"below-two": "REVIEW", "at-least-one": "REVIEW"})
    if (
        before != cli("impact", "history")
        or len(rows) != 1
        or rows[0]["steps"] != ["step-2", "step-3"]
        or rows[0]["outputs"] != ["figure.tsv"]
        or rows[0]["claims"] != labels
    ):
        raise ValueError("expected only the cited review change and its dependent table")
    result = {k: audit[k] for k in ("feed_id", "audit_id", "summary")}
    if decisions:
        result["decisions"] = follow_up(cli, private, work, rows[0], audit["baseline"])
    print(json.dumps(result, indent=2))


def follow_up(cli, private, work, finding, baseline):
    """One registered study, two predicates and an intentionally incomplete control."""
    install_slice(cli, private, "b", "updated-slice")
    install_slice(cli, private, "b", "omitted-row-control", gap=True)
    bundle = work / "handoff"
    receipt = cli("impact", "export", "--name", "study", "--include-artifacts", "--out", bundle)
    pin = receipt["bundle_id"]
    (work / "handoff.id").write_text(pin + "\n", encoding="ascii")

    def trace(*args):
        return cli("impact", "trace", "--bundle", bundle, "--expect", pin, *args, empty=True)

    review = trace("--output", "figure.tsv")
    if review["baseline"] != baseline or review["head"] != receipt["head"] or review["pending"]:
        raise ValueError("the receiving site could not replay the registered comparison")
    update, control = review["events"]
    table, = update["matches"]
    missing, = control["matches"]
    if (table["action"] != "rerun" or table["integrity"] != "verified" or missing["action"] != "review"
            or update["actions"] != {"rerun": 2, "reuse": 1} or control["actions"] != {"review": 2, "reuse": 1}):
        raise ValueError("unexpected table or control disposition")
    result = {"baseline": baseline, "bundle_id": pin, "versions": finding["versions"],
              "stars": [finding["before"], finding["after"]], "rules": {},
              "figure.tsv": {"update": table["action"], "missing_control": missing["action"]},
              "update_steps": update["actions"]}
    for rule, expected in (("below-two", "now_false"), ("at-least-one", "still_holds")):
        first, second = trace("--claim", rule)["events"]
        new, gap = first["evaluation_match"], second["evaluation_match"]
        term, = new["premises"]
        linked, = first["matches"]
        if (linked["claim"] not in json.loads(table["claims"]) or table["output"] not in json.loads(linked["outputs"])
                or new["status"] != expected or term["field"] != finding["field"]
                or term["baseline"]["pointer"] != finding["pointer"]
                or term["drift_item"] not in json.loads(table["items"])
                or gap["status"] != "undetermined" or gap["premises"][0]["reason"] != "missing_field"):
            raise ValueError("expected a shared evidence change and an unresolved coverage control")
        result["rules"][rule] = {"notice": finding["claims"][rule], "update": new["status"],
                                  "missing_control": gap["status"]}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", required=True, type=Path)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--decisions", action="store_true", help="replay the same study through handoff and coverage loss")
    modes.add_argument("--candidate", type=Path, help="use a separately reviewed live-panel example")
    parser.add_argument("--expect", help="trusted digest for --candidate")
    args = parser.parse_args()
    if bool(args.candidate) != bool(args.expect):
        parser.error("supply --candidate and --expect together")
    run(args.work.resolve(), args.candidate.resolve() if args.candidate else None, args.expect, decisions=args.decisions)
