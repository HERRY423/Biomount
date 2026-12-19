"""Refresh an 18-paragraph research note from two archived ClinVar versions, offline."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import biomount as bm
from biomount import policy, watch_demo

from examples.planning.rna import SOURCE, PIN

VCV = "VCV000598618"
GENE = "ENSMUSG00000076613"
PARAGRAPHS = [
    "# When does a record leave the review queue?",
    "We tested a two-star review threshold against two archived versions of [VCV000598618]"
    "(https://www.ncbi.nlm.nih.gov/clinvar/variation/598618/).",
    "The star rating is @val:stars. The number of submitters is @val:submitters.",
    "The record falls below our two-star cutoff. Rule outcome applies to this sentence (@status:below_two).",
    "## Figure 1. Fields from the archived ClinVar record",
    "@table:record",
    "The review date in the archive is @val:evaluated. ClinVar can change this field as submissions accumulate.",
    "We track the star count separately from the submitter count because each describes a different part of review.",
    "The comparison covers versions .1 and .10 of the same accession. It leaves the biological classification unchanged.",
    "## Editorial follow-up",
    "Keep this accession on the low-review list while it falls below two stars (@status:below_two).",
    "Check the archive before changing the wording of the figure caption.",
    "## Independent control from an nf-core result",
    "DESeq2 reported an adjusted p-value of @val:adjusted for ENSMUSG00000076613. "
    "The declared joint test uses an adjusted p-value below 0.05 and log2 fold change above one (@status:de_signal).",
    "This mouse expression table provides a separate control for the compiler. It does not enter the ClinVar rule.",
    "@table:expression",
    "An empty test result stays missing. The complete declared family accompanies the expression control.",
    "Source records are frozen examples. Review the changed interpretations before sharing this draft.",
]
BINDINGS = {
    "values": {"stars": "below_two", "submitters": "listed", "evaluated": "first_date",
               "adjusted": {"claim": "de_signal", "column": "padj"},
               "effect": {"claim": "de_signal", "column": "log2FoldChange"}},
    "tables": {
        "record": [{"Accession": VCV, "Stars": "@val:stars", "Submitters": "@val:submitters",
                    "Last evaluated": "@val:evaluated"}],
        "expression": [{"Gene": GENE, "Adjusted p": "@val:adjusted", "log2 fold change": "@val:effect"}],
    },
}


def prepare(root):
    root.mkdir(mode=0o700, parents=True, exist_ok=False)
    audit = watch_demo.run()
    matches = {row["field"]: row for row in audit["findings"] if row["state"] == "match" and row["keys"] == [VCV]}
    fields = ("clinvar.review_status", "clinvar.submitters", "clinvar.last_evaluated")
    versions = matches[fields[0]]["versions"]
    if any(matches[name]["versions"] != versions for name in fields) or sha256(SOURCE.read_bytes()).hexdigest() != PIN:
        raise ValueError("unexpected archived input")
    for side in ("before", "after"):
        values = "\t".join(str(matches[k][side]) for k in fields)
        (root / f"{side}.tsv").write_text(f"id\tstars\tsubmitters\tevaluated\n{VCV}\t{values}\n", encoding="utf-8")
    with bm.session("living", root=root / "first", public=True) as session:
        cv = session.bind_table(root / "before.tsv", key="id")[VCV]
        session.claim("below_two", cv.stars < 2)
        session.claim("listed", cv.submitters >= 1)
        session.claim("first_date", cv.evaluated == matches[fields[2]]["before"])
        row = session.bind_table(SOURCE, key="gene_id", check_bh=True)[GENE]
        session.claim("de_signal", (row.padj < .05) & (row.log2fc > 1))
    before = bm.open_session(session.lock, expect_lock=session.receipt["sha256"])
    after = before.advance(root / "second", {"@e1": {"path": root / "after.tsv"}})
    template = "\n\n".join(PARAGRAPHS) + "\n"
    original = before.report(template, BINDINGS)
    updated = original.advance(after)
    if updated.markdown != after.report(template, BINDINGS).markdown:
        raise ValueError("incremental and full reports disagree")
    invalidated = [d["paragraph"] for d in updated.narrative_invalidation_diff]
    if invalidated != [4, 11]:
        raise ValueError("unexpected interpretation changes")
    (root / "template.md").write_bytes(template.encode())
    for folder, doc in (("original", original), ("revised", updated)):
        (root / folder).mkdir()
        for name, raw in doc.files().items():
            (root / folder / name).write_bytes(raw)
    summary = dict(archive_sha256=watch_demo.ARCHIVE, versions=versions, nf_core_sha256=PIN,
                   previous_pin=before.pin, expect_lock=after.pin, paragraphs=len(PARAGRAPHS), invalidated=invalidated)
    program = [dict(op="batch", table="@e2", bh=True, rule=["all", ["<", "padj", .05], [">", "log2fc", 1]]),
               dict(op="report", template=template, bindings=BINDINGS)]
    for name, data in (("sources", summary), ("bindings", BINDINGS), ("program", {"script": program}),
                       ("host", dict(locked="second/biomount.lock", expect_lock=after.pin,
                                     previous_lock="first/biomount.lock", previous_pin=before.pin))):
        (root / f"{name}.json").write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    with policy.mount("offline"):
        print(json.dumps(prepare(parser.parse_args().out), indent=2))
