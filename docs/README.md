# Which hypotheses are worth reopening?

[Replay a discovery session](discovery.md) to find new support, conflicting evidence and conditions that stopped holding. Run five checks against archived ClinVar labels and reported gene expression. Follow a result back to its row or send it to a second agent for independent replay.

## Scan files side by side

Try `python -m biomount radar --demo` from this checkout. The [file scanner](radar.md) links a retracted citation to its notice, shows which ClinVar labels changed and identifies missing results in the original nf-core table. Open the [five evidence reviews](claim-packs.md) for the underlying rules.

## Trace a sentence

Your agent cited one ClinVar review star for `VCV000598618`.
The next record shows two stars and the same classification.
Run the historical check from the checkout to find the sentence that needs an edit.

```sh
python -m biomount watch --demo --text --html review.html
```

![Three changed fields and four coverage gaps](watch-demo.png)

[Five-minute study](study.md) · [Three quick examples](stories.md) · [Scope and guarantees](scope.md) · [中文手册](zh/manual.md)

## Find the next step

| You have | Run | What to inspect |
| --- | --- | --- |
| A workbook, JATS article or table with unfamiliar headings | [Preview and map tables](table-import.md) | Original cell addresses, units, comparison choices and explicit review |
| An existing report and local measurements | [`bm review`](report-review.md) | Statement checks, unchecked phrases, revision links and [agent access](report-review.md#connect-an-agent) |
| A draft, a VCF and a DESeq2 export | [`bm radar`](radar.md) | Which lines need review against a dated public catalog |
| A model or an agent to evaluate | [BioClaimBench 2.0](bioclaimbench-v2.md) and [local results](bioclaimbench-results.md) | Correct answers with exact supporting rows, costs and repeatability |
| Several open claims and a limited budget | [`bm gaps`](planning.md) | Which observations change a decision, require a second check or have no effect |
| A VCF, manuscript or bibliography | [`bm watch`](quickstart.md#check-your-own-vcf-or-manuscript) | Matching fields, leads to review and missing coverage |
| An nf-core result table | [`bm lock --workflow`](workflows.md) | A selected row, thresholds and a claim linked to the manuscript |
| A writer and a receiving agent | [Run the offline handoff](agent-handoff.md) | Which conclusions reach the downstream context and why |
| An updated table or release | [Recompile a living report](living-reports.md) | Which paragraphs require the author’s judgment |
| Two agents with separate filesystems | [Exchange signed A2A facts](signed-facts.md) | Which observations disagree and whether a downstream tool may use them |
| A legacy authenticated report | [`bm cite --prose`](grounded.md) | Authenticated identifiers, values and claim outcomes inside editable prose |
| A public claim receipt | [Offline browser review](browser-review.md) | Replayed decisions, evidence gaps and optional Ed25519 signature |
| Two frozen versions of a study | [`bm claim`](quickstart.md#test-two-conditions-on-the-same-record) | Conditions that failed, with the values on both sides |
| A colleague's report | [`bm report verify`](report-compiler-v2.md) | Recomputed measurements and differences from the original |
| A reviewer who wants a single file | [`bm report build`](report-browser.md) | A portable HTML review with the evidence and provenance |

Write new conditions in [one text file](claim-language.md). For studies that already have rules, the [graph reference](claims-v3.md) covers migration and the [claim index](claim-index.md) helps narrow repeated checks.

## Bring the review to your team

- [Connect an MCP client](mcp-agent.md) to an approved evidence workspace with `bm serve`.
- [Call the same checks from Python or R](sdk.md), or [isolate a configuration](runtime-config.md).
- [Install signed observations](observatory-publishing.md) with `bm data` and [inspect which fields they cover](observatory-sources.md).
- [Verify an incoming handoff](verified-handoff.md) against an independently trusted digest or key.

## Reuse evidence

- [Require a receipt for each measurement](grounded.md) and [evaluate agent reports](bioclaimbench.md).
- [Import workflow results](workflows.md), [install a tested rule pack](claim-packs.md) and [update a living paper](living-paper.md).
- [Review feed permissions](public-feeds.md) and [prepare a weekly observation](observatory-weekly.md).
- [Export a BCR](bcr.md) and [replay a supported receipt in a browser](browser-review.md).
- [Check file format compatibility](compatibility.md) and [prepare distribution channels](package-channels.md).

## Existing installations

Use the [release guide](distribution.md) to check a downloaded package. The [migration table](maintenance.md#command-migration) lists equivalent commands for older scripts. [Optional tools](optional-tools.md) cover Linux mounts, the daemon and experimental analysis workflows. The [archive](internal/README.md) preserves earlier design decisions and dated evaluations.
