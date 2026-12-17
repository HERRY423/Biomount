# Which claims still hold?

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
| A VCF, manuscript or bibliography | [`bm watch`](quickstart.md#check-your-own-vcf-or-manuscript) | Matching fields, leads to review and missing coverage |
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
