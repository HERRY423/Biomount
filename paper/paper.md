---
title: "Biomount tracks which research claims survive changes in biological evidence"
tags:
  - Python
  - bioinformatics
  - reproducibility
  - provenance
authors: []
affiliations: []
bibliography: paper.bib
---

<!-- Internal JOSS draft. Confirm author consent, names, affiliations, contributions,
submission date and the exact archived revision before submitting. The release
cited in CITATION.cff predates the development commands described here. -->

# Summary

When a database changes, a coauthor needs to know which sentences in a paper need attention. A single update can invalidate one sentence and leave another intact. Biomount lets researchers define a condition on a particular field, save the evidence it reads and test the same condition against a second snapshot. A reviewer can replay the comparison offline. A writing assistant can submit measurements for checking through the Model Context Protocol (MCP).

# Statement of need

Biological databases record several aspects of a result that can change independently. ClinVar, for example, collects variant interpretations and supporting evidence [@landrum2018]. A change in the level of review can affect a study's inclusion criterion while the classification remains the same. A researcher checking the citation manually must recover the relevant versions, locate the field and determine where its value entered the analysis.

Biomount targets research teams maintaining manuscripts and reports across database updates. The team chooses which records and conditions matter. For each condition the software retains a link to the evidence needed to check it. A missing measurement stays visible to a reviewer.

# State of the field

Workflow systems such as Nextflow support reproducible execution of computational pipelines [@ditommaso2017]. RO-Crate describes research objects and their context for exchange [@soilandreyes2022]. Biomount builds on these practices by recording the relationship between a declared condition and the field it reads. The same calculation can support multiple statements with different thresholds. Explicit predicates let reviewers evaluate each threshold separately.

# Software design

The command-line interface and Python library share a comparison engine. A lock records the two snapshot identities and rule digests. A rule graph combines predicates with three-valued logic. For example, a conjunction with a known false input is false even if another input is unknown. The evaluator retains the unresolved input for inspection. A report that requires every measurement can therefore be blocked even when a logical decision is possible.

The compiler records the selected field or table cell and the digest of the underlying bytes. Its controlled report format binds the subject, field and value to the same premise. A local verifier checks all declared premises before releasing authenticated text. Research teams can keep narrative interpretation separate from the replayable measurements. Reviewers need a trusted reference for the snapshot or package digest when checking origin.

# Research impact statement

A reproducible example uses two historical versions of ClinVar record `VCV000598618`. The review rating rose from one to two stars. A predicate requiring fewer than two stars became false. A second predicate requiring at least one star held at both observations. The bundled exercise also exposes uncovered fields for another record, illustrating the distinction between an observed value and a coverage gap.

To repeat the example from the development checkout, run these commands in a fresh directory with the package installed.

```sh
bm init review
bm lock review
bm watch --locked review/biomount.lock
```

The two outcomes are `now_false` and `still_holds`. The example demonstrates a review task using public archival evidence. It supplies no estimate of field coverage across ClinVar or of performance in clinical decision making. Independent assessment of authoring errors and reviewer time would help quantify the benefit in practice.

# AI usage disclosure

OpenAI Codex drafted this manuscript from the project source, tests and public bibliographic records. Before submission, the authors should verify all claims, document any additional AI assistance in the research and software, and approve the final text.

# References
