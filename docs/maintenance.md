# Release guardrails

Run `python scripts/check_surface.py --write` after source changes. Review the generated counts before submitting. CI compares the checkout with the committed table. The counts include non-ignored new files locally.

<!-- inventory -->

| Measure | Count |
| --- | ---: |
| Repository files | 557 |
| Runtime source lines | 33,862 |
| All source lines | 60,722 |
| Top-level package modules | 105 |
| Runtime versioned identifiers | 76 |
| Long CLI commands | 34 |
| Public bm routes | 7 |
| Claim operations | 12 |
| mcpfs patches | 7 |
| mcpfs patch lines | 3,509 |

<!-- /inventory -->

Source lines include blank lines and comments in .py, .rs, .pl, .R and .sh files. Runtime covers biomount/ and rust/. The long CLI count includes help and stdio and excludes option spellings. Format counts use distinct versioned identifiers in package sources. Each identifier may occur in several readers.

1. Keep at most 76 runtime identifiers, 105 top-level modules and 34 long CLI commands until the 0.3.0 PyPI release and experimental isolation are both verified.
2. Require every PR check on main, including minimum and current columnar dependencies, OS-specific installations and kernel smoke tests. A cancelled or missing run leaves the gate open. Do not merge.
3. Keep new strategy material in English. The [Chinese manual](zh/manual.md) preserves the former homepage.
4. Keep KVM, omics, Spatial, Seurat, domain evidence, PyO3 and fragility work frozen until the first three release gates pass. Source digests guard against changes across moves.
5. Pair every biological parser or workflow adapter change with a test against unmodified upstream bytes. Record source, license, digest and the behavior exercised. CI can check byte identity. A reviewer must check that the sample covers the actual change.

Local release checks do not establish publication, remote policy enforcement, external model performance, clinical validity or user adoption.
