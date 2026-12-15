# Release guardrails

Run `python scripts/check_surface.py --write` after source changes. Review the generated counts before submitting. CI compares the checkout with the committed table. The counts include non-ignored new files locally.

<!-- inventory -->

| Measure | Count |
| --- | ---: |
| Repository files | 563 |
| Runtime source lines | 33,701 |
| All source lines | 60,641 |
| Top-level package modules | 25 |
| Runtime versioned identifiers | 76 |
| Long CLI commands | 34 |
| Public bm routes | 5 |
| Claim operations | 5 |
| mcpfs patches | 7 |
| mcpfs patch lines | 3,509 |

<!-- /inventory -->

Source lines include blank lines and comments in .py, .rs, .pl, .R and .sh files. Runtime covers biomount/ and rust/. The long CLI count includes help and stdio and excludes option spellings. Format counts use distinct versioned identifiers in package sources. Each identifier may occur in several readers.

1. Keep at most 76 runtime identifiers, 25 top-level modules and 34 long CLI commands until the 0.3.0 PyPI release and experimental isolation are both verified.
2. Require every PR check on main, including minimum and current columnar dependencies, OS-specific installations and kernel smoke tests. A cancelled or missing run leaves the gate open. Do not merge.
3. Keep new strategy material in English. The [Chinese manual](zh/manual.md) preserves the former homepage.
4. Keep KVM, omics, Spatial, Seurat, domain evidence, PyO3 and fragility work frozen until the first three release gates pass. Source digests guard against changes across moves.
5. Pair every biological parser or workflow adapter change with a test against unmodified upstream bytes. Record source, license, digest and the behavior exercised. CI can check byte identity. A reviewer must check that the sample covers the actual change.

Local release checks do not establish publication, remote policy enforcement, external model performance, clinical validity or user adoption.

## Command migration

| Development builds | Candidate |
| --- | --- |
| `bm verify report ...` | `bm report verify ...` with `--anchored` for complete structured coverage |
| `bm report build ...` | `bm report build ...` |
| `bm verify SNAPSHOT` | `bm data verify-snapshot SNAPSHOT` |
| `bm admin data ...` | `bm data ...` |
| `bm admin advisory`, `observatory`, `columnar`, `freeze` | `bm data COMMAND ...` |
| `bm claim compile`, `v3`, `draft`, `index`, `lock` | `bm claim COMMAND ...` |
| `bm claim adjudicate`, `cache`, `timeline`, `fragility`, `badge`, `contribute`, `incremental` | `bm exp COMMAND ...` |
| `bm sandbox`, `bm admin domain`, `omics`, `backing`, `mount` | `bm exp COMMAND ...` |
| Other `bm admin ...` | Use the full `biomount ...` maintenance entry point |

`bm exp` is a private opt-in namespace. It accepts only the named experiments in `bm exp --help`. Frozen experimental help may display the old spelling. The full maintenance CLI retains its historical commands for existing scripts. Put global options before the command. Run `bm --mode offline data check` to check the current mode.

## Source layout

Source groups under `biomount/` separate the catalog adapters, analysis readers, claim evidence, feeds, review workflows and service helpers. The package uses a single import path for each module. A grouped source such as `_feeds/watch_vcf.py` still has the canonical name `biomount.watch_vcf`. The private directory names are not import paths. Runtime provenance records the logical filename and refuses duplicate sources. Experimental consumers can explicitly import `biomount.experimental` to see the compatible module aliases.

The frozen sandbox resolves the checkout and backend relative to its own file. Its source remains at the root until that freeze is lifted. Its short command is opt-in. Neither the weekly builder nor the default demo requires KVM or experimental imports.
