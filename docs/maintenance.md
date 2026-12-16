# Release guardrails

Run `python scripts/check_surface.py --write` after source changes. Review the generated counts before submitting. CI compares the checkout with the committed table. The counts include non-ignored new files locally.

<!-- inventory -->

| Measure | Count |
| --- | ---: |
| Repository files | 665 |
| Runtime source lines | 50,598 |
| All source lines | 84,244 |
| Top-level package modules | 25 |
| Runtime versioned identifiers | 76 |
| Long CLI commands | 34 |
| Public bm routes | 5 |
| Claim operations | 5 |
| mcpfs patches | 0 |
| mcpfs patch lines | 0 |

<!-- /inventory -->

Source lines include blank lines and comments in .py, .rs, .pl, .R and .sh files. Runtime covers biomount/ and rust/. The long CLI count includes help and stdio and excludes option spellings. Format counts use distinct versioned identifiers in both runtime trees. Each identifier may occur in several readers.

1. Keep at most 76 runtime identifiers, 25 top-level modules and 34 long CLI commands until the 0.3.0 PyPI release and experimental isolation are both verified.
2. Require every PR check on main, including minimum and current columnar dependencies, OS-specific installations and kernel smoke tests. A missing, failed or cancelled run blocks approval.
3. Keep new strategy material in English. The [Chinese manual](zh/manual.md) preserves the former homepage.
4. Keep KVM, omics, Spatial, Seurat, domain evidence, PyO3 and fragility work frozen until the first three release gates pass. Source digests guard against changes across moves.
5. Pair every biological parser or workflow adapter change with a new or modified test against unmodified upstream bytes. Register source, license and digest in `tests/upstream/sources.tsv`. Use the `upstream` fixture in a top-level test. Run `python scripts/check_surface.py --base HEAD --test-samples` before staging. CI matches each selected test to the pytest results, rejects skipped or unpinned cases and requires coverage of every registered input digest. The comparison ignores changes limited to a test name, file location, whitespace, comments or a docstring. It tracks the known readers and files named for adapters, parsers, providers or supported workflow engines. When introducing a new reader under a different name, add that path to the check. A reviewer must check upstream provenance and whether the sample exercises the change.

Local release checks do not establish publication, remote policy enforcement, external model performance, clinical validity or user adoption.

## First-run checks

`tests/test_english_entry.py` follows local links from the README, checks anchors and requires an explicit language label for historical Chinese material. It exercises the first CLI command, the documented MCP request and the [public practice signature](demo/README.md). After changing the embedded viewer, run `python scripts/signed_demo.py practice.html` in a clean checkout, review the result and update the example and its published digest together.

## Command migration

| Development builds | Candidate |
| --- | --- |
| `bm verify report ...` | `bm report verify ...` requires complete structured coverage by default. Reserve `--legacy-slots` for old field templates |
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

Source groups under `biomount/` separate the catalog adapters, analysis readers, claim evidence, feeds, review workflows and service helpers. The package uses a single import path for each module. A grouped source such as `_feeds/watch_vcf.py` still has the canonical name `biomount.watch_vcf`. The private directory names are not import paths. Runtime provenance records the logical filename and refuses duplicate sources. Experimental modules use a separate package. The core search path excludes the experimental directory. Full execution provenance still covers its source files.

For a private dotted import such as `import biomount.omics`, switch to `import biomount.experimental.omics as omics`. Existing explicit requests such as `from biomount import omics` resolve lazily to the same module as `from biomount.experimental import omics`. New integrations should use the latter. The contribution helper remains available at `biomount.contribution` for the public advisory review path.

The frozen sandbox resolves the checkout and backend relative to its own file. Its source remains at the root until that freeze is lifted. Its short command is opt-in. Neither the weekly builder nor the default demo requires KVM or experimental imports.
