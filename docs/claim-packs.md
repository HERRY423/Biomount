# Replay a Claim Pack before installing its rules

The [review-stars pack](../packs/clinvar/review-stars/1.0.0.json) checks two statements about a single BRAF record. ClinVar VCV000598618 moved from revision 1 to revision 10. The review level rose from one star to two. The claim “below two” failed. “At least one” still held.

From a checkout, run the following commands with fresh output paths.

```sh
bm pack lint clinvar/review-stars
bm pack install clinvar/review-stars --out review-stars.json \
  --sha256 e9301dd731a861947c3fd210c94ec732858ce977c4fd5a9795fec53d826050da
bm init pair
bm claim --baseline pair/baseline --current pair/current --rules review-stars.json --out evaluation
```

For this historical pack each command checks the [local registry](../packs/registry.json), verifies the pack bytes, validates the field list and v3 graph, then evaluates both pinned evidence inputs. It checks the resulting proof and read receipts against every expected claim status. A missing field or unresolved outcome blocks installation. Success writes only the reviewed v3 graph into a **new file**. Keep the JSON printed by install to link its pack SHA-256 and rules SHA-256 to your run.

The registry lives alongside the checkout. In a different working directory, pass `--registry /path/to/packs/registry.json`. Choose an independent SHA-256 pin when receiving material from another party. Anyone replacing both registry and pack could otherwise change the declared expectations. A passing check establishes agreement with a specific fixture pair. New cohorts and releases need their own evaluation.

## Use another row

The [registry](../packs/registry.json) contains five classic graphs and five linked plans. The classic graphs include the two historical ClinVar packs `clinvar/review-stars` and `clinvar/uncertain`. The remaining three ship with small synthetic before and after tables that exercise the rules.

| Pack | Inputs to supply |
| --- | --- |
| `rnaseq/upregulated` | Gene ID, reported adjusted probability and log fold change |
| `rnaseq/robust-de` | Gene ID, reported effect and adjusted values, edgeR, donor count and leave-one-out summaries |
| `variant/frequency-filter` | Variant key, reported frequency, allele number and filter status |

Run `bm pack install rnaseq/upregulated --out up.json` in the checkout. Replace the two `--test` arguments in the [table example](workflows.md) with `--rules /absolute/path/to/up.json` and bind the claim as `upregulated` instead of `result`. The lock binds `@row` to the requested key value. Inspect the exact field names and cutoffs in the installed graph. The checks compare supplied summaries. The workflow producing those summaries remains responsible for the model, donor independence and leave-one-out fits.

## Generate a linked plan

Run `bm pack install target/validation-dossier --row Target-A --out plan.json` in the checkout. Review the generated private [plan](planning.md) and the example columns in the pack's `controls`. Supply `evidence.tsv` with `item_id` and the referenced fields. For a BH check supply `family.txt` with every tested identifier, one per line. Move the inputs and recipe to a fresh directory and run `bm lock --root DIRECTORY --plan plan.json`. Check permissions and consent before choosing a public plan.

| Linked template | What the control checks |
| --- | --- |
| `acmg/clingen-bayesian` | A declared prior and supplied independent likelihood ratios. Clinical interpretation needs separately calibrated evidence and expert review. |
| `rnaseq/donor-review` | A declared BH family, sign agreement, reported donor count and supplied omission summaries |
| `target/validation-dossier` | Completeness and status flags of supplied target records |
| `paper/retraction-shield` | Supplied citation, identifier and variant status flags |
| `protein/design-evidence` | Ranges and completeness of reported prediction metrics and validation records |

These templates run positive and negative synthetic controls through the linked reader before installation. Thresholds are examples. Supply dated source records and justify the cutoffs for your study. The templates do no external lookup, clinical grading or model fitting.

## Contribute a rule

1. Start with an explicit record, selector, field and threshold. Choose a public, redistributable pair of historic revisions. Document the provider, both revisions, extraction and licensing. Keep all patient data and credentials out of the submission.
2. Place a data-only JSON object at `packs/NAMESPACE/NAME/MAJOR.MINOR.PATCH.json`. Use the example's seven keys, sorted distinct fields, accountable maintainer handles, two ordered snapshot IDs, and an expected status for every claim ID. Give the baseline and current observations independent review. Include a counterexample and stable control where available.
3. Register the exact file's SHA-256 and version. Preserve LF line endings. The reviewer supplies `--fixture DIRECTORY` containing `baseline/` and `current/` for other public studies. Omitting it selects the package's digest-pinned BRAF exercise. Paths and executable hooks in a pack are rejected.
4. Adapt the [CI template](../packs/claim-pack-ci.yml) with the reviewed name and independent pin. Keep changes to old versions out of the PR. Ask a project reviewer outside the author group to check the selected records, test coverage, scientific wording and provenance before accepting a change. The template is available for local adoption.

## Version and retirement policy

Change the major version for threshold changes, different selectors, renamed outputs or altered decisions. Additive independent claims use a minor release. A patch can correct documentation or contact information while preserving the graph. Keep each released file immutable and update the registry pointer for new installs. Preserve the old registry revision for replay. Setting `deprecated` to true keeps lint available and blocks fresh installs. Record the reason and a supported successor in the change. The registry is local and data-only.
