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

Each command in the pack namespace checks the [local registry](../packs/registry.json), verifies the pack bytes, validates the field list and v3 graph, then evaluates both pinned snapshots. It checks the resulting proof and read receipts against every expected claim status. A missing field or unresolved outcome blocks installation. Success writes only the reviewed v3 graph into a **new file**. Keep the JSON printed by install to link its pack SHA-256 and rules SHA-256 to your run.

The registry lives alongside the checkout. In a different working directory, pass `--registry /path/to/packs/registry.json`. Choose an independent SHA-256 pin when receiving material from another party. Anyone replacing both registry and pack could otherwise change the declared expectations. A passing check establishes agreement with a specific historical pair. New cohorts and releases need their own evaluation.

## Contribute a rule

1. Start with an explicit record, selector, field and threshold. Choose a public, redistributable pair of historic revisions. Document the provider, both revisions, extraction and licensing. Keep all patient data and credentials out of the submission.
2. Place a data-only JSON object at `packs/NAMESPACE/NAME/MAJOR.MINOR.PATCH.json`. Use the example's seven keys, sorted distinct fields, accountable maintainer handles, two ordered snapshot IDs, and an expected status for every claim ID. Give the baseline and current observations independent review. Include a counterexample and stable control where available.
3. Register the exact file's SHA-256 and version. Preserve LF line endings. The reviewer supplies `--fixture DIRECTORY` containing `baseline/` and `current/` for other public studies. Omitting it selects the package's digest-pinned BRAF exercise. Paths and executable hooks in a pack are rejected.
4. Adapt the [CI template](../packs/claim-pack-ci.yml) with the reviewed name and independent pin. Keep changes to old versions out of the PR. Ask a project reviewer outside the author group to check the selected records, test coverage, scientific wording and provenance before accepting a change. The template is available for local adoption.

## Version and retirement policy

Change the major version for threshold changes, different selectors, renamed outputs or altered decisions. Additive independent claims use a minor release. A patch can correct documentation or contact information while preserving the graph. Keep each released file immutable and update the registry pointer for new installs. Preserve the old registry revision for replay. Setting `deprecated` to true keeps lint available and blocks fresh installs. Record the reason and a supported successor in the change. The current registry is a local pilot with one pack.
