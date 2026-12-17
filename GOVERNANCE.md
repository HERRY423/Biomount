# Project decisions

The repository owner administers releases, access and the merge queue. Reviewers can volunteer on public issues. A handle listed in a Claim Pack identifies a contact for its scientific contract. Listing a handle requires consent and confers no repository privileges.

## How decisions are made

- Contributors describe the evidence, the proposed behavior and its effect on old receipts in a public issue or pull request. Use the [private contact process](SECURITY.md) for sensitive matters.
- For a change to interpretation, identity, signing, permissions or a pack contract, seek review by someone independent of the author. Record any conflicts. If no independent reviewer is available, keep the change in draft.
- The owner records the decision and rationale on the proposal after reviewing the evidence and [required checks](docs/maintenance.md). A failing or missing required check blocks merge. For reconsideration, link new evidence to the original decision.
- Maintainer nominations should name the scope, prior reviews and the nominee's consent. The owner records appointment and departure on the nomination. Remove access when a role ends. Announce any open review session with an agenda and a public summary.

## Pack lifecycle

Use semantic versions. A change to rule meaning, required fields or expected decisions needs a major version. Compatible additions use a minor version. Corrections that preserve outcomes use a patch version. Keep published version files immutable and pin each registry update to its exact digest.

For a withdrawn pack, set `deprecated` in the registry. Document the affected versions, reason and replacement or absence of one in the PR. Preserve historical fixtures where licensing allows. Lint remains available for review. New installations of a deprecated entry are blocked. Reviewers check licenses, field identity, both historical outcomes and the missing-evidence test before recommending a replacement.
