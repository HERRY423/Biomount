# Biomount Claim Receipt 1.0.0

A recipient can tell which claim changed, inspect the exact field on each side and rerun the comparison offline. This local profile has a [JSON Schema for its in-toto statement](../schemas/bcr-v1.schema.json). The predicate URI identifies this contract. Registration with RO-Crate, GA4GH and SchemaStore remains pending.

Keep the original wheel and its trusted digest. Standard snapshot evaluations bind the comparison and claim implementations, with the package version in the RO-Crate metadata.

In the current checkout, new [named and linked sessions](planning.md) identify the session evaluator by its semantic version, executable conformance vectors and mapping to the two claim bits. Moving a parser or rebuilding the package can preserve this identity. A change to the decision contract requires a new version. Live replay still compares every proof file, read receipt, subject digest and statement, including the signature when provided. A cached answer cannot issue or verify a receipt.

The verifier recognizes the original 0.4.0 kernel under matching comparison rules. Historical sessions must also reconstruct the original lock with a known reader. Unknown digests fail verification. Retain the original inputs and independent statement pin for each edition.

## Export and replay

Use the historical ClinVar example with a fresh directory.

~~~sh
bm init demo
bm lock demo
bm publish --locked demo/biomount.lock --out crate
bm publish --locked demo/biomount.lock --verify crate
~~~

Expect one `still_holds` and one `now_false`. Both runs print the same `evaluation_id` and `statement_sha256`. The last run returns `replayed: true`. The command writes only local files. Keep the study's `.review-key` private.

For an existing project, replace `--locked demo/biomount.lock` with `--baseline OLD --current NEW --rules review.claim` or `--workspace PAIR --rules review.claim`. Hand off the two public snapshots separately. The crate includes the compiled graph, so a reviewer can supply `--rules crate/rules.json` and an independently trusted pin.

- `--expect` pins the evaluation, including rule semantics, kernel, evidence and proof. `--expect-statement` pins the entire statement, including metadata and any OpenSSH principal.
- `--date YYYY-MM-DD` fixes the crate date. Creation defaults to the current UTC date. Replay uses the recorded date unless the recipient supplies one. This is the publisher's assertion. A trusted timestamp needs separate evidence.
- Public receipts include claim labels, observed values and record paths. Creation rejects private and sample-derived projects. Check source licenses before sharing.

## Interchange contract

The crate is a flat directory. Replay compares its exact file inventory and every byte against newly verified snapshots and a freshly evaluated [v3 graph](claims-v3.md). A difference stops verification. A successful replay can include false and unknown claims. Read `summary` for the scientific outcomes.

| Member | Meaning |
| --- | --- |
| `rules.json` | Executable v3 graph. The rule digest uses compact canonical JSON. |
| `claims.json` | Evaluation ID, shared proof tree, status, unresolved leaves and witnesses per root. |
| `baseline.reads.json`, `current.reads.json` | Each claim’s citations point to selections covered by the statement. A selection binds a snapshot record, field or table key, version context and payload digest. Incomplete roots have no citations. |
| `dependencies.json` | All paths used for invalidation, including branches outside the shortest witness. |
| `ro-crate-metadata.json` | JSON-LD graph under [RO-Crate 1.1](https://www.researchobject.org/ro-crate/1.1/). |
| `statement.json` | [in-toto Statement v1](https://github.com/in-toto/attestation/blob/main/spec/v1/statement.md) with predicate type `https://biomount.dev/claim/v1`. Its subjects cover the six files above in filename order. |
| `statement.sig` | Present only with an OpenSSH principal. The detached signature covers the statement through a domain-separated digest. |

Every subject digest is lowercase SHA-256 over the exact member bytes. Emit JSON as UTF-8 with sorted object keys, literal Unicode, two-space indentation, LF line endings and one final newline. Semantic digests such as `rules_sha256` instead use compact sorted JSON with no final newline. The reference encoder uses Python's finite number rendering. A JSON Schema check validates shape. Replay verifies the digests, bindings, witness logic and counts.

### Workflow and identifier mapping

The [Workflow Run RO-Crate](https://www.researchobject.org/workflow-run-crate/) mapping treats the claim graph as the executable workflow. Its two snapshot inputs and four evidence outputs have reciprocal `FormalParameter` links. `#evaluation` is both a `CreateAction` and a [PROV-O](https://www.w3.org/TR/prov-o/) activity. It uses the graph and both snapshot entities, runs under the Biomount software agent and generates each proof file. Upstream read alignment or statistical computation belongs to a separate workflow.

`predicate.references` indexes resolved leaves by baseline context. When available, use the [GA4GH VRS](https://vrs.ga4gh.org/) allele identifier `ga4gh:VA.…` and [refget](https://samtools.github.io/hts-specs/refget.html) sequence digest `ga4gh:SQ.…` from the verified selection. A ClinVar VariationID alone only supplies a `clinvar:` reference. Missing allele identities stay absent. Additional [Bioregistry](https://bioregistry.io/) CURIEs use `hgnc:`, `ensembl:` and `pubmed:`. The read sets preserve original versioned identifiers.

For [VA-Spec](https://va-spec.ga4gh.org/) consumers, the VRS allele identifies the subject variant, the graph represents the proposition, and each cited read supplies evidence for a premise. The status describes change across two releases. A separate domain mapping must establish clinical assertion type, direction and strength before constructing a VA-Spec statement.

## Authenticate a receipt

For local OpenSSH use, generate with `--identity reviewer@example.org --key KEY` and replay with `--identity reviewer@example.org --allowed-signers TRUSTED_FILE`. Provision the principal and signer file independently. The signed bytes encode `namespace` equal to `biomount-claim-bcr-v1`, `identity` equal to the principal and `sha256` equal to the statement digest. Use the same namespace for OpenSSH. The issuer's identity is separate from human endorsement of a claim.

For a GitHub Actions publisher using Sigstore, sign the exact unsigned crate's `statement.json` as a blob in the authorized publishing workflow. Keep the Cosign bundle and trusted root outside the crate. A recipient with Cosign 3 can run this offline.

~~~sh
bm publish --locked demo/biomount.lock --verify crate \
  --sigstore-bundle statement.sigstore.json --trusted-root /etc/biomount/trusted_root.json \
  --certificate-identity 'https://github.com/OWNER/REPO/.github/workflows/proof.yml@refs/heads/main'
~~~

Set the exact workflow identity out of band. Verification requires a Rekor checkpoint, the GitHub Actions OIDC issuer and the recipient's root. It rejects mixed signature modes. Always require the chosen trust options when publisher identity matters. A bare replay establishes consistency with the inputs supplied by the reviewer. No signing service, public log or registry is contacted during replay.
