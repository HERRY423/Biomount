# Review signed updates for a paper

A [weekly candidate](observatory-weekly.md) combines ClinVar, HGNC, MANE and Crossref Retraction Watch. The [protected publisher](observatory-publishing.md) handles official GitHub, GHCR and Sigstore delivery. The [offline reviewer](../scripts/public_feed.py) can stage an OCI copy or prepare local issue drafts for a manuscript. Publication, repository writes and a DOI request remain separate decisions.

## Check a signed candidate and stage an OCI copy

Use the checkout, the columnar extra, Cosign 3 and an independent trust root. Supply a signed, extracted weekly release containing the manifest, embedded Sigstore bundle and declared objects. Use the independently reviewed release ID. Both operations require the current notices table and ClinVar allele projection. The default age limit is 14 days. Future observations always fail.

```bash
feed=(--release "$WEEK" --expect "$RELEASE_ID" --trusted-root "$TRUSTED_ROOT")
python -m scripts.public_feed pack "${feed[@]}" --out review-copy
oras resolve --oci-layout review-copy/layout:review
```

The local OCI image layout holds one layer per manifest, signature and Parquet shard. Copy the reviewed digest from `deposit-draft.json` separately. Local review labels change the OCI digest relative to the publisher's layout. The signed manifest identifies the same release. The signature covers the manifest and its object commitments. It does not authenticate the transport metadata. Check source rights, attribution, creators and publication date before preparing a Zenodo deposit. The draft has no DOI and never sends a request.

A team with its own protected signing keys may replace `--trusted-root` with `--signature manifest.sig --identity NAME --allowed-signers FILE`. The signature must use Biomount's OpenSSH `observatory` purpose. Keep `manifest.sig` outside the candidate directory, including after OCI extraction. Provision signer trust independently. OpenSSH copies carry the `openssh-local` label. Use `--exercise` only to admit signed sample data in tests. Self-issued exercise signatures do not establish the GitHub publisher's identity.

## Prepare one draft per newly false rule

Bind exact paper lines and outputs using `bm claim lock`. Keep this line map in `paper.lock` alongside the separate study file `biomount.lock` from `bm lock`. Preserve its `lock_id` and the evaluation ID from a separate [paper replay](living-paper.md). For a line that mentions VCV000598618 and a rule named `stars`, an example binding is shown below.

```bash
bm claim lock paper.md --bind stars 1 VCV000598618 Figure-2 --out paper.lock
python -m scripts.public_feed issues "${feed[@]}" \
  --paper paper.md --lock paper.lock --expect-lock "$LOCK_ID" \
  --baseline before --current after --rules results.claim \
  --expect-evaluation "$EVALUATION_ID" --out private-drafts
```

The reviewer verifies all signed shards before reading study inputs. It replays the public snapshots and intersects three checks.

1. A signed advisory selects the rule on the frozen baseline.
2. The same advisory matches a locked manuscript reference for that rule.
3. Local evaluation proves the rule was true before the update and is now false.

A lead alone cannot invalidate a conclusion. An empty directory can signal missing coverage. Review the returned status counts and unresolved dependencies. For each qualifying claim the JSON draft includes a Mermaid diagram and all matching output labels. Labels describe declared dependencies. They do not authenticate a figure's bytes or establish causation. Keep drafts private. Replaying the same release, lock, evaluation and claim yields the same key across new directories.

## Review an optional delivery plan

Run the [delivery helper](../scripts/review_delivery.py) with a full Sigstore release. The default invocation verifies the evidence again offline, prints the exact proposed destination, titles, bodies and approval digest, and sends nothing.

```bash
python -m scripts.review_delivery "${feed[@]}" --repository OWNER/REPOSITORY \
  --paper paper.md --lock paper.lock --expect-lock "$LOCK_ID" \
  --baseline before --current after --rules results.claim \
  --expect-evaluation "$EVALUATION_ID"
```

Check that every label, reference and figure name can be disclosed to that repository. Sending requires separate authorization, `BIOMOUNT_MODE=open`, an authenticated GitHub CLI and the exact reviewed digest supplied via `--approve`. The helper rebuilds the plan, accepts at most twenty issues and skips markers already present in open or closed issues. Serialize deliveries for a given repository. Concurrent processes could both see a missing marker. The weekly candidate workflow never invokes the sender.

## Rehearse offline

```bash
python examples/observatory/demo.py --work "$(mktemp -d)/exercise"
python -m pytest -q tests/test_public_feed_review.py tests/test_paper_action.py
```

The tests use a real archived APP record, a temporary OpenSSH key and a synthetic retraction control. They check signature refusal, deterministic replay, output pairing and isolation from the manuscript's Python import path. Additional providers require pinned samples, reviewed field contracts and license clearance before they can appear in this four-source feed.

## Provider review gates

Only the four filenames below enter the weekly builder. For each, review the exact release and source terms, required credits, projected fields and redistribution rights before enabling a candidate job. The [source table](observatory-sources.md) lists the supported keys. Every other row uses a separate local directory `private/PROVIDER/VERSION/` and remains excluded from the signed feed. Review both the provider and any third-party material in the selected release. These are review tasks, not legal conclusions.

| Source or local provider code | Weekly file or local input | Required review before any sharing |
| --- | --- | --- |
| ClinVar | `clinvar.xml.gz` | Check NCBI policy and depositor restrictions. Exclude individual submissions and free text. |
| MANE | `mane.txt.gz` | Identify release and credit NCBI and EMBL-EBI. |
| HGNC | `hgnc.tsv` | Keep approved identifiers, attribution and release. |
| Crossref Retraction Watch | `retractions.csv` | Review export terms and credit. Keep event IDs, links, type and date. |
| `gnomad` | Sites slice | Review database licensing, derived-database obligations and population scope. |
| `gencode` | GTF | Check assembly, annotation release, attribution and imported features. |
| `ensembl` | Annotation table | Verify source-specific rights for imported annotations and cache version. |
| `uniprot` | Entry export | Check attribution, accession, release and modifications. |
| `reactome` | Pathway export | Distinguish pathway data from graphics and external references. |
| `go` | Ontology or annotations | Check GO Consortium and annotation-provider terms separately. |
| `hpo` | Terms or associations | Review the ontology and disease annotation terms separately. |
| `mondo` | Terms or mappings | Check ontology attribution and restrictions on imported mappings. |
| `civic` | Assertion export | Check release terms and exclude third-party article text. |
| `pharmgkb` | Authorized export | Obtain permission for the intended audience and use. |
| `cpic` | Guideline table | Check guideline, publisher and embedded source rights separately. |

Keep one locally authorized file named `source`, a UTF-8 row schema named `schema.json` and the applicable license record named `terms.txt` in each additional provider directory. Obtain all three SHA-256 pins separately. For example, to verify a gnomAD export locally, run the [intake checker](../integrations/observatory/intake.py) in a private workspace.

```bash
python -I -S integrations/observatory/intake.py gnomad "$VERSION" "private/gnomad/$VERSION" \
  --data-sha256 "$DATA_PIN" --schema-sha256 "$SCHEMA_PIN" --terms-sha256 "$TERMS_PIN"
```

The checker emits local fingerprints and sizes only. It checks the schema envelope for an object with named properties. It never reads biological rows into the evidence catalog or grants sharing rights. Treat fingerprints as sensitive metadata. Promotion requires source-specific parsing, pinned upstream fixtures, identity and missingness checks, release continuity tests, licensing review and an explicit update to the publisher and all readers.
