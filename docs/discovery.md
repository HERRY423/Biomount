# Which hypotheses should we reopen?

Run the same five checks on archived ClinVar labels and an nf-core differential expression table. A missing record gains support, a label changes and a third record acquires a conflict. Open the evidence behind each change before deciding which result to pass to another agent.

Use Python 3.9+ from the checkout and a fresh output directory. The first command runs offline with the standard library. The remaining commands use the current checkout installed with `python -m pip install .`.

```sh
python -m examples.discovery.demo --out screen
bm watch --locked screen/biomount.lock --radar --html radar.html
bm trace --locked screen/biomount.lock
```

Open `radar.html` to filter the changed claims or inspect gaps and conflicts. Each row shows the earlier and current readings, the rule and the reasons a receiving agent might block the result.

| Claim | Earlier → later | What to review |
| --- | --- | --- |
| `new-label` | undetermined → supported | Allele 1835039 was absent from the older panel. Its later label matches `Pathogenic` exactly. |
| `aggregate` | undetermined → conflicted | Allele 34339 moved from uncertainty to an explicit aggregate conflict. Read the submissions. |
| `prior-label` | supported → falsified | Allele 19362 moved from `Pathogenic` to `Likely pathogenic`. Only the exact label test failed. |
| `expression` | supported → supported | Both the adjusted probability and fold change pass the thresholds. |
| `insufficient` | undetermined → undetermined | The adjusted probability is missing despite a large fold change. |

The [example](../examples/discovery/demo.py) checks file digests before sealing. It matches GRCh38 rows in the December 2020 and December 2026 extracts by allele, variation, HGNC ID, coordinates and alleles. Absence is relative to the supplied panel. The expression checks reuse one [pinned output](../tests/upstream/sources.tsv) on both sides. These are checks on recorded values. Clinical interpretation and independent replication require separate evidence.

[Rank open checks](planning.md) with `bm gaps --locked screen/biomount.lock` to see how each possible answer changes the affected claims.

## Revisit the complete panel

The [larger exercise](../examples/discovery/panel.py) uses the same frozen extracts and asks a different question. Does a record carry a label in the pathogenic family? It groups three exact pathogenic labels, three exact benign labels and six explicit conflict strings. Other or missing labels remain undetermined. The script writes the full mapping alongside the counts.

```sh
python -m examples.discovery.panel --out labels
bm watch --locked labels/biomount.lock --radar --html labels.html
```

| Earlier state | Now undetermined | Now supported | Now falsified | Now conflicted |
| --- | ---: | ---: | ---: | ---: |
| Undetermined | 255 | 42 | 123 | 79 |
| Supported | 25 | 210 | 1 | 21 |
| Falsified | 2 | 0 | 142 | 11 |
| Conflicted | 4 | 13 | 17 | 114 |

Among 1,059 selected records, 55 gained support under this label rule. Of those, 8 lacked an earlier row, 34 had an earlier row without a decisive label and 13 had an explicit conflict. Another 111 entered conflict. One moved directly from the support group to the refutation group. This exercise contains a selected sample. The counts describe the two extracts and cannot estimate population frequencies or agent accuracy. Keep the outputs away from agents taking the [blind benchmark](bioclaimbench.md).

## Capture a study

```python
import biomount as bm

with bm.session("rna-screen", public=True) as s:
    de = s.bind_table("tests/upstream/treatment_mCherry_hND6_.deseq2.results.tsv",
                      key="gene_id")
    gene = de["ENSMUSG00000076613"]
    s.claim("up", (gene.padj < 0.05) & (gene.log2fc > 1))

review = bm.open_session(s.lock, expect_lock=s.receipt["sha256"])
print(review.rows["up"]["current"])
```

Use parentheses around comparisons. A clean exit seals `biomount.lock` and a hash-chained `.biomount/session.ledger`. Short handles such as `@e1` point into `.biomount/objects`. Keep the hidden directory with the lock and record the SHA-256 separately. Replay checks the archived bytes and reader version. Changing the original file has no effect until you provide a new edition.

Sessions are private by default. `public=True` permits detailed reports, BCR export and handoffs. Use it only for shareable inputs. The Python `bind_table` method archives the whole table even when `where` selects a subset. Use a [projected linked plan](planning.md#select-fields-from-large-sources) for large files. Treat the lock, query responses and archive as sensitive. The local limits are 64 MiB per object, 256 MiB of distinct objects and 4,096 observations. A failed session can leave a working directory without a sealed lock.

- Use `before="previous.tsv"` for two editions, `where={"Assembly": "GRCh38"}` to select a population and `identity=["VariationID", "HGNC_ID"]` to enforce stable identifiers. Duplicate keys within the selection fail. Missing rows and missing cells stay undetermined.
- Set `check_bh=True` only when the selected rows are the complete tested family with both `pvalue` and `padj`. A filtered output with missing adjusted values needs the original family to check the adjustment.
- In a notebook, `s.bind_anndata(adata, columns=["estimate"])` records the selected variable annotations and index. The matrix stays outside the archive. Sample annotations on `axis="obs"` require private mode.
- In a supported tool context, `v = s.query("variant_normalize", variant="11-5227002-T-A", build="GRCh38")` records a structured response. Bind `v.results[0].status == "normalized"` to a claim. The `clinvar` query alias uses the search tool and its existing network policy. A search hit requires identity review.

## Revisit the rules

When a new workflow output arrives, pass it to the existing review from the Python example.

```python
next_review = review.advance("rna-next", {"@e1": {"path": "updated.tsv"}})
print(next_review.radar["events"])
```

The new lock keeps the previous digest, rule graph and selection. The last current table becomes the baseline. Use the same delimiter and provide `observed_on` and `retracted` again when known. Omitted metadata on replacement tables becomes unknown. A workflow can run this step after each successful delivery. The command does not poll external databases.

The graph tracks support and refutation independently. Neither bit means `undetermined`, support alone means `supported`, refutation alone means `falsified` and both mean `conflicted`.

- Combine requirements with `&`, alternatives with `|` and negation with `~`. A failed requirement can falsify a conjunction.
- Use `s.merge(a, b)` only when two observations evaluate **the same proposition**. Opposing observations then yield a conflict. For categorical evidence, `field.classify(supports=["yes"], refutes=["no"], conflicts=["disputed"])` leaves unlisted labels undetermined.
- `now_supported` includes reopened hypotheses. `conflicted` marks newly opposed evidence. `now_false` marks the loss of a previously supported test to refutation. `now_falsified` starts from a gap or conflict. `lost_evidence` marks a move to uncertainty.

Only changed roots produce events. The reverse dependency index propagates changed states in a batch. `visited` counts graph nodes during that propagation. Opening a lock still verifies the input bytes and resolves the leaves. For older public study locks, `bm watch --locked biomount.lock --radar` adds a discovery view while retaining the original proof semantics.

### Quantitative checks

| Expression inside a session | Required evidence |
| --- | --- |
| `s.meta((a.effect, a.se), (b.effect, b.se), minimum=1, max_i2=50)` | Inverse-variance fixed-effect mean above the minimum and I² at most the stated percentage |
| `s.posterior(a.bf, b.bf, prior=.2, minimum=.7)` | Positive Bayes factors and a prior. The posterior must reach the minimum. |
| `s.leave_one_out(a.effect, b.effect, minimum=1)` | Supplied estimates from omission runs must each exceed the minimum. |

Check units, comparability, independence, the choice of prior and whether all omission runs are present. The caller supplies estimates and Bayes factors. These operations provide no clinical classification.

### R and workflows

In R with `jsonlite`, use the same table bridge.

```r
source("biomount/sdk.R")
result <- biomount_table_session("screen-r",
  "tests/upstream/treatment_mCherry_hND6_.deseq2.results.tsv",
  "gene_id", "ENSMUSG00000076613",
  list(list("padj", "<", 0.05), list("log2FoldChange", ">", 1)), public=TRUE)
```

In a Nextflow process, stage a public result as `result.tsv` and keep the whole `screen-flow` directory as output. For pipeline parameters and manuscript links use the [workflow adapter](workflows.md).

```sh
bm lock --session screen-flow --table result.tsv --key gene_id --row ENSMUSG00000076613 \
  --test padj '<' 0.05 --test log2FoldChange '>' 1 --public-table
```

## Write a report

Use [a living Markdown report](living-reports.md) in the current checkout. Bind fields with `@val`, `@table` and `@status`. A second edition updates the values and identifies affected interpretations.

### Replay legacy authenticated spans

Keep the random key with the verifier. Let a writer choose explicit premises such as `{{cite:new-label#1}}`. Run the following commands in a trusted process with the screen created above.

```sh
python -c 'import secrets, os; os.write(os.open(".review-key", os.O_CREAT|os.O_EXCL|os.O_WRONLY, 0o600), secrets.token_bytes(32))'
bm cite --locked screen/biomount.lock --prose --claim new-label --key .review-key --json
printf '%s\n' 'Reopen this record for review. {{cite:new-label#1}}' \
  '⟦hyp:untested|Further submissions might clarify the change.⟧' > draft.md
bm verify --grounded --locked screen/biomount.lock --prose --claim new-label \
  --key .review-key --repair checked.md --html report.html draft.md
```

The host expands explicit placeholders into authenticated identifier, value and verdict spans. Each premise appears once, in order on one line. A changed token or unbound signal produces repair guidance. The [scanner](grounded.md) checks common identifiers, numerical claims and outcome labels. It cannot establish the meaning of surrounding prose. Hypotheses stay on separate lines. Coverage counts authenticated spans only. Open the HTML to follow a value to its evidence or print the page to PDF.

## Hand a claim to another agent

Capture live tool use with `bm --mode offline serve --session capture-dir`. Successful data calls include a handle in `_meta["biomount/evidence"]`. Normal EOF seals a private session. A trusted host can use `s.attach(lock, "@e1", expect_lock=pin)` to reuse a receipt. Private captures stay private. Only the supported Biomount calls inside the session are recorded.

For the public example, supply each host with the study and a separately trusted `PIN` from the original seal. Start the following stdio servers in separate processes. Keep the author endpoint upstream.

```sh
bm serve --locked screen/biomount.lock --expect-lock "$PIN" --author
bm serve --locked screen/biomount.lock --expect-lock "$PIN"
```

The author has `evidence_radar`, `evidence_gaps`, `evidence_triage`, `evidence_envelope`, `report_template`, `repair_report` and `verify_report`. See [agent handoffs](agent-handoff.md) for capture-time confirmation, editable reports and multi-study admission. The receiver exposes only `accept_evidence`. Route incoming envelopes through the host before adding anything to a model context. Release only the accepted result. The same policy is available in Python.

```python
import biomount as bm
from biomount import evidence_bus

sender = bm.open_session("screen/biomount.lock", expect_lock=trusted_pin)
part = evidence_bus.a2a_part(sender.envelope("new-label"))
receiver = bm.open_session("screen/biomount.lock", expect_lock=trusted_pin)
decision = receiver.accept(part, require_status="supported", max_evidence_age_days=30,
                           forbid_retracted=True, forbid_conflicted=True)
print(decision["disposition"], decision["reasons"])
```

The [envelope](../schemas/evidence-envelope.schema.json) binds the claim, observations, lock and BCR statement. The A2A v0.3 DataPart is a transport wrapper. The recipient reconstructs the evidence locally. Its own clock, trust pin and policy control acceptance. Unknown age, unchecked retractions, future dates, gaps and even masked conflicts block by default. The host can set `on_failure="downgrade"` for genuine evidence that fails policy. Tampered envelopes always fail closed.

The demo declares the ClinVar release date and no retracted publication dependency for label-only checks. This metadata is supplied by the host. There is no live retraction lookup. The example ages out after 30 days. The undated expression result stays blocked even when its expression rule passes.

## Export and independently replay

```sh
bm claim --locked screen/biomount.lock --out proof
bm verify --locked screen/biomount.lock --verify proof
bm publish --locked screen/biomount.lock --out crate
bm publish --locked screen/biomount.lock --verify crate
```

These commands write and verify local files. The proof records the full observations and rules. The [BCR](bcr.md) carries paired `support.` and `refute.` predicates per claim. Read both logical bits on each side. The [offline viewer](browser-review.md) reconstructs the four states from complete pairs. Add `--full-graph` both when creating and when verifying a session crate to include the [proof tree](browser-review.md). Linked plans include the tree automatically. Use the study and its trusted digest for full source replay.
