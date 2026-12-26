# Find the paragraphs that need another look

Already have prose and local evidence files? [Review the original text](report-review.md) with the 0.5.0 checkout. The template workflow below is for deliberately bound public reports.

One ClinVar record gained a review star. Which sentences depend on the old count? The offline example updates five paragraphs and asks for a decision on only two. It also checks a separate, unchanged expression table from nf-core.

The [0.4.1 wheel](quickstart.md#using-a-released-wheel) includes the report commands. Run the example scripts from the checkout.

## Run the archived example

Use a new output directory at the repository root. The standard library is sufficient.

```bash
python -m examples.discovery.living --out note
```

Open `note/original/report.md`, `note/revised/report.md` and `note/revised/report.json`. Compare versions `VCV000598618.1` and `VCV000598618.10` of the [archived public record](https://www.ncbi.nlm.nih.gov/clinvar/variation/598618/).

| Paragraphs | What changed | What to do |
| --- | --- | --- |
| 3, 6, 7 | The review rating rose from 1 to 2, the submitter count rose from 1 to 3, and the evaluation date changed | The compiler has updated the fields and table |
| 4, 11 | `below_two` changed from `supported` to `falsified`, an event named `now_false` | Read the two sentences and revise the interpretation |
| Other 13 | No bound output changed | Keep the existing text |

The revised file is a working draft. In paragraph 4 the old sentence is still visible beside the new `falsified` label. The author decides how to change that sentence. The program does not send text to a model.

To reproduce the comparison from the two saved locks, use the pins recorded when the example ran. In production, keep the expected digests in a separate trusted location.

```bash
previous=$(python -c 'import json; print(json.load(open("note/sources.json"))["previous_pin"])')
current=$(python -c 'import json; print(json.load(open("note/sources.json"))["expect_lock"])')
python -m biomount report compile --locked note/second/biomount.lock --expect-lock "$current" \
  --previous-lock note/first/biomount.lock --previous-pin "$previous" \
  --template note/template.md --bindings note/bindings.json --verify note/revised
```

Replace `--verify note/revised` with `--out new-report` to write a fresh pair of files. Verification recompiles the template and compares both files byte for byte. A successful result applies to the supplied template and the bound measurements. The report sets `narrative_verified` to `false` even after successful replay.

## Write a template

```markdown
Figure 1. DESeq2 reported an adjusted p-value of @val:adjusted.

@table:top_de

The joint test requires an effect above one and an adjusted p-value below 0.05 (@status:de_signal).
```

An unambiguous single-observation claim can serve directly as a value handle. For a compound claim, specify its measured column in a binding file. Matching by `row`, `handle` or exact `path` can disambiguate repeated column names. Table cells accept text labels and explicit value or status handles.

```json
{
  "values": {
    "adjusted": {"claim":"de_signal", "column":"padj"},
    "effect": {"claim":"de_signal", "column":"log2FoldChange"}
  },
  "tables": {
    "top_de": [
      {"Gene":"ENSMUSG00000076613", "Adjusted p":"@val:adjusted", "Effect":"@val:effect"}
    ]
  }
}
```

Use `"statuses":{"short":"claim.name"}` to alias a status. Use a backslash before the at sign to quote a literal placeholder. Every handle must resolve. Missing measurements render as `NA`. The sidecar preserves the observation receipt, claim root or table digest. Table labels and headings remain author text.

Blank lines separate paragraphs. For stable paragraph IDs or a paragraph with an implicit interpretation, pass `--ast` with a JSON template.

```json
{
  "paragraphs": [
    {"id":"rating", "text":"The review score is @val:below_two."},
    {"id":"queue", "text":"Keep the record in the low-review queue.", "depends":["below_two"]}
  ]
}
```

An inline `@status` or explicit `depends` records an interpretation. A value or a table alone can update without invalidating the surrounding argument. Mark any other interpretation explicitly. Free prose may contain numbers, Markdown links, abbreviations and hypotheses. The advisory highlights possible unbound measurements, causal or therapeutic language and inconsistent status words, with line, phrase and candidate handles. For a named equality with one matching local value, it checks the stated measurement at its displayed precision. It leaves ambiguous matches and thresholds as suggestions. An empty advisory has no bearing on the accuracy of free text. An entirely unbound draft carries `assurance=no_bound_slots`. Render Markdown from trusted authors with a sanitizing viewer.

## Update from Python

```python
import biomount as bm

a = bm.open_session("note/first/biomount.lock", expect_lock=previous)
b = bm.open_session("note/second/biomount.lock", expect_lock=current)
first = a.report("Review score @val:below_two\n\nCheck the queue (@status:below_two).")
next_draft = first.advance(b)
print(next_draft.markdown)
print(next_draft.narrative_invalidation_diff)
```

Each call to `advance` reports newly changed interpretations in `narrative_invalidation_diff`. The `pending_review` array keeps unresolved paragraph numbers across in-memory refreshes, even if a subsequent comparison has no changes. Compile an edited template against the approved edition to start a fresh chain. When using the CLI, retain the last author-reviewed lock as `--previous-lock` until the edit is complete.

Opening a session reads and verifies its bytes. Keep the resulting objects immutable. An update reuses the parsed template and unchanged blocks, checks the declared rules and observation identities, and recomputes the affected blocks in memory. A changed rule, selector, assembly or design requires an explicit new binding. Read and verify external locks before measuring the update. For existing HMAC text, use the [legacy span verifier](grounded.md).

## Combine sources with Code Mode

```sh
bm --mode offline serve --profile note/host.json
```

The default tool list contains two tools. Call `schema_search` with `{"domain":"all"}` to discover enabled operations or a name such as `batch` for usage. Call `epistemic_exec` with the contents of `note/program.json` or this shorter program.

```json
{
  "script": [
    {"op":"tables"},
    {"op":"batch","table":"@e2","bh":true,"limit":3,
     "rule":["all",["<","padj",0.05],[">","log2fc",1]]},
    {"op":"report","template":"Figure 1. The old criterion is @status:below_two."}
  ]
}
```

Read `structuredContent.results` in statement order. Pass `include_markdown:false` on a report statement to return the review list without the document body. Use `schema_search` with an operation name for its JSON schema. Field searches support `search` and `offset`. Follow `next_offset` for more matches. The expression table has 982 rows, 960 tested pairs and 22 records missing both probabilities. A batch compares the union of row IDs, checks matched identities, counts both directions of change and returns a digest plus bounded examples. It creates no per-row proof files. To reproduce a specific row independently, keep the original source lock and rule. An explicitly public table can be bound in a batch without first materializing individual claims.

Programs contain up to 15 JSON statements and four large scans. Available operators include `all`, `any`, `not`, `merge`, comparisons, `in`, `between` and `labels`. Statements have no interpreter, SQL access or file-opening operation. The process owner supplies all grants. Keep the host profile outside the agent's write permissions. Paths in a profile are relative to that file.

| Host options with `bm serve --code` | JSON profile keys | Available operations |
| --- | --- | --- |
| `--lookup` | `lookup` | `lookup` with a permitted tool name and arguments under the selected mount policy |
| `--session DIR` | `session` | Private capture, `fields` search across paths and `propose` through a confirmation form |
| `--locked FILE --expect-lock PIN` | `locked`, `expect_lock` | `tables`, `batch`, `assess` and, with claims, `claims`, `report`, `triage` and legacy `envelope` |
| `--previous-lock FILE --previous-pin PIN` | `previous_lock`, `previous_pin` | Compare the previous edition during `report` |
| `--workspace DIR --report-rules FILE` | `workspace`, `report_rules` | `workspace` operations discovered with `workspace/NAME` |
| `--evidence-cache DB --expect-snapshot ID --expect-lock PIN` | `evidence_cache`, `expect_snapshot`, `expect_lock` | `query` and `triage` from the [pinned preflight cache](planning.md) |
| `--receiver FILE` | `receiver` | [Signed A2A reception](signed-facts.md), current decisions and conflicts |
| `--require-claim ID` | `require_claim` as a list | `accept` for the legacy envelope tied to a local lock |
| `--connect-daemon DIR` | `connect_daemon` | `daemon` reads an authenticated local biomountd resource by URI |
| `--http-config FILE` | `http_config` | [OAuth-protected Streamable HTTP](mcp-agent.md) for public verification |

Add `--code` when combining flags. Older specialized command lines, `--classic` and `--full-catalog` keep their dedicated catalogs. A write, approval or delivery must be the only statement in a synchronous call. Slow reads support progress and negotiated MCP Tasks on stdio. An HTTP reader cannot obtain local lookup, capture, daemon access or interactive draft approval.

## Gate the study before publication

Use `check_bh=True` when binding the complete declared family. The check propagates printed precision through the BH minimum. Coarse columns retain strict comparison. Explicit `cook_outlier` and `independent_filter` flags can identify exclusions. Two missing probabilities alone leave the cause unknown. A raw p-value without an adjusted value needs a documented filtering flag for this check. The check cannot discover rows omitted before capture.

```python
with bm.session("design", root="study") as s:
    units = s.bind_table("units.tsv", key="sample")
    left = s.bind_table("deseq.tsv", key="gene", check_bh=True)
    right = s.bind_table("edger.tsv", key="gene")
    s.require_replication(units, donor="donor", condition="arm", model="independent")
    s.require_concordance(left, right, right_effect="logFC", right_adjusted="FDR")
    s.claim("up", left["KRAS"].log2fc > 1)
```

Independent and pseudobulk models flag repeated units and unmodeled pairing. For a fixed donor effect, `donor_blocked` checks whether shared donors connect all conditions. In a fully confounded design, additional cells from the same donors cannot connect the arms. These are checks of declared units and labels. They cannot verify a model fit. Match contrasts and orientation before comparing engines. Different declared contrasts or row identities block comparison. Shared, significant results in opposite directions block the lock. A successful gated batch binds the checks and both editions to its digest. Zero comparable results also block it.

A linked study can include the same `checks` array using table aliases. In Code Mode, `assess` previews checks using public handles. A `checks` array inside `batch` blocks that result if either edition fails. Keep donor-level tables private. The [projection workflow](signed-facts.md#review-a-private-capture) can release individually approved scalar measurements.
