# Hand off evidence between agents

[Exchange portable signed facts](signed-facts.md) for agents with separate storage. The lock-bound workflow below remains available for a recipient that already holds the same material.

A notebook finds a signal. A writer quotes it. Can a second agent use it? In this offline exercise the quoted numbers pass verification, but the receiver withholds the result because the source has no observation date or retraction check.

## Run the exercise

From a checkout with Python 3.9 or newer, choose a fresh output directory.

```sh
python -m examples.agent_handoff --out handoff
```

Open `handoff/rna/review.html` and click the adjusted p-value to find the column, row, test and source digest. The [pinned nf-core test table](../tests/upstream/treatment_mCherry_hND6_.deseq2.results.tsv) has a missing adjustment on another row. That check remains `undetermined`. Each row compares the same archive to itself. Inspect `handoff/decisions.json` for the separate admission decision.

| Case | What reaches the downstream callback |
| --- | --- |
| Two dated, synthetic controls with the expected identifiers | Both reconstructed envelopes together |
| Unchecked public result combined with a valid control | Nothing. The host sees an unverified hypothesis. |
| Incomplete measurement, missing member, duplicate, substituted claim or extra text | Nothing. The host sees a refusal. |

The [exercise](../examples/agent_handoff.py) simulates local confirmation. Only the controls use a generated date and simulated retraction metadata. The drill prints no keys. Install `.[pdf]` with system Pango support and add `--pdf` for linked PDFs.

## Capture a working table

In a notebook, install `.[frames]` for pandas. The following code keeps the study private. It archives the source once and links the original frame to a short handle. A reviewer can inspect the archived observations before registering the rule.

```python
import json
import biomount as bm

with bm.session("screen-review") as s:
    frame = s.read_table("tests/upstream/treatment_mCherry_hND6_.deseq2.results.tsv",
                         key="gene_id")
    source = s.evidence(frame)
    row = "ENSMUSG00000076613"
    print(s.fields(source.handle, row=row))
    gene = source[row]
    preview = s.propose("signal", (gene.padj < 0.05) & (gene.log2FoldChange > 1))
    print(json.dumps(preview, indent=2))
    approved = input("Paste the reviewed proposal SHA-256, or leave empty to skip. ").strip()
    if approved:
        s.confirm(preview, expect_proposal=approved)

print(s.receipt["sha256"])
```

For a standard-library workflow use `source = s.bind_table(path, key="gene_id")` directly. See [data selection and sensitivity](discovery.md) for AnnData, Nextflow and tool queries. A session captures supported Biomount calls. It does not instrument arbitrary notebook code. The archive contains the full source, including rows excluded by filters. Keep the entire session directory protected.

Editing the working frame leaves the receipt tied to the original bytes. Save a derived result as a separate table and bind it before claiming anything about it. A copy or a frame from another session has no binding. On confirmation the host reparses the ledger and reconstructs the proposed graph, source receipts, measurements and verdict. A modified preview or changed archive fails. `s.claim` remains available for rules that need no review. A new edition needs its own confirmation.

For R with `jsonlite`, preview the same table in a temporary directory. Enter the reviewed digest at the prompt to seal a fresh edition.

```r
source("biomount/sdk.R")
args <- list("screen-r", "tests/upstream/treatment_mCherry_hND6_.deseq2.results.tsv",
             "gene_id", "ENSMUSG00000076613",
             list(list("padj", "<", 0.05), list("log2FoldChange", ">", 1)))
draft <- do.call(biomount_propose_table, args)
print(draft)
pin <- readline("Reviewed digest (empty to skip) ")
if (nzchar(pin)) {
  args$expect_proposal <- pin
  do.call(biomount_table_session, args)
}
```

## Ask for confirmation over MCP

Start `bm --mode offline serve --session capture-dir` over stdio. In this private session the client can use two extra tools.

1. Call `variant_normalize` with `{"variant":"11-5227002-T-A","build":"GRCh38"}`. Read `_meta["biomount/evidence"].handle`.
2. Call `session_fields` with `{"handle":"@e1"}` using the returned handle. Find `["results",0,"status"]` and copy its opaque `field` digest. Follow `next_offset` for another page of up to 24 fields.
3. Call `propose_claim` with the argument shape below. Substitute the digest. Include the page's `offset` in each test if using later pages. Use up to eight tests joined by `all`, `any` or `merge`. Reserve `merge` for observations of the same proposition.

```json
{
  "id": "normalized",
  "tests": [{"handle": "@e1", "field": "<field digest>", "op": "==", "value": "normalized"}],
  "join": "all"
}
```

A form-capable client sees the selections, observed and expected values, outcome and digest. Only a matching acceptance with `confirm: true` registers the rule. Without form support the response is a preview. Decline, cancellation and timeout do not register a claim. Normal EOF seals the private lock. The confirmation records the local action and channel. It cannot authenticate a human or make the session public.

## Write and check a report

Use the public synthetic study generated above. Let the writer edit `template.md` with a text editor. Keep the random 32-byte key in the trusted process. This example creates a fresh key and new output files.

```sh
python -c 'import os,secrets; os.write(os.open(".handoff-key",os.O_CREAT|os.O_EXCL|os.O_WRONLY,0o600),secrets.token_bytes(32))'
bm verify --locked handoff/lab/biomount.lock --claim cutoff --grounded --prose \
  --key .handoff-key --repair checked.md --html checked.html handoff/lab/template.md
```

Add `--pdf checked.pdf` with the optional print engine. Each linked span opens the relevant source card. Select identifiers from `bm cite --locked handoff/lab/biomount.lock --key .handoff-key --claim cutoff --prose --json`. Use one of the following forms once per premise, on one physical line.

```text
{{cite:cutoff#1}}
For {{id:cutoff#1}}, the reading moved from {{before:cutoff#1}} to {{after:cutoff#1}}. The rule returned {{claim:cutoff#1}}.
| {{id:cutoff#1}} | {{val:cutoff#1}} | {{claim:cutoff#1}} |
```

A standalone `⟦hyp:untested|Another release might change this result.⟧` goes in a separate section. The verifier expands exact locators, checks each HMAC and scans the remaining text. A stray `p=0.001` produces a location and repair instruction. Correct the source reference and retry. The verifier never guesses the source of a number. The [scope of the check](grounded.md#what-the-gate-measures) excludes the meaning of free prose and hypotheses.

For MCP run the trusted author with `bm serve --locked handoff/lab/biomount.lock --expect-lock "$LAB_PIN" --author`. In the same process, get locators from `report_template` with `{"id":"cutoff"}`. Send `{"id":"cutoff","template":"We reviewed {{cite:cutoff#1}}"}` to `repair_report`. Recheck edited text with `verify_report`. Only verified results include the claim envelope. The author process owns an ephemeral key. The receiver always checks the envelope independently.

## Gate the downstream context

The host must pin the required locks and claims before reading sender data. In this local exercise `pins.json` comes from the host's own capture. In production obtain trusted pins through a separate channel.

```python
from pathlib import Path
import json
import biomount as bm
from biomount import evidence_bus as bus

root = Path("handoff")
pins = json.loads((root / "pins.json").read_bytes())
def open_local(name):
    return bm.open_session(root / name / "biomount.lock", expect_lock=pins[name]["lock"])

lab, desk = open_local("lab"), open_local("desk")
inbox = bus.Inbox([(lab, "cutoff"), (desk, "checked")],
                  statements={m.pin: pins[n]["statement"] for n, m in [("lab", lab), ("desk", desk)]},
                  require_confirmed=True, require_status="supported", max_evidence_age_days=30,
                  forbid_retracted=True, forbid_conflicted=True)
context = []
decision = inbox.dispatch(json.loads((root / "packet.json").read_bytes()), context.extend)
print(decision["disposition"], decision["reasons"], len(context))
```

Send only `context` to the next agent. A sender can use `bus.bundle(a, bus.a2a_part(b))` where `a` and `b` are [envelopes](../schemas/evidence-envelope.schema.json). The host accepts up to 32 distinct lock and claim pairs in 64 KiB of serialized JSON. It reopens every lock, checks the BCR statement, reconstructs each expected envelope and applies policy with its own UTC clock. An extra field, incorrect pin or changed dependency blocks the whole packet. The optional `on_failure="downgrade"` keeps authentic policy failures out of the callback as well.

For a single decision use `lab.accept(token, require_claim="cutoff", require_confirmed=True)`. For an MCP receiver set the following shell variables from independently trusted pins. Pass `{"envelope": <packet object>}` to the only tool, `accept_evidence`.

```sh
bm serve --locked handoff/lab/biomount.lock --expect-lock "$LAB_PIN" \
  --require-claim cutoff --expect-statement "$LAB_STATEMENT" --require-confirmed \
  --also-claim handoff/desk/biomount.lock "$DESK_PIN" checked
```

Repeat `--require-claim` for additional claims on the primary lock. The CLI statement pin applies to the primary lock. Python supports one expected statement per lock. The host must keep incoming messages outside the agent prompt until admission. The admission digest identifies a local decision under a specific policy and date. It is not a transferable signature.
