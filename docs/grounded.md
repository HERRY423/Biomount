# Require receipts before an agent can return measurements

New reports can use [short handles and paragraph-level updates](living-reports.md). The commands below preserve the older strict receipt format and its restricted writing rules.

[Draft a discovery report](discovery.md#write-a-report) with explicit citation placeholders and export a verified HTML page.

Use this gate when a writing agent might copy a correct number onto the wrong variant. Choose authenticated spans for an editable report or keep the default controlled sentences. In the default layout each subject and current value carries its own receipt token. The host checks the complete set before releasing the text. Try changing a single digit or adding an uncited p-value.

## Check a report offline

Use a fresh directory and an installed checkout. Run the key-handling steps in a trusted process outside the agent's control. The historical ClinVar example creates two conditions and a private local key.

```bash
work=$(mktemp -d)
bm init "$work/study"
bm lock "$work/study"
inputs=(--locked "$work/study/biomount.lock" --key "$work/study/.review-key")
bm cite "${inputs[@]}" > "$work/checked.txt"
bm verify --grounded "${inputs[@]}" "$work/checked.txt"
bm cite "${inputs[@]}" --json > "$work/locators.json"
```

Both conditions read the same variant. Expect four grounded entities out of four, even though one condition now fails. The `coverage` array records the claim outcomes. Inspect `citations[].sources` in the JSON for the current snapshot, record path, JSON Pointer or table selector and payload digest. For both sides retain the [full replay package](report-compiler-v2.md).

```bash
printf 'BRCA1 pathogenic q=0.01\n' >> "$work/checked.txt"
bm verify --grounded "${inputs[@]}" "$work/checked.txt"
```

The second check exits 1. Expect four of seven entities grounded. Reports with changed numbers, wrong keys, duplicated sentences, missing premises or extra prose fail. Exit 2 signals an input or evidence error. Preserve the original UTF-8 bytes. Verify stdin with `-`. The limit is 65,536 bytes. For an existing [comparison](quickstart.md#test-two-conditions-on-the-same-record) use `--rules FILE` and either `--workspace DIR` or `--baseline DIR --current DIR` in place of `--locked FILE`. Supply an independent key file containing 32 random bytes.

## Write a discussion with evidence spans

Use the same host and key as above. The three spans in each row identify the subject, the measurement on both sides and the outcome of the whole claim. Keep each group in that order on one physical line. Move whole groups, write connective prose between spans, or put them in Markdown table cells.

```bash
bm cite "${inputs[@]}" --prose --json > "$work/spans.json"
{
  echo '## Results'
  echo 'The archived evidence supports the following comparison.'
  echo '| Observation |'
  echo '| --- |'
  bm cite "${inputs[@]}" --prose | sed 's/^/| /;s/$/ |/'
  echo '⟦hyp:untested|A revised submission may explain the difference.⟧'
} > "$work/report.md"
bm verify --grounded --prose "${inputs[@]}" "$work/report.md"
```

To separate the earlier and later readings, use the ordered `id`, `before`, `after` and `claim` slots from the same premise. [Run a full handoff](agent-handoff.md#write-and-check-a-report) with exact placeholders, `--repair`, linked HTML and optional PDF. On failure the host returns one-based Unicode positions and up to 32 issues. Presentation does not promote a hypothesis to a receipt.

For the two-snapshot MCP workspace use `report_template` with `{"layout":"prose"}`, then `verify_report` with the exact returned or edited `template`, `require_receipts: true` and `prose: true`. In Python supply `prose=True` to both issuance and verification. Require the reviewed evaluation ID, `verified: true` and `scope: authenticated_spans`. Keep the original text for review.

Each premise must appear exactly once. A changed value, borrowed span, extra unbound number, missing group or hidden formatting control fails. Use the one-based line and column and the suggested repair to request a revision. A standalone hypothesis line is explicitly unverified. The lexical filter flags likely bare identifiers, classifications and statistics, and can miss paraphrases or reject legitimate abbreviations. A reviewer must check negation, causal language, context, hypotheses and conclusions outside the authenticated spans. Use the default strict layout when every word must be controlled.

## Connect an agent

For a [report workspace](mcp-agent.md#prepare-one-comparison), use the same server instance throughout. The host requests `report_template` with `{"layout":"receipts"}`. Pass the returned `template` to the writer. Call `verify_report` with the resulting string as `template` and `require_receipts: true`. Require a successful result with `verified: true`, `grounding_coverage: 1`, unchanged text, and the reviewed evaluation ID. Treat every error or missing field as a refusal. The server holds its own random key in memory. Restarting the workspace requires issuing new tokens. CLI and server tokens have separate keys.

Copy the [agent instructions](../examples/agents/AGENTS.md) into an existing project after reviewing them. The [evidence-verification skill](../biomount/skills/evidence-verification/SKILL.md) ships with the package. To start a new project from a checkout, run the following command from the repository root with `project` set to the target directory. It preserves an existing instructions file.

```sh
test -d "$project" && test ! -e "$project/AGENTS.md" && cp examples/agents/AGENTS.md "$project/AGENTS.md"
```

For a Python host, wrap a synchronous or asynchronous function returning text. Keep the key and compiler in the host process. Give the model only the issued text.

```python
from pathlib import Path
from biomount.grounded import cite, grounded
from biomount.report import ReportCompiler

compiler = ReportCompiler(Path("review.claim"), baseline=Path("before"), current=Path("after"))
key = Path("receipt.key").read_bytes()
draft = cite(compiler, key)["text"]

@grounded(compiler, key)
def checked_output(writer):
    return writer(draft)
```

For TypeScript use the [async method decorator](../sdk/grounded.ts) with your trusted MCP client. It also accepts an async function directly as `grounded(verify)(writer)`.

```ts
import { grounded } from "./sdk/grounded"

const verify = client.callTool.bind(client)
class Editor {
  @grounded(verify)
  async write(text: string) { return text }
}
```

## Budget model context

The Python host can retain a full MCP reply locally and send only a compact JSON string to the model. `agent_view` defaults to this preview. JSON Pointers expand against the retained reply, without a new query. The response digest prevents accidentally mixing replies. Use this only for public data or with a model authorized for the entire retained response.

```python
import json
from biomount.grounded import agent_view

preview = json.loads(agent_view("gene_lookup", response))
detail = agent_view("gene_lookup", response, pointer="/hgnc_id", expect=preview["response_sha256"])
```

The SDK's `TOKEN_BUDGETS` table assigns 1,536 to 4,096 tokens per tool. The serialized UTF-8 byte count gives a conservative bound for byte-level tokenizers. The cap applies to the exact returned JSON string. Wrappers, tool definitions and transport traffic have separate costs. A large summary falls back to pointers. An oversized selection fails. The underlying MCP service retains its existing defaults for compatibility.

## What the gate measures

The compiler replays the selected public evidence, checks complete field receipts and binds each slot to the report digest using HMAC-SHA-256. A token authenticates a role in a specific report under a shared secret. Anyone with the key can issue tokens. Keep it outside model access and published artifacts. Use signed evidence packages for independent review. A successful gate checks the measurements even when the rule itself is false. Keep interpretation and human endorsement separate.

With `--prose` the numerator counts authenticated spans in complete groups. The denominator also counts three required slots per absent premise and one penalty per detected error. The verifier checks the entire issued set. A score of one measures authenticated span coverage under this scanner. It does not measure all scientific assertions in arbitrary text. Require `verified` and review the surrounding prose.

In the default sentence layout each entirely matched line contributes two grounded entities. Ordering and empty lines are immaterial. For failures, the denominator adds the larger of two counts, two entities per missing premise or the number of detected unbound entities across rejected lines with a minimum of one per line. Diagnostics identify probable variants, identifiers, classifications, numbers and p/q values. These are lexical hints and may miscount arbitrary prose. Every unrecognized line fails regardless of those hints. Only the first 32 problem lines are listed. The host should require the boolean verdict, since a displayed percentage can round up.
