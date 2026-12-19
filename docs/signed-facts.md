# Hand off signed evidence between agents

A second agent can replay a finding from the measured values, the rule and the signed source references. A contradictory result puts the proposition on hold even if every other agent agrees. The receiver needs trusted public keys and a policy. It can run on a different machine without the source directory or the author's claim names.

## Try a disagreement offline

From the current source checkout, create two independent senders, then verify their packets in another process.

```sh
python -m pip install '.[agents]'
python -m examples.discovery.facts --out packets
python -m examples.discovery.facts --replay packets
```

Open `packets/adjudication.json`. The first packet satisfies all seven tests in `rnaseq/robust-de`. The second reports an effect below the cutoff. The final state is `conflicted` with `authorized=false`. Both witness summaries remain available. The example repeats a packet and reverses the order, checking for an identical final decision.

This example uses two synthetic one-row editions, a clock fixed to March 1, 2026 and fresh ephemeral signing keys. It discards the sender files before replay. Packaged public keys serve only to reproduce the exercise. In production, configure keys through an independent channel. Never let a packet, discovery URL or agent choose the keys, clock or accepted rule.

## Review a private capture

Start a new directory from a client supporting MCP form elicitation.

```sh
bm --mode offline serve --code --session local-run
```

Send these three `epistemic_exec` argument objects separately, in order. Inspect the handle and field path after each step. The final call asks a human to approve a private claim.

```json
{"script":[{"op":"lookup","name":"variant_normalize","arguments":{"variant":"11-5227002-T-A","build":"GRCh38"}}]}
```

```json
{"script":[{"op":"fields","handle":"@e1","search":"status"}]}
```

```json
{"script":[{"op":"propose","id":"stable","tests":[{"handle":"@e1","path":["results",0,"status"],"op":"==","value":"normalized"}]}]}
```

Close the client cleanly and retain the lock digest from the host receipt as `PRIVATE_PIN`. Save the following selection as `release.json` on the host. This example discloses only the outcome of normalization.

```json
{
  "name": "public",
  "claims": {"stable": "normalized"},
  "fields": [{"handle":"@e1","path":["results",0,"status"],"as":"status"}],
  "public_text": ["normalized"]
}
```

```sh
bm publish --locked local-run/biomount.lock --expect-lock "$PRIVATE_PIN" --promote-public release.json
```

Review every item under `public`, including previous values, text literals, thresholds and output names. Keep the preview private. Set `APPROVED` to the exact `promotion_sha256` after approval. The following command creates an independent public lock in a new directory.

```sh
bm publish --locked local-run/biomount.lock --expect-lock "$PRIVATE_PIN" --promote-public release.json \
  --expect-promotion "$APPROVED" --out public-run
```

Retain its `sha256` as `PUBLIC_PIN` and export the public graph locally.

```sh
bm publish --locked public-run/biomount.lock --expect-lock "$PUBLIC_PIN" --full-graph --out crate
bm publish --locked public-run/biomount.lock --expect-lock "$PUBLIC_PIN" --full-graph --verify crate
```

Python hosts can call `view.preview_public(spec)` and `view.promote_public(destination, spec, expect_promotion=approved)`. Scripts cannot approve a release. The projection supports approved scalar results from tools and tables and discards private names, arguments, raw tables and source links. It rejects marked sample results. A scalar can still identify someone. Check consent and disclosure risk before releasing it. The recipient can check the released computation. Verification of the original run stays with its holder. Use a separately reviewed public study for complete BH families.

## Issue a fact and apply policy

The producer opens an independently pinned, public study. The registered `rnaseq/robust-de` profile expects the seven clauses of version 1.0.0 on a single matched gene row. `examples/discovery/facts.py` shows how to construct that study.

```python
import biomount as bm
from biomount import a2a_facts as wire

scope = {"contrast": "treatment-control", "taxon": "9606"}
pack = "rnaseq/robust-de"
sender = bm.fact_signer(issuer, private_key)
review = bm.open_session(public_lock, expect_lock=trusted_pin)
part = sender.issue(review, "signal", entity="HGNC:6407", scope=scope, pack=pack)
packet = {"card": sender.card, "message": wire.message(part)}
```

`issuer` is the sender's canonical HTTPS endpoint. Keep the Ed25519 private key in the signing host. The profile uses a signed A2A 1.0 Agent Card and a detached EdDSA JWS over RFC 8785 canonical JSON in each DataPart. A part binds the card digest, issuer, source references, lock digest, normalized rule, measurements, gaps and verdict. The profile accepts HGNC, Ensembl, UniProt and GA4GH VRS identifiers. Include row selection criteria and any known assembly in scope. Check symbol mappings and contrast orientation at the source. A valid signature authenticates a sender's assertion.

```python
receiver = bm.fact_bus({issuer: pinned_public_key}, packs=[pack], scope=scope,
                       status="supported", require_bh=True, max_age_days=30)
receipt = receiver.receive(**packet)
key = receipt["results"][0]["group"]["proposition"]
decision = receiver.decision(key)
if decision["authorized"]:
    print(receiver.evidence(decision["selected"]))
else:
    print(receiver.inspect(key))
```

Keys may be Ed25519 public keys or unpadded base64url encodings of the 32 raw bytes. Grant separate packs per issuer with `{issuer: {"key": public_text, "packs": [pack]}}`. Pin custom rules with `rules={pack: wire.pin(approved_rule)}`, using the independently reviewed canonical rule. Custom pack names alone allow different rules under separate proposition IDs.

The receiving process replays the rule over the supplied values and checks the stated verdict and gaps. `bh_valid` means the signer attests to the check of the declared adjusted p-value family. To verify the full family independently, obtain the source study. Missing, stale, future or retracted evidence stays visible in the history. For dates, the service uses the current UTC day and the observed source dates. A retraction withdraws the same issuer's references to that source. Check `authorized` again at use time. New opposition, expiry and withdrawal can change it.

## Verify the table independently

To include a control from the [living report](living-reports.md), start in the checkout with new output paths.

```sh
python -m examples.discovery.living --out note
python -m examples.discovery.facts --out handoff --note note
python -m examples.discovery.facts --replay handoff
```

`handoff/nf-core.json` carries the reported values for `Ensembl:ENSMUSG00000076613`. Replay uses the receiver's pinned copy of the unmodified public nf-core TSV. `handoff/table-audit.json` records the independent calculation across 960 tested rows and 22 missing pairs. The rule is supported. The receiver still withholds authorization because the fixture has no source observation date or explicit retraction check.

For an on-demand check, pass the exact bytes of every referenced table to `receiver.audit_tables(member, {source_sha256: raw_bytes})`. A successful audit verifies the supplied data against each signed digest, reselects the rows, checks each claimed value and replays the declared BH families. This catches a substituted value even if it would pass the same threshold. The original lock stays with the sender. The function cannot verify study completeness beyond the supplied bytes.

For **mandatory independent verification before admission**, pass `reference=public_review` when constructing `bm.fact_bus`. The host must independently pin the table hashes, row keys and selection criteria in that review. This mode accepts only current public tables present in the reference. If any part fails, the whole incoming batch is rejected before the replica changes. The admission policy persists across merges and journal replay. To cover opposing studies in this mode, include all eligible editions as separate public tables in the reference. Repeated messages from the same source carry no extra weight.

On an MCP host, configure `"require_table_replay":true` in the receiver's policy file and pair it with `--locked FILE --expect-lock PIN`. With both a public table and a receiver present, `{"op":"audit","member":"…" }` can also request an independent check on demand. No program can specify a path. Look for `source_bytes_verified=true` and `bh_assurance=recomputed_from_declared_family` in the result. These describe the checks performed and leave authorization to receiver policy.

## Merge replicas

```python
while True:
    delta = sender_replica.export(receiver.inventory(), limit=256)
    if not delta["parts"]:
        break
    receiver.merge(delta)
for key in receiver.snapshot()["adjudicate"]:
    print(receiver.inspect(key))
```

Replicas exchange signed facts by set union and verify incoming parts locally. Matching entity, scope, pack and rule define one proposition. Active positive and negative evidence set separate Belnap bits before the release filter runs. Repeats carry no voting weight. Different trust roots, scopes, clocks or completeness can give different local decisions. A decision lookup uses a cached aggregate. Clock rollover, retractions, merging and witness inspection can require additional work.

For durability, use `journal="receiver.sqlite"` in a private host directory and store `receiver.checkpoint()` separately. Supply the saved value as `expect_checkpoint` at restart to check the saved prefix. Each replica owns its journal. Transfer deltas between peers. A journal alone cannot reveal deletion of the latest uncheckpointed suffix.

An optional `pointer` on `sender.issue` contains `source`, `table`, `offset` and `length`. Supply a trusted mapping from the signed source hash to a separately approved `columnar_blocks.build` table descriptor. `receiver.read_range(member, anchors, fetch)` calls `fetch(table_sha256, stream, offset, length)` for `data` and `proof` ranges. The host chooses storage and enforces limits. The reader checks Merkle blocks before returning bytes. For Parquet, map the desired column chunk using trusted metadata. Verified byte ranges alone cannot prove the semantic correspondence between a summary and a table row.

## Connect MCP and A2A clients

Use `bm --mode offline serve --code --receiver policy.json` on stdio. The policy file contains `trusted` and `packs` with optional `rules`, `scope`, `status`, `require_bh`, `max_age_days`, `capacity`, `journal` and `expect_checkpoint`. Use the same structure as the receiver constructor above. Pass `{"op":"receive","card":…,"message":…}` as the only statement. Read `decision` by proposition, `evidence` by member and `conflicts` for the review queue. Ask `witnesses` for a proposition and a status, for example `falsified`, to locate a single dissenter. The counts describe packets, including repeated measurements from different issuers. Follow `next_cursor` as `cursor`. Start again if the revision changed.

For team use, configure [Streamable HTTP and OAuth](mcp-agent.md) and add a signed card for the receiving service. The server accepts a JSON object with `card` and `public_key`, signed in advance for `https://YOUR-HOST/a2a`. Use the exact same authority as the MCP resource.

```sh
bm --mode offline serve --code --receiver policy.json --http-config oauth.json --a2a-config service.json
```

Expose the following routes through the same HTTPS reverse proxy. Keep private keys out of this process.

| Route | Contract |
| --- | --- |
| `/.well-known/agent-card.json` | Public signed service card for the supported JSON-RPC profile |
| `/a2a` | A2A 1.0 `SendMessage` with `params=sender.delivery(service_card, pinned_service_key, [part])` |
| MCP resource path | OAuth-protected read-only queries, including `decision`, `conflicts`, `witnesses` and `evidence` |

`delivery` binds the complete batch and recipient to a second signature in message request metadata. The service checks the sender card and each part before committing the batch. A transport acknowledgment reports local receipt. Forward the original signed facts to another replica. This profile implements immediate JSON-RPC delivery, without A2A task streaming or delegated signing. Only expose evidence approved for all authorized readers of that service.

## Guard a dedicated tool

Create `gate = receiver.gate(tool="receive_evidence", entity="HGNC:6407")`. The sole input is `{"evidence": json.dumps(packet)}`. Have the tool consume the validated result from `gate.require(arguments)`. Never use the receipt to authorize arbitrary code or unrelated tool arguments.

| Framework | Integration point |
| --- | --- |
| LangGraph | `builder.add_node("screen", gate.langgraph_node)` before the consumer. Declare `evidence` and `accepted_evidence` in the state. |
| Claude Agent SDK | `ClaudeAgentOptions(hooks=gate.claude_hooks())`. The hook denies invalid handoffs and preserves the normal permission prompts. |
| OpenAI Agents | Attach `tool_input_guardrails=[gate.openai_guardrail()]` to the dedicated function tool. |
| Google ADK | Set `before_tool_callback=gate.before_tool_callback` on the receiving agent. |
| Biomni | `agent.add_tool(gate.biomni_tool())` on an A1 instance. |

See `tests/test_agent_guards.py` for executable integrations with optional SDKs. They exercise local framework boundaries without inference calls. For the measurements, run `python -m benchmarks.code_mode --scalar --tokens --out measurements` from the checkout with `js-tiktoken` available to Node.js.
