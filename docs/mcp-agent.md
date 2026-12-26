# Review a research claim with an MCP client

For an existing manuscript, [serve one private review](report-review.md#connect-an-agent) with `bm review --serve DIR --expect PIN` from the current 0.5.0 build. This dedicated endpoint exposes six read-only calls. It does not grant access to the general catalog, a shell or other files.

The host can [prepare a mapped review](table-import.md) from a local CSV, TSV, JATS article or XLSX workbook before connecting. Use the review pin with `--serve`. Inspect `next_action` on mapped statements and use `find_evidence_gaps` to handle complete contradictions first. A row marked `inspection_only` is available only with excerpt sharing and cannot authorize a citation.

Pass the reader's verdict and both saved pins to [`verify_claim`](report-review.md#attach-evidence-to-an-answer) for a row and field audit. A matching verdict can receive a review trace. A disagreement preserves the original verdict. Only `accept_evidence` can establish eligibility to cite an approved statement. The host applies [selected edits](report-review.md#select-a-correction) separately and reconnects to the new pin.

See [Code Mode and living reports](living-reports.md) to combine a live session, study, workspace and preflight cache. [Signed A2A facts](signed-facts.md) add a receiver with independent keys.

For automatic capture and agent handoffs, [preview a claim, confirm it and start a pinned receiver](agent-handoff.md).

In the current checkout, use [frozen preflight](planning.md#give-an-agent-two-read-only-tools) to let an agent query a pinned edition with `evidence_query` and rank its next checks with `evidence_triage`. The public session author workspace also offers `evidence_gaps` for all modeled outcomes and `evidence_triage` for live preflight. The receiving workspace exposes only `accept_evidence`.

Ask your client which condition on ClinVar record `VCV000598618` failed. In the example below, the rating rises from one star to two. One condition fails and the other still holds. Both answers come from the same pair of archived records.

Use the [0.4.1 wheel](quickstart.md#using-a-released-wheel) or the current checkout for task support and direct text rules. Add the optional HTTP dependencies for remote deployments.

## Connect an MCP client

In 0.4.1, `bm --mode offline serve` exposes two tools. Discover available operations with `schema_search` and pass a JSON program to `epistemic_exec`. Use `serve --classic` for clients that call the 14 tools by name. Version 0.4.0 used the earlier catalog by default. In Claude Code run the following command.

```sh
claude mcp add --transport stdio biomount -- bm --mode offline serve
```

In Cursor or Claude Desktop, add the entry below to the client's MCP settings.

```json
{
  "mcpServers": {
    "biomount": {"command": "bm", "args": ["--mode", "offline", "serve"]}
  }
}
```

Call `schema_search` with domain `lookup/gene_lookup` to inspect its parameters. Submit this tool call to look up HBB.

```json
{"name":"epistemic_exec","arguments":{"script":[{"op":"lookup","name":"gene_lookup","arguments":{"gene":"HBB"}}]}}
```

Check `structuredContent.results[0].entrez_id` for `3043`. For claim review, [connect a verification workspace or a team client](#prepare-one-comparison). Choose records approved for your client and its model provider.

## Read a fixed local screen

Use the [offline profile](../examples/discovery/screens.json) from this checkout to let an agent review [radar findings](radar.md) and [native pack results](claim-packs.md) through the two existing MCP tools.

```sh
python -m biomount --mode offline serve --profile examples/discovery/screens.json
```

Ask `schema_search` for `{"domain":"screen"}`. Pass this program to `epistemic_exec`.

```json
{"script":[{"op":"screen","name":"changes"},{"op":"screen","name":"rna"}]}
```

The host verifies each result **at startup**. A running session serves the same summary until restarted. A profile can grant up to twelve named screens. Agents cannot supply paths, change settings or ask for more detail. By default they receive counts or checks and a digest of the reviewed receipt file. Only `radar` and `paper/live-shield` accept `"examples":true`, which exposes up to five findings including record IDs and line numbers. Review the disclosure before connecting a client. A local stdio client may forward its context to its own model provider.

For your own data, create and inspect a private receipt with `bm radar paper.bib cohort.vcf --out review.json`. Record the SHA-256 of **the file bytes** on a trusted host. Put the relative paths and the digest in a local profile alongside the files.

```json
{"screens":{"paper":{"files":["paper.bib","cohort.vcf"],"sha256":"REPLACE_WITH_REVIEWED_FILE_SHA256"}}}
```

For a pack add `"pack":"rnaseq/nf-core-de"`, use the native pack's files, and supply optional `sources` and `settings` objects mapping roles and fields to the same inputs as `bm pack run`. Use the digest of the file saved by `--out`, distinct from its internal `receipt_sha256`. For a radar screen the allowed settings are `assembly`, `limit` and `clinvar_from`. All files must sit below the profile directory without links. This capability uses offline stdio. Profiles combining it with HTTP, live lookup, capture or a remote daemon are rejected.

The bundled catalog is the default. To mount a [monthly history](radar.md#follow-a-site-across-months), save the receipt with `--shards history --expect "$MANIFEST_SHA256"` and add `"catalog":{"path":"history","sha256":"REPLACE_WITH_MANIFEST_SHA256"}` inside the named radar screen. The same option works with `paper/live-shield` and a local paper catalog. The host checks both digests. Agents see the release dates and counts. They cannot change catalogs, supply native libraries or initiate range requests through a screen.

## Prepare one comparison

Run the [two-condition example](quickstart.md#test-two-conditions-on-the-same-record) first. In the same Bash shell, build a comparison and start the server.

~~~bash
bm data workspace build --baseline "$work"/case/frozen/[0-9a-f]* \
  --current "$work"/case/drift/snapshots/[0-9a-f]* --out "$work/comparison"
bm --mode offline serve --workspace "$work/comparison" --report-rules "$work/review.claim"
~~~

Use the second command as your client's stdio launch command, with absolute paths in place of the shell variables. The client owns stdin and stdout. This mode serves a public comparison, including its evidence resources. Use only records approved for the client and its model provider.

1. Call `list_claims` and `evaluate_claims`. Follow every `nextCursor`. Check that `rules_sha256` matches on each page. Expect `below_two` to be `now_false` and `reviewed` to be `still_holds`.
2. Pass the entire string from `report_template` as the `template` argument of `verify_report`. Match its `evaluation_id` to step 1. A missing premise stays visible as `undetermined`.
3. To add `watch_check`, the operator pins a [signed feed at startup](grounded-reports.md#read-only-mcp-tool). That summary describes the startup observation. It does not change the rules.

Read each tool's `outputSchema` and `structuredContent`. Handle `isError` and JSON-RPC errors before parsing a result. The read-only, destructive, idempotent and open-world hints guide clients. The server enforces the operator's evidence and network policy independently.

### Replay the same report on the command line

Save the exact UTF-8 text returned by `report_template` as `$work/template.txt`, including its final newline. Set `REPORT_ID` to the digest returned by `verify_report`. The CLI uses a different default layout. Keep the template fixed when comparing report IDs.

~~~bash
proof=(--workspace "$work/comparison" --rules "$work/review.claim"
       --template "$work/template.txt" --expect "$REPORT_ID")
bm report verify "${proof[@]}" --out "$work/client-report"
bm report verify "${proof[@]}" --verify "$work/client-report"
~~~

### Review a proposed change

In a local verification session call `draft_claim` with `{"id":"below_two","premise":1,"threshold":"3"}`. A client advertising form elicitation receives an `elicitation/create` request with the old and new condition and the proposal digest. Only a matching response with `action: "accept"` and `content: {"confirm":true}` returns the draft marked `review.status = confirmed_for_review`.

Declining, cancelling, sending malformed consent or waiting 120 seconds yields no confirmed draft. A client without form support receives the original unconfirmed draft for manual review. Even a confirmed response leaves `human_endorsed` false and `human_review_required` true. An operator must edit and replay the rules separately. Never ask the model to confirm on the user's behalf.

## Look up a source from a local session

Use `bm --mode offline serve --classic` for the previous 14 general lookup tools. For local study, spatial and literature-network adapters, supply a configured `--project FILE` or explicitly request the 29-tool `--full-catalog`. The selected project still controls which datasets may be queried. Frozen snapshots supply resources. The comparison above has a separate, small verification catalog.

### Long calls on stdio

The Python SDK 1.30.0 still exposes experimental Tasks for MCP `2025-11-25`. Its deprecation notice announces removal of this API in SDK 2.0. Keep a synchronous path and check both capabilities at connection time.

For protocol `2025-11-25`, check the server's `capabilities.tasks.requests.tools.call` and the tool's `execution.taskSupport`. Code Mode accepts optional tasks for read-only programs through `epistemic_exec`. In the classic catalog, all 14 general lookup tools support optional task execution. Local study adapters and fixed workspace tools use ordinary requests. On a session with the appropriate sources, send a request like this one.

~~~json
{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"epistemic_exec","arguments":{"script":[{"op":"lookup","name":"clinvar_search","arguments":{"query":"BRAF"}}]},"task":{"ttl":60000},"_meta":{"progressToken":"lookup-1"}}}
~~~

Keep `result.task.taskId`. Use `tasks/get` with `{"taskId":"…"}` for status or `tasks/result` to wait for the outcome. Use `tasks/cancel` to stop waiting for a query or `tasks/list` to recover task IDs within the same session. A shared upstream fetch can finish for other callers. Follow `notifications/progress` by token and `notifications/tasks/status` by task ID. Progress counts elapsed ticks, not percent complete.

The server permits four simultaneous tasks and retains up to 32 records per connection. The lifetime begins at creation, defaults to 60 seconds and caps at five minutes. Task requests are limited to 1 MiB and results to 2 MiB. Expiry or disconnect discards the result. Use the synchronous path for earlier protocol versions or clients without experimental Tasks. If a synchronous lookup returns `BIOMOUNT_PENDING`, wait for `retry_after_s` and retry the same arguments. Choosing a task leaves network access unchanged.

## Share a public comparison over Streamable HTTP

Use the optional HTTP installation on a host with a TLS reverse proxy and an OAuth authorization server. Serve one public comparison to one authorized team. All holders of the read scope for that audience see the same evidence. Use a separate resource URL and process for each access boundary.

~~~bash
python -m pip install '.[http]'
bm --mode offline serve --workspace "$work/comparison" --report-rules "$work/review.claim" \
  --http-config /etc/biomount/team.json --http-port 8765
~~~

Put the authorization server's RSA public key in `issuer.pem` beside `team.json`. Replace the example URLs with the exact public URLs used by your deployment.

~~~json
{
  "resource": "https://evidence.example.org/mcp",
  "issuer": "https://login.example.org",
  "public_key": "issuer.pem",
  "origins": ["https://review.example.org"]
}
~~~

- Route `/mcp` and `/.well-known/oauth-protected-resource/mcp` to `127.0.0.1:8765`. Keep the original Host, Origin, Authorization and MCP headers. Use HTTPS externally. Disable response buffering and request-body or credential logging. Apply rate and connection limits at the proxy. Native clients can omit Origin. Set `origins` to `[]` to deny browser origins.
- Configure the issuer for OAuth authorization code flow with PKCE (S256) and resource indicators. The client discovers the issuer from the HTTP 401 challenge and RFC 9728 metadata. Register the client and callback URI at the issuer. Request the exact resource URL and scope `biomount:read`. The issuer handles sign-in, token issuance and refresh.
- Use short-lived RFC 9068 JWT access tokens with `typ=at+jwt`, RS256, a single exact `aud`, and `iss`, `sub`, `client_id`, `iat`, `exp`, `jti` and `scope`. The endpoint checks each bearer token locally against the pinned public key. Use a key of at least 2048 bits. Replace the PEM and restart to rotate it. There is no dynamic key fetching or revocation lookup.
- POST JSON-RPC with `Content-Type: application/json`, `Accept: application/json, text/event-stream` and the negotiated `MCP-Protocol-Version`. A tool request with a progress token uses SSE on that POST. Other requests receive JSON and accepted notifications receive HTTP 202. The endpoint is stateless and answers GET on the MCP path with 405. Send the token in the Authorization header only. Request bodies are limited to 1 MiB.
- The HTTP tool list contains `list_claims`, `evaluate_claims`, `report_template`, `verify_report` and optionally `watch_check`. Resource browsing, free-form database lookup, draft forms and async task storage stay on stdio. Before connecting a team, verify the issuer, check that a wrong audience returns 401 and a missing read scope returns 403, and replay a known report end to end.
