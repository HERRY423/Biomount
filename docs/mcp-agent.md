# Review a research claim with an MCP client

For automatic capture and agent handoffs, [preview a claim, confirm it and start a pinned receiver](agent-handoff.md).

In the public session author workspace, call `evidence_gaps` with `{}` to [rank unresolved observations](planning.md) under the default equal-odds policy. The read-only tool returns the lock digest and both outcomes for each check. The receiving workspace still exposes only `accept_evidence`.

Ask your client which condition on ClinVar record `VCV000598618` failed. In the example below, the rating rises from one star to two. One condition fails and the other still holds. Both answers come from the same pair of archived records.

Use the [0.4.0 wheel](quickstart.md#using-a-released-wheel) or the current checkout for task support and direct text rules. Add the optional HTTP dependencies for remote deployments.

## Connect an MCP client

For local lookup, `bm --mode offline serve` exposes 14 core tools. In Claude Code run the following command.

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

Ask for `gene_lookup` on `HBB` and check for Entrez ID `3043`. For claim review, [connect a verification workspace or a team client](#prepare-one-comparison). Choose records approved for your client and its model provider.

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

Start `bm --mode offline serve` for 14 general lookup tools. For local study, spatial and literature-network adapters, supply a configured `--project FILE` or explicitly request the 29-tool `--full-catalog`. The selected project still controls which datasets may be queried. Frozen snapshots supply resources. The comparison above has a separate, small verification catalog.

### Long calls on stdio

The Python SDK 1.30.0 still exposes experimental Tasks for MCP `2025-11-25`. Its deprecation notice announces removal of this API in SDK 2.0. Keep a synchronous path and check both capabilities at connection time.

For protocol `2025-11-25`, check the server's `capabilities.tasks.requests.tools.call` and the tool's `execution.taskSupport`. All 14 general lookup tools support optional task execution. Local study adapters and fixed workspace tools use ordinary requests. On a session with the appropriate sources, send a request like this one.

~~~json
{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"clinvar_search","arguments":{"query":"BRAF"},"task":{"ttl":60000},"_meta":{"progressToken":"lookup-1"}}}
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
