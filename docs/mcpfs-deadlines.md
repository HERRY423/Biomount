# Set time limits for slow reads and tool calls

For an [MCP client](mcp-agent.md), check for Task support in the negotiated capabilities and on the individual tool. This guide covers synchronous filesystem calls, including the idle timeout while a handle is open.

The [original mcpfs implementation](https://github.com/openai/mcpfs/blob/48b359f59fb58b7d679594d42dadaa205fd2e62c/vfs/src/mcp.rs) allowed five seconds each for `resources/read` and `tools/call`. This applied to local reads, remote lookups and tool calls. Catalog discovery, subscriptions and connections have separate timeouts. Biomount’s independent upstream deadline defaults to four seconds. A request can return `BIOMOUNT_PENDING` at that point.

The [current request implementation](../rust/mcpfs/vfs/src/mcp.rs) uses rmcp 3.6.0. Rebuild older binaries with `bash scripts/install_mcpfs.sh`. The installer and VFS probes use the runtime in this checkout. The installer rejects overrides of the pinned upstream revision.

## Defaults for mounts and tool sessions

When both MCP deadline variables are unset, `biomount mount` and [`mcpfs serve`](mcpfs-control.md) use a **five-second idle limit and a 30-second total limit**. For a single-server mount, an unset `BIOMOUNT_DEADLINE` becomes 25 seconds to leave room for queuing, encoding and the reply. Multiple servers and standalone tool sessions keep their own upstream configuration. If either MCP variable is set, the table below applies and the upstream budget is preserved.

To test a fixed deadline, run `biomount mount DIR --fast-fail-s 4` or `mcpfs serve --ctl-sock PATH --fast-fail-s 4 -- PROGRAM`. This overrides both MCP variables and disables progress extensions. Timeouts cannot reverse server-side effects. Long tasks may still return a pending marker.

## Configure a Linux mount

This example gives the upstream service 25 seconds, with a five-second idle limit and a 30-second total per RPC.

~~~bash
scripts/install_mcpfs.sh
mkdir -p "$HOME/bio"
MCPFS_REQUEST_IDLE_MS=5000 MCPFS_REQUEST_MAX_MS=30000 BIOMOUNT_DEADLINE=25 \
  scripts/mount.sh "$HOME/bio"
~~~

| Variable | Underlying default | Scope |
| --- | --- | --- |
| `MCPFS_REQUEST_IDLE_MS` | 5,000 ms | Wait for the first matching progress notification or the next one |
| `MCPFS_REQUEST_MAX_MS` | Same as idle limit | Reject a successful response beyond this limit even during continuous progress |
| `BIOMOUNT_DEADLINE` | 4 seconds | Biomount’s upstream wait budget, independent of the VFS |

The MCP variables apply to every server in the mount process. Use decimal integers satisfying `100 ≤ IDLE_MS ≤ MAX_MS ≤ 120000`. Invalid settings fail before connection. Setting only the idle limit gives a fixed deadline. A directly launched low-level driver without either variable waits up to five seconds.

When the total exceeds the idle limit, rmcp matches `notifications/progress` by connection and request token. Biomount’s stdio server sends a heartbeat about once per second while work is pending. Leave several seconds for scheduling. These messages indicate pending work only. They cannot establish upstream progress or evidence access. Missing or mismatched notifications never extend the idle limit.

On timeout, rmcp attempts cancellation. An outer timer bounds queuing, response and cancellation with at most 250 ms extra for cancellation. File open, other RPCs, scheduling and parsing can add time outside the RPC response budget. The remote operation may still complete. There is no automatic tool retry. A background cache fill can continue after `BIOMOUNT_PENDING`. Check the result before repeating an operation with side effects.

Progress, a successful response and an ordinary file read do not create a citable ReadSet. Use an explicit evidence read or rule evaluation when you need a proof.

## Verify offline

Use this checkout and cached Rust dependencies. Run the following from the repository root. No kernel mount is needed.

~~~bash
cargo test --offline --locked \
  --manifest-path rust/mcpfs/Cargo.toml -p mcpfs-vfs
cargo build --offline --locked \
  --manifest-path tests/vfs_probe/Cargo.toml --example deadlines
python tests/mcpfs_deadlines.py "${CARGO_TARGET_DIR:-tests/vfs_probe/target}/debug/examples/deadlines"
python -m pytest -q tests/test_mcpfs_mount.py -k deadline
~~~

Rust tests cover wrong tokens, silent servers, fixed deadlines, continuous progress to the total limit and late replies after cancellation. The integration probe uses the real VFS and Biomount stdio server with two predictable local delays. A 5.4-second read and a 2.4-second tool call should outlast the 1.8-second idle limit. An eight-second tool call should time out near 6.6 seconds. This probe does not measure FUSE or VM performance.

## Cancellation and saturated queues

A stdio client can cancel a pending tool or resource request with `notifications/cancelled` and its exact string or integer `requestId`. The server skips queued work, stops reporting progress, interrupts waits for upstream futures and suppresses a cancelled response. Work already in a library or an operating system call can still finish. A shared upstream download can complete for other consumers. Cancellation does not undo effects or rewrite audit history.

Pending calls are bounded per session. An overload returns JSON-RPC error `-32001`. Cancelled queue entries count until drained. A blocked progress writer does not own the active-request registry. Output ordering prevents progress messages after a final reply.
