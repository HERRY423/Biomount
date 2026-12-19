# Reuse a Biomount tool session on Linux

`mcpfs serve` starts a persistent MCP stdio server and discovers its catalog once. Each `mcpfs invoke` calls a tool in that session through a local Unix stream socket. This works without mount permissions, `/dev/fuse` or a network port. The Rust helper checks peer UIDs and uses per-session credentials. Native macOS and Windows have yet to be verified.

## Call a tool without mounting

Run from the repository root with Biomount available, the in-tree Rust workspace and cached Rust dependencies. These commands build just the tool helper. For the full runtime, run `bash scripts/install_mcpfs.sh`.

~~~bash
cargo build --offline --locked --release \
  --manifest-path rust/mcpfs/Cargo.toml -p mcpfs
bin="${CARGO_TARGET_DIR:-rust/mcpfs/target}/release/mcpfs"
~~~

This subshell starts the service in a private temporary directory, queries the local HBB record twice and stops the service. Use the tool filename under `tools/`, such as `gene_lookup`. Success returns JSON or raw text. A failure exits with a nonzero status. Structured tool errors still appear on standard output.

~~~bash
(
  set -eu
  run=$(mktemp -d /tmp/biomount.XXXXXXXX)
  sock="$run/tools.sock"
  BIOMOUNT_GENES=HBB "$bin" serve --ctl-sock "$sock" --initialize-first -- \
    python -m biomount --mode offline serve --classic &
  pid=$!
  cleanup() {
    kill "$pid" 2>/dev/null || true
    wait "$pid" || true
    rmdir "$run"
  }
  trap cleanup EXIT
  for i in $(seq 1 300)
  do
    test -S "$sock" && test "$(stat -c %a "$sock")" = 600 && break
    kill -0 "$pid"
    sleep 0.05
  done
  "$bin" invoke --ctl-sock "$sock" gene_lookup '{"gene":"HBB"}'
  echo '{"gene":"HBB"}' | "$bin" invoke --ctl-sock "$sock" gene_lookup --pretty -
)
~~~

## Reuse tool scripts on a mount

With FUSE, add `--ctl-sock` to expose tools in the same VFS session. The socket must stay outside the mount. Unnamed servers keep their usual behavior. A multiserver mount requires managed local stdio peers. The socket calls only the named `core` server using original tool names. The example needs the current `mcpfs-fusefs` binary.

~~~bash
run=$(mktemp -d /tmp/biomount.XXXXXXXX)
python -m biomount --mode offline mount "$run/bio" --ctl-sock "$run/tools.sock" --observe --background
MCPFS_CTL_SOCK="$run/tools.sock" "$run/bio/tools/gene_lookup" --gene HBB
cat "$run/bio/.session/readset.json"
fusermount3 -u "$run/bio"
~~~

For multiple servers, use `mcpfs invoke --ctl-sock PATH NAME JSON` to call the core explicitly. A tool path alone cannot reliably identify the target server. Named sessions therefore reject forwarding through the environment variable. Unset `MCPFS_CTL_SOCK` when directly calling other servers’ tool files so the kernel can dispatch by path.

In an unnamed session, generated scripts call `mcpfs invoke TOOL_PATH`. With `MCPFS_CTL_SOCK` set, the helper extracts the name from `tools/NAME` and uses the specified socket. Set this variable for a single command to avoid sending a same-named tool to another session. Socket errors produce no automatic retry or fallback. Without the variable, the helper uses ioctl. Both paths go through `Vfs::invoke`. When [observation](mcpfs-observed.md) is enabled, the journal records input and output digests. Standalone `serve` exposes no interface for reading `.session` or arbitrary files.

## Deadlines and access controls

- `mcpfs serve --ctl-sock PATH` defaults to five seconds idle and 30 seconds total when both MCP deadline variables are unset. Matching progress can extend the idle wait only. See [deadline settings](mcpfs-deadlines.md) when either is set. Override both with `--fast-fail-s 4` for a fixed four seconds. Values must be integers from 1 to 120. Place this flag right after the socket path. Optional flags follow in order, `--catalog-budget-mib M`, `--max-nodes N` and `--initialize-first`, followed by `-- PROGRAM [ARGS...]`.
- Limits apply to each MCP request. Biomount’s upstream `BIOMOUNT_DEADLINE` defaults to four seconds and can be raised separately. `BIOMOUNT_PENDING` may still occur. After a timeout, disconnection or oversized response, check whether an operation with side effects ran before retrying.
- Use an absolute path under a mode `0700` directory owned by the effective user. The immediate parent cannot be a symbolic link. The server refuses to overwrite existing entries. The client requires a mode `0600` socket owned by the current user. Both peers verify the other’s effective UID. Normal shutdown on SIGINT or SIGTERM removes the server’s socket. After a crash, start with a fresh private directory.
- Processes under the same UID with access to the credential can invoke every exposed tool under the server’s credentials and policy. Use separate accounts for separate tenants. Never transfer connected descriptors. The control protocol does not accept shell commands, server addresses or file paths as routing instructions. Tool arguments remain subject to server permissions.
- Each connection permits one call. Up to eight run concurrently. A ninth receives a busy response before uploading arguments. Tool names use 1–255 bytes. Arguments must be a JSON object of at most 1 MiB. Responses may contain up to 16 MiB. Reading a request and sending a response each have five-second limits. Clients allow up to 130 seconds for the reply to cover the longest configurable MCP request. Invalid, truncated and trailing data are rejected.

The server creates `PATH.token` with 32 random bytes and mode 0600. The helper reads it from the same private directory as the socket. Never copy this file, pass a token on the command line, or distribute it with a report. A normal shutdown removes the socket and credential. A crash may leave both behind. Use a new directory for every session. Processes sharing an account may be able to read the credential.

After peer and directory checks, read one admission byte. `0xa2` means the server is busy and no request has been accepted. On `0xa1`, send the 32 credential bytes, then wait for `0xa1` (unnamed) or `0xa4` (explicit named core only) before sending any tool name or arguments. `0xa3` rejects the credential. Older helpers must be upgraded with the server.

For a custom client, encode byte lengths in big-endian order. Send the name length (u16), JSON length (u32), UTF-8 tool name and JSON body. Close the write half of the connection. The server waits for EOF before invoking a tool. Read the status (u8), body length (u32) and body. Status 1 means JSON success, 2 means a JSON error and 3 means text encoded as a JSON string. Check the server UID and endpoint permissions before sending arguments.

## Verify offline

~~~bash
python tests/mcpfs_control.py "$bin"
~~~

The script uses the real offline Biomount stdio service to check results, errors, concurrency, malformed frames, permissions and shutdown cleanup. A simulated 5.5-second service tests progress extension and a four-second fixed deadline. Each raw socket call uses a new connection. Command-line measurements include starting the process and collecting output. Each timed query checks the HBB identifier. These results describe this small local query and host load. They do not predict network service latency, FUSE throughput or other platforms.

### Sample timings

The test used Linux x86-64, Python 3.12.14, a Rust release build and a four-CPU container quota. Each run measured 31 direct socket calls, 31 helper invocations and 11 fresh Python processes. Values are median / P95 in milliseconds by nearest rank. For 11 samples, P95 is the maximum. Builds and tests ran concurrently during the first three batches. The first two used a standalone helper build. The third used the same helper from a full workspace build.

| Run | Socket in the same process | Fresh `mcpfs invoke` | Fresh `python -m biomount … call` |
| --- | ---: | ---: | ---: |
| First | 1.075 / 2.631 | 5.635 / 7.370 | 216.861 / 385.005 |
| Second | 2.395 / 173.858 | 48.998 / 223.793 | 464.014 / 708.730 |
| Third | 1.113 / 15.258 | 6.201 / 25.932 | 215.585 / 330.779 |
| After builds and tests | 0.741 / 1.170 | 4.984 / 7.194 | 179.495 / 298.417 |

Across four batches the simulated slow tool succeeded in 5.520–5.594 seconds. Fixed deadlines produced timeouts in 4.013–4.020 seconds. Direct calls had medians below 5 ms, but high-percentile latencies rose sharply on a busy host. The full CLI includes process startup and cannot guarantee a 5 ms response.
