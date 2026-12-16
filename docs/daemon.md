# Reuse an offline Biomount process

Install the Python wheel. The daemon needs only the standard library. It runs as your user with offline policy. It opens a Unix stream socket on Linux and macOS, or a named pipe on Windows. It has no TCP listener. This interface is for local clients. For an MCP host that expects stdio, use `bm serve` instead.

## Start a session

Choose a **new** directory under private local storage. The daemon creates it. In one terminal run

~~~sh
biomountd serve ./review-session
~~~

In a second terminal under the same parent directory, inspect the available methods and read one local field.

~~~sh
biomountd request ./review-session resources/templates/list
biomountd request ./review-session resources/read '{"uri":"bio://gene/HBB/record.json"}'
biomountd request ./review-session tools/call '{"name":"gene_lookup","arguments":{"gene":"HBB"}}'
biomountd request ./review-session shutdown
~~~

For sensitive parameters, pass `-` as the last argument and write one JSON object to standard input. An in-process Python client can use `from biomount.daemon import request` and call `request(directory, method, params)`. The CLI pays a Python startup cost on every invocation.

For a burst of calls from the same Python thread, reuse the authenticated connection.

~~~python
from biomount.daemon import channel

with channel("./review-session") as call:
    templates = call("resources/templates/list")
    record = call("resources/read", {"uri": "bio://gene/HBB/record.json"})
~~~

Each connection accepts at most 1,024 requests. Send each complete request within five seconds of the previous reply or authentication. Close a connection before leaving it idle. Open a separate channel per worker. A call that times out may have completed on the server. The client invalidates the channel and never resends such a call. Permission checks, range verification and audit entries still apply to every request.

Select one of `--project FILE`, `--snapshot DIRECTORY` or `--workspace DIRECTORY` at startup. An unqualified session honors a configured project or snapshot. The dynamic gene templates resolve within the selected project or frozen view. Workspace aliases point to the current revision. Frozen views expose resources only. Use canonical URIs to read a specific revision. Project tool permissions follow the existing MCP policy. A tool input can never supply a path to a new projection or change the session's network policy.

A session without a project, snapshot or workspace can reuse up to 128 successful gene resource responses of at most 32 KiB each. Concurrent requests for the same URI share a successful load within that session. Other URIs can proceed independently. A failed load releases waiters and leaves no cache entry.

The first response advertises at most five seconds of validity. Later hits return only the remaining lifetime. Reads never extend a cache entry. Each request still creates an audit row with a `cache_hit` flag. Tool calls, status, scoped evidence and verified ranges always go through their original handlers.

## Read verified ranges

Pass `--projection TABLE --expect TRUSTED_ID` together when starting a session. Use a v2 projection with its independent 64-digit lowercase hex digest. A projection can hold a Parquet table or a single pinned opaque file. The manifest binds the filename and its Merkle root. The RPC accepts only an offset and a length. Anyone authorized for the session can access the entire selected file, independently of project selection. For example

~~~sh
biomountd request ./review-session pages/read '{"offset":65532,"length":16}'
~~~

The response contains the projection ID, table size, offset, base64 bytes and SHA-256 of the returned slice. Reads are bounded to 1 MiB and may be short at EOF. Every call verifies the requested blocks and proof against the pinned root. This check covers the touched bytes only. It does not validate publisher identity, assign a row to a claim or parse the table.

The daemon retains at most 64 verified data blocks and proof pages combined for one projection. Every request reads the touched blocks and proof pages from the original descriptors. If the bytes and expected digest match a cached entry, the daemon can reuse the previous hash check. Timestamps never establish equality. The RPC audit flag `cache_hit` counts reused gene responses only. Independent page reads use positional I/O where available. On Windows a short lock protects each seek and read pair. Session shutdown drains workers before clearing the cache and closing the files.

## Credentials, capacity and audit

The private session directory holds a 32-byte random credential. The client and daemon prove possession with HMAC-SHA256 and fresh nonces. Unix also checks the peer user. On Windows the server explicitly sets the current user as owner of the directory, credential and log when it creates each entry. Each entry has a protected access list for this user. The named pipe exchanges byte messages only. The daemon verifies the owner and stored permissions on the directory, credential and log before writing. Clients recheck the directory and credential before connecting. Links, additional grants beyond the current user and LocalSystem, and filesystems without Windows access control are unsupported. Do not share a login, copy session credentials or use a network filesystem. An account that can read the credential can make calls. Start a fresh directory after a crash.

Up to eight connections can run at once by default. Use `--clients N` for a limit from 1 to 64. A busy response arrives before any work is accepted. There is no automatic retry of calls with an unknown outcome. RPC requests are limited to 1 MiB, responses to 16 MiB.

The append-only `audit.ndjson` records local RPC outcomes in completion order. It contains a sequence, method, status, and hashes of the request and response. It excludes arguments, results, credentials and failed authentication attempts. Digests may still reveal low-entropy inputs. Keep the log private. Shutdown removes the credential and socket. It leaves the audit for local review. Monitor disk space during long sessions. Audit rows have no signature and do not establish a field citation or application read coverage. For exact VFS observations see the [mount journal](mcpfs-observed.md).

## Planning for concurrent clients

For short local calls on Linux or macOS, try the optional Unix socket multiplexer.

~~~sh
biomountd serve --multiplex --projection TABLE --expect TRUSTED_ID ./short-session
~~~

One event loop handles framing, peer checks and authentication. It also serves small unscoped `gene_lookup` and dynamic gene reads, pings, shutdown and verified pages up to 64 KiB. Requests larger than 4 KiB, longer page reads, scoped tool and resource calls and other operations run in the bounded worker pool with the caller's policy context. All calls use the same request validation, data verification and synchronous audit path. A partial frame has a single five-second deadline, including its header. Shutdown drops incomplete frames and drains accepted work.

Use this option on responsive local storage. Cold lookups, storage stalls and synchronous log writes can delay other sessions on the same event loop. The default threaded mode remains preferable for slow or highly variable local queries. Windows named pipes always use the default threaded mode. The earlier measurements below used threaded sessions.

Reuse one authenticated connection per worker. Measure latency under your expected CPU load. Eight warm clients sharing one daemon missed the 5 ms target in every trial on a Linux host with a four-CPU quota. A trial met the target only if the 95th percentile was below 5 ms for each of three operations, an offline HBB tool call, a resource read and a verified 4 KiB range crossing a block boundary.

| Background inference | One daemon | Four daemons | Eight daemons |
| --- | ---: | ---: | ---: |
| None | 0/12 | 10/12 | 11/12 |
| One shared CPU thread | 0/12 | 10/12 | 8/12 |
| Four shared CPU threads | 0/12 | 0/12 | 0/12 |

These are counts of passing trials. The competing workload repeatedly processed 64-token prompts with llama.cpp and a quantized Qwen3.5-9B checkpoint. Separate sessions reduced contention for some workloads. Four daemons used about 96 MiB of combined resident memory, compared with 25 MiB for one. Each requires its own private directory, credentials and journal. There is no global event order across these journals. If you need one audit sequence, keep a single session and budget for queueing.
