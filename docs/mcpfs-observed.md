# Check which bytes mcpfs returned

Pass `--observe` to `biomount mount`, or set `MCPFS_OBSERVE=1` when starting the in-tree VFS directly. Observation is off by default. The mount’s `.session/readset.json` lists resource reads and tool calls seen by that VFS instance. Use it to find evidence worth registering. The journal alone cannot show what anyone understood, whether a field informed a result or who endorsed a conclusion.

## Try a single-user Linux mount

Build the in-tree runtime with `bash scripts/install_mcpfs.sh`. Run in a fresh Bash session with FUSE mount permissions. The example reads public documentation and needs no project data. Use a separate directory each time.

~~~bash
set -eu
work=$(mktemp -d)
mnt="$work/bio"
python -m biomount --mode offline mount "$mnt" --observe --background
trap 'fusermount3 -u "$mnt"' EXIT
python - "$mnt" <<'PY'
import json, os, sys
from pathlib import Path

root = Path(sys.argv[1])
doc = root / "resources/bio/about/README.md"
journal = root / ".session/readset.json"
with doc.open("rb", buffering=0) as data:
    print(data.read(12))
    print(json.loads(journal.read_bytes())["resources"])
    data.read()
print(json.loads(journal.read_bytes())["resources"])
for key in sorted(os.listxattr(doc)):
    if key.startswith("user.bio."):
        print(key, os.getxattr(doc, key))
PY
~~~

Reading a prefix and then the rest on one descriptor will typically show `observed_partial` followed by `byte_complete`. Each journal open returns a fresh snapshot. At most eight can be held simultaneously, subject to the adapter’s open and total byte limits. Reading the journal generates no new resource observation. Kernel read-ahead, buffering and client behavior all affect which requests reach the VFS. The length printed by `head` cannot tell you the coverage.

## Inspect metadata separately from file contents

- After opening a small resource, `user.bio.sha256` covers the bytes actually fetched. If the server supplies them through `_meta.biomount`, additional attributes include `user.bio.release`, `user.bio.assembly`, `user.bio.vrs_id` and `user.bio.privacy_class`. Verify provider statements independently. A privacy label alone cannot enforce access control.
- `local/records.parquet` under the mount root exposes `user.bio.projection_id` and `user.bio.merkle_root`. Projections can cover multiple alleles and have no single file-wide `user.bio.vrs_id`.
- Treat missing attributes as unknown. Path attributes may change on refresh. For a particular open, use the content digest associated with that handle.

## Read the journal

`biomount.observed.v1` uses scope `vfs_calls_only`. For a small resource, `fh` identifies one open and `sha256` covers the content pinned at that open. The core server’s `uri_sha256` hashes the UTF-8 resource URI. Named peers use `SHA256("\0peer\0" + hex(SHA256(server_name)) + "\0" + identifier)` for URIs and tool names. Each `\0` is a zero byte. The name and identifier use UTF-8 and the hexadecimal digest uses lowercase. A matching name from a peer cannot stand in for core snapshot evidence.

Each open has independent coverage. Two handles for the same URI cannot combine into a complete read. Entries in `ranges` are half-open byte intervals selected successfully by the VFS, with overlapping, adjacent and repeated reads merged.

| Observation | Meaning |
| --- | --- |
| `open`, `scope=vfs_bytes` | No nonempty read has been recorded. An empty file or a read at EOF stays in this state. |
| `observed_partial` | Some of the file remains uncovered on this handle. Repeating a range adds no coverage. |
| `byte_complete` | The union of nonempty returns on this handle covers every byte. This cannot confirm delivery to an application, human review or citation in a figure. |
| `coverage_overflow` | A tracking limit or inconsistency such as an out-of-bounds range or conflicting identifier prevented reliable tracking. Later reads cannot restore completeness. |
| `scope=paged_bytes` | Successful VFS byte ranges and a projection ID. This cannot identify a row, record or citation. Legacy `open_only` exports carry no ranges. |

`released` is independent of coverage. Closing a handle retains its observations until the VFS shuts down. The journal covers the entire instance. It cannot separate users, PIDs, tasks or guests on a shared mount. Use separate processes and mounts for separate studies.

`tools` stores the handle, tool name digest, argument digest, output digest and `json`, `text` or `error` status for results returned by `Vfs::invoke`. The argument digest covers Rust’s compact JSON object. The output digest covers the raw VFS result bytes, including JSON string encoding for text. Terminal formatting, decoding and line endings may change the display. The journal excludes requests rejected before validation, calls with no returned result and access bypassing this VFS.

## Limits, privacy and citation

An instance retains the first 8,192 resource opens and 4,096 tool results. Each handle has 32 reserved disjoint ranges and can borrow from 16,384 shared slots per mount, up to 4,096 ranges per handle. Reads that bridge gaps release surplus slots. Closed handles retain their ranges and slots. Reading one byte in a block counts only that byte.

Exceeding limits or losing reliable attribution during concurrent reads sets `truncated` to `true`. `dropped_resources` counts omitted opens and `dropped_tools` counts omitted results. Check `truncated` even if both counts are zero. If coverage is incomplete, reduce the scope and repeat in a fresh instance.

The journal omits raw URIs, tool names, arguments and contents. Guessable identifiers, low-entropy inputs, combinations of digests and access sizes can still reveal research interests. Restrict access to trusted users and disable observation on untrusted shared mounts. To retain a snapshot, save it outside the mount under controlled access and check for truncation. The JSON has no signature or rollback protection.

For a formal citation, [read and bind a field on a frozen snapshot](optional-tools.md#2-bind-a-claim-to-a-delivered-field) with `evidence read` and `evidence cite`. See the [workspace reference (Chinese)](zh/evidence-workspace.md#%E6%A0%B8%E5%AF%B9%E5%8E%9F%E5%80%BC%E4%B8%8E%E7%99%BB%E8%AE%B0%E5%BC%95%E7%94%A8). Software can replay registered conditions. Scientific interpretation still requires independent review.

## Incremental export

Open `.session/events.ndjson` for a pinned prefix of the append-only session history. Reopen to see later events. Sequence numbers start at zero. The stream records opens, successful nonempty ranges, releases and tool results. A dropped record or exhaustion of the 16 MiB stream limit produces a terminal truncation event. A client must reject a discontinuous or truncated stream. A saved prefix needs its own trusted digest. Closing a mount discards both views.

`bm.session(observed=...)` accepts either view. For a reviewed draft, copy the export off the mount and use `bm claim draft --observed FILE --expect-observed SHA256`. The selected snapshot must match the URI, size and actual digest. Repeated tool invocations on one handle remain separate observations. A draft still needs an explicit field and predicate before compilation. Cached pages and read-ahead cannot attribute a claim to an application.
