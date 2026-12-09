# mcpfs compatibility

The supported revision is pinned in [the installer](../scripts/install_mcpfs.sh).
The recorded VFS probe used commit 48b359f59fb58b7d679594d42dadaa205fd2e62c.
The protocol tests, userspace VFS probe and Linux kernel smoke test exercise different entry points.

| Behavior | Biomount handling | When to revisit |
| --- | --- | --- |
| Skill discovery reads the directoryRead setting on the pinned client. | Initialize explicitly advertises false. Skills are read individually and verified by digest. | When updating the pin, check upstream's handling of an absent setting and support for individual skill resources, then run the compatibility tests. [Client source](https://github.com/openai/mcpfs/blob/48b359f59fb58b7d679594d42dadaa205fd2e62c/vfs/src/mcp.rs) · [upstream issue search](https://github.com/openai/mcpfs/issues?q=directoryRead) |
| The pinned client applies a short MCP request deadline. | The server can return BIOMOUNT_PENDING while an HTTP worker continues and fills its cache. | Recheck the upstream request budget when updating the pin. Preserve compatibility with clients using a short deadline. [Upstream repository](https://github.com/openai/mcpfs) |

On a FUSE-capable Linux runner, build with the installer and run
~~~bash
python3 tests/fuse_smoke.py
~~~
The test lists tools, reads the panel, invokes a mounted executable, observes
PENDING and retries the same command. A local fixture controls the completion
time. Exit 77 identifies an unavailable host capability. The scheduled and
manually dispatchable workflow treats any nonzero exit as an unsuccessful run.

The installer and userspace probe apply the same two overlays at the pinned revision. Named mounts with an explicitly materialized Biomount catalog reserve space for the server directory and its merged projection. A peer configured with `--initialize-first` uses the MCP `initialize` handshake. BioMCP CLI 0.9.3 requires this first message. Other peers keep automatic protocol negotiation.

The mount preserves a server's resource cache across calls to tools with an explicit `readOnlyHint: true`. Updated-resource notifications, TTL expiry and mutating or unannotated calls invalidate the appropriate cache. For a result marked `_meta["biomount/rawText"]` the mount emits text only when the single unannotated text block matches `structuredContent.text` byte for byte. Wrapped provenance and JSON tools retain structured output.

With BioMCP CLI 0.9.3 on PATH, `python3 tests/fuse_smoke.py --federation` mounts three independent servers, exercises colliding tool names, checks the output-schema xattr and changes an installed literature release while a file is open. The test requires a new open to observe the release change before the five-second TTL and verifies the original handle still reads the old bytes.
