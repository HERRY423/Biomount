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
