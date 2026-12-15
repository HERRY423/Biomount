# Biomount MCP filesystem runtime

This Cargo workspace imports the runtime crates and associated tests from [openai/mcpfs at 48b359f5](https://github.com/openai/mcpfs/tree/48b359f59fb58b7d679594d42dadaa205fd2e62c) under the accompanying Apache-2.0 license and notice. The original practice examples and build scripts are omitted. The import incorporates Biomount's seven previously separate patches. No build modifies a Git checkout, switches upstream branches or rewrites a lockfile.

Biomount changes include bounded discovery, priority initialization, read-only cache handling, text envelopes, deadline handling, local dynamic lookup, observation, verified backing and a mounted control bridge. See the repository's Linux runtime guide for limitations. Maintain subsequent changes as reviewed source changes. Record a new upstream revision here only after reviewing the complete diff and running the transport tests.
