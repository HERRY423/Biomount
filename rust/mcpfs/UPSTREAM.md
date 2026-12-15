# Biomount MCP filesystem runtime

This Cargo workspace imports the runtime crates and associated tests from [openai/mcpfs at 48b359f5](https://github.com/openai/mcpfs/tree/48b359f59fb58b7d679594d42dadaa205fd2e62c) under the accompanying Apache-2.0 license and notice. The original practice examples and build scripts are omitted. The import incorporates Biomount's seven previously separate patches. No build modifies a Git checkout, switches upstream branches or rewrites a lockfile.

Biomount changes include bounded discovery, priority initialization, read-only cache handling, text envelopes, deadline handling, local dynamic lookup, observation, verified backing and a mounted control bridge. See the repository's Linux runtime guide for limitations. Maintain subsequent changes as reviewed source changes. Record a new upstream revision here only after reviewing the complete diff and running the transport tests.

## Package the Linux executables

On a trusted, native GNU/Linux build host, use Python with `wheel==0.48.0` and run

```sh
bash scripts/install_mcpfs.sh
python scripts/distribution.py runtime --version 0.3.0 \
  --binaries rust/mcpfs/target/release --out dist/native
(cd dist/native && sha256sum --check SHA256SUMS)
python -m pip install --no-index --no-deps dist/native/*.whl
mcpfs-fusefs --capabilities-json
```

The separate `biomount-mcpfs` wheel and tarball target the build host's ABI.
Review the manifest hash out of band and check libc and shared libraries
before installing. A Linux platform tag alone cannot guarantee compatibility.
The Ubuntu 24.04 build targets x86-64, glibc 2.39 and OpenSSL 3. Each archive
includes the license notices, lock file, dependency inventory, binary digests
and observed capabilities. Packaging executes the three local binaries.
CI retains review artifacts only. The pure Python package and `biomountd`
can run independently of this optional component.
