# Find affected claims with SQLite

The dependency manifest from a verified claim evaluation is the source of truth. The index returns candidate ordinals in the original claim order. It cannot attest to an outcome. Always replay the affected evidence before making a decision.

```sh
bm claim index build --dependencies evaluation/dependencies.json \
  --dependencies-sha256 "$VERIFIED_DEPENDENCIES_DIGEST" --out private/index.sqlite
bm claim index query --index private/index.sqlite --expect "$TRUSTED_INDEX_DIGEST" \
  --changed 'gene/HBB/record.json' --dependencies evaluation/dependencies.json
```

Use the exact keys from the dependency manifest. Pass multiple `--changed` arguments for a union. An unknown key, an empty query or a mismatch fails closed. Omit `--dependencies` on query to receive only ordinals. When present the graph is checked against every edge, both pins and the ordered claim identities. Obtain the expected digest from a trusted build or an authenticated handoff.

The database stores SHA-256 hashes of keys, the ordered identity digest, ordinals, counts and release pins. A small dictionary can reveal likely keys. Keep it private. The builder refuses to replace an existing generation. Readers authenticate a bounded copy before connecting, reject extra tables, triggers and malformed postings, then reuse a read-only memory image. The source file can be moved without changing the open reader. Opening verifies the entire file, so use one reader for repeated lookups.

```python
from contextlib import closing
from biomount.claim_index import Index

with closing(Index("private/index.sqlite", trusted_digest)) as reader:
    print(reader.query(changed_keys))
```

Rebuild old BMIDX001 indexes from the verified dependency manifest. The old binary parser, native library loading and `--native` options have been retired. No compiler is required for dependency lookup. The standalone Rust scalar evaluator remains experimental and does not evaluate claim graphs.

Run `python rust/claim-engine/benchmark_index.py --claims 100000` to compare full-scan parity and fresh-process, open and warm lookup costs on synthetic rules. These timings exclude proof replay and do not measure user demand.
