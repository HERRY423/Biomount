# Replay a public review-star receipt offline

Send the standalone HTML viewer through a trusted channel and the SHA-256 of `statement.json` through an independent one. Open the HTML in a modern browser with WebAssembly and Web Crypto enabled for local files. Enter the trusted pin, select or drop the seven JSON files from a [public BCR](bcr.md) and select **Replay claims**. For the [study example](study.md) expect one `now_false` and one `still_holds`.

The page checks the statement and six subject digests, then recomputes public ClinVar star comparisons and graph logic from the included readings. It refuses other fields, gaps and mismatched decisions. It sends no requests and loads no external scripts. For identity, detached signatures, evidence extraction, incomplete observations or other fields, verify the crate with the original snapshots using `bm publish --verify`.

## Rebuild and test

Run in the repository root on Linux with Python 3.9+, Rust and Node.js 22+. The target installation needs network access once.

```sh
rustup target add wasm32-unknown-unknown
cargo build --release --locked --offline --manifest-path rust/claim-engine/Cargo.toml
rustc --edition 2021 --target wasm32-unknown-unknown --crate-type cdylib -O -C panic=abort -C strip=symbols -o decision.wasm rust/claim-engine/src/lib.rs
rustc --edition 2021 --crate-type cdylib -O -o decision.so rust/claim-engine/src/lib.rs
python scripts/build_reviewer.py --wasm decision.wasm --native decision.so --engine rust/claim-engine/target/release/biomount-claim-engine --output review-claims.html
```

The build compares all 250 bytes for the finite test grid in Python, the native Rust CLI, the Python standard-library FFI and WebAssembly. It checks the two historical conditions and rejects a wrong pin, a missing subject and altered proof bytes. This grid covers 0–4 stars, three logical values, status codes and invalid operands. Full graph and biological field extraction remain in Python.
