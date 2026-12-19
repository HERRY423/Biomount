# Replay public claims offline

Send the standalone HTML viewer through a trusted channel and the SHA-256 of `statement.json` through an independent one. Open the HTML in a modern browser with WebAssembly and Web Crypto enabled for local files. Enter the trusted pin, select or drop the seven JSON files from a [public BCR](bcr.md) and select **Replay claims**. For the [study example](study.md) expect one `now_false` and one `still_holds`.

The page checks the statement and six subject digests. It validates the included readings and replays graph logic, ClinVar stars and classification, gnomAD allele frequency, RNA q and log fold change, and selected workflow cells. Missing premises force an undetermined verdict even if another term decides the Boolean expression. Inconsistent outcomes and unsupported measurements fail. No external scripts or network calls are required.

For an OpenSSH Ed25519 signature include `statement.sig`, enter the expected identity and provide the separately trusted public key. Use a browser with Ed25519 Web Crypto support. Preserve an independent statement pin even for signed material. Browser replay covers the supplied readings. Use the CLI with original inputs to repeat extraction, verify a Sigstore bundle or check fields outside the supported subset. A signature identifies a key holder. Scientific endorsement requires independent review.

For [discovery sessions](discovery.md), each claim has one support predicate and one refutation predicate. The viewer checks both readings per edition and shows the resulting four-state transition. A [linked plan](planning.md) also embeds the full proof graph in the statement. For other named sessions add `--full-graph` to both `bm publish` and its verification call. Choose a claim, expand its dependencies and compare readings across editions. The viewer replays numeric and label predicates, supplied Bayes factors, fixed effects and declared BH families. Try each outcome on an open node and inspect the new root. A probe restores the original graph after each answer. For new scoped readings, select **Check cutoff** to test what follows from a recorded inequality. **Try value** applies one hypothetical reading to all thresholds on that field. The page lists changed claims and discards the temporary graph. Use [preflight](planning.md#try-a-preflight) for cost rankings and joint search.

The browser verifies the included readings against the graph and paired projection. Use the original lock and observations to verify the extraction, source completeness and manuscript links.

## Rebuild and test

Run in the repository root on Linux with Python 3.9+, Rust and Node.js 22+. The target installation needs network access once.

```sh
rustup target add wasm32-unknown-unknown
cargo build --release --locked --offline --manifest-path rust/claim-engine/Cargo.toml
rustc --edition 2021 --target wasm32-unknown-unknown --crate-type cdylib -O -C panic=abort -C strip=symbols -o decision.wasm rust/claim-engine/src/lib.rs
rustc --edition 2021 --crate-type cdylib -O -o decision.so rust/claim-engine/src/lib.rs
python scripts/build_reviewer.py --wasm decision.wasm --native decision.so --engine rust/claim-engine/target/release/biomount-claim-engine --output review-claims.html
```

The build compares all 250 bytes for the finite test grid in Python, the native Rust CLI, the Python standard-library FFI and WebAssembly. It checks the two historical conditions and rejects a wrong pin, a missing subject and altered proof bytes. This grid covers 0–4 stars, three logical values, status codes and invalid operands. A separate 912-case grid compares typed native FFI and WebAssembly results with Python, including adjacent floating-point values around 0.05, invalid ranges, categorical comparisons and explicit gaps. The build also checks mixed fields, frequency, missing data and a signed two-table comparison, including rejection with the wrong key. The four-valued kernel has 150 checks across Python, native FFI and WebAssembly, including invalid operands and operation IDs. All 16 transitions are replayed from paired BCR receipts. The build compares individual counterfactual outcomes on a 23-node linked study in signed and unsigned form. It rejects inconsistent posteriors, adjusted probabilities and root mappings even with a new statement digest. A second study replays public VCF and expression records and checks that a manuscript reference belongs to the selected claim. The viewer reports how many premise states changed and how many graph nodes the incremental update visited. The build also compares 576 indexed and individual threshold implications and 135 factor marginals across Python, native Rust and WASM. It checks paired thresholds with a single value and rejects simulation priors substituted for readings. Original evidence extraction remains in Python.
