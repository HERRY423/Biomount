# Offline proof browser

`bm report build` turns an existing result directory into one private HTML file. Open it in a current browser to inspect old and new values, filter outcomes and follow fields back to selection receipts. The browser requires no account, mount or hosted service. Its content security policy permits only the bundled, hash-pinned script and stylesheet and blocks network requests.

## Try the historical exercise

[Verify a practice signature](demo/README.md) without installing Biomount. The practice key is part of the exercise. Keep your own public key and identity separate when verifying real reports.

```bash
work=$(mktemp -d)
bm watch --demo --out "$work/audit"
bm report build "$work/audit" --out "$work/review.html"
```

Open `review.html` locally. The demo lists three findings and four uncovered fields. Expand a finding to see the source pointer and revisions, where available. A match links a record to an advisory. Uncovered fields remain unknown. Identifier-only hits from manuscripts or VCFs are leads for review. Old and new values come from the advisory. An unavailable value must stay missing.

Use the search box for a field, value, node or receipt. **Expand proofs** opens the evidence sections. Printing includes the visible results with their details expanded. Above 200 items, the browser renders 50 per page and prints the visible page only. The filter searches the entire list. Use **Provenance** to compare the full artifact ID with an independently trusted record.

## Compare frozen evidence

Continue the [public comparison walkthrough](grounded-reports.md#reproduce-the-public-comparison) in the same Bash session. Here `inputs` contains trusted rules and two snapshot paths.

```bash
bm report build "$work/table" --out "$work/evidence.html" "${inputs[@]}" --table
```

Supply `--expect "$TRUSTED_ID"` when you have an independent ID. Use `--template FILE` to require a specific narrative or anchored template. A comparison `--workspace DIR` can replace `--baseline DIR --current DIR`. Supplying the evidence and `--rules FILE` requests a full local replay and byte comparison. Retain the producing software version. Implementation changes can alter proof bytes and prevent a replay.

| Directory from | Pin with `--expect` | Checks without replay |
| --- | --- | --- |
| `bm watch … --out DIR` | `audit_id` | Single audit digest, result states and match/review counts. The audit alone is embedded. Sidecar text and tables are ignored. |
| `bm report verify … --out DIR` | `report_id` | Report v1 or v2 file manifest, evaluation ID, predicate comparisons, proof branches, counts and read receipt links. Expand the rendered text to inspect slot bindings. |
| `bm claim … --out DIR` with v3 rules | `evaluation_id` | Evaluation and file digests, reconstructed rule graph, three-valued decisions, unresolved leaves, witnesses and cited selections. |

For a claim graph, use the evaluation directory directly. Pass its v3 rules and trusted comparison inputs for a replay. Each rule identifies a root, operator edges and shared leaves. A decisive child can establish a logical value while another branch lacks evidence. In that case the review status stays **undetermined**. The witness follows the declared child order.

The viewer displays receipt metadata, including family size where recorded. Only replay against trusted frozen inputs can recompute the applicable BH families and source selections. Neither the viewer nor a signature validates an author's interpretation or establishes clinical suitability. For a watch audit, rerun the original watch command against trusted inputs for an independent comparison. Batch subscription summaries are outside this viewer's scope.

## Verify signatures and the exported file

For [signed reports](grounded-reports.md#replay-trust-and-signatures), require an external OpenSSH trust file during the build.

```bash
bm report build "$work/signed" --out "$work/review-signed.html" \
  --identity "$PRINCIPAL" --allowed-signers "$TRUST" "${inputs[@]}" --table
```

For a standalone graph or audit, the builder can sign the original source
bytes and embed the signature without changing the input directory.

~~~bash
bm report build "$work/audit" --key "$KEY" --identity "$PRINCIPAL" --out "$work/signed-audit.html"
~~~

Use `audit.sig`, `claims.sig` or `proof.sig` beside the corresponding JSON for
an existing signature. Use `--identity` with `--allowed-signers` for verification.
Each artifact type has a separate OpenSSH namespace. Signing an audit identifies
the author of that audit. Verify any underlying feed with its own trust root.

The command returns JSON with the source ID, number of items, pin status, signature status, replay status and SHA-256 of the HTML. A signature present without an allowed-signers file is **unchecked** at build time. Keep the HTML digest separately and compare it before opening someone else's copy. For example, run `sha256sum review-signed.html` on Linux. Replacing the entire HTML could replace both the evidence and the checking code.

The browser uses WebCrypto to rehash the embedded canonical ID input, bound files and initial review text. For any supported OpenSSH Ed25519 signature, enter the expected principal and their independently trusted public key line starting with `ssh-ed25519`. The browser verifies the domain-separated SSHSIG proof against that key. It does not apply an allowed-signers policy, revocation checks or key discovery. Never paste a private key. If browser cryptography is unavailable, use the command-line signature check. This implementation uses native WebCrypto without a WASM runtime.

For a [research memo](report-compiler-v2.md), the viewer checks the strict evidence ID and the separate narrative digest. The ledger appears first. The amber notice stays visible after a valid signature. If an integrity check fails, the viewer hides the evidence and disables verification. Changing the supplied key or signer clears an earlier signature result. A malicious replacement of the entire HTML file can replace its checks as well. Always verify that file externally.

The HTML contains all report or evaluation files, including hidden details and receipt data. Filtering does not redact them. Watch output may contain local labels or research dependencies. Keep it within the authorized audience. The builder refuses marked sample or redacted claim evaluations, creates a new `.html` outside the source directory with owner-only permissions on POSIX, and rejects invalid inputs without echoing their contents. The viewer accepts up to 128 MiB of source artifacts, 100,000 watch findings and 384 MiB of generated HTML. Compiler and graph limits apply independently. Large files need sufficient browser memory for decoding and hashing.
