# Verify a research handoff offline

[Quickstart](quickstart.md) · [Signature checks in HTML](report-browser.md#verify-signatures-and-the-exported-file) · [中文指南](zh/manual.md#跨机构签名与离线验签)

A recipient can check the files, identify the signer and establish when the signature already existed. Each check needs independent trust material.

| Question | What the recipient needs | What to check |
| --- | --- | --- |
| Is this the intended revision? | An independently saved snapshot, workspace or bundle ID | `--expect` rejects an older valid bundle with a different ID. |
| Did an authorized key sign the receipt? | An OpenSSH allowed-signers file maintained by the recipient and the expected principal | `attest verify` checks both the signature and directory. `impact trace --bundle` can also verify the receipt before tracing a claim. |
| Did a time-stamp authority observe the signed receipt digest? | An RFC 3161 response and the trusted authority’s PEM certificate chain | Supply `--timestamp` and `--tsa-ca` together. Inspect `timestamp_verified` and `tsa_time`. |

A signature binds the declared identity to specific bytes. Interpretation, clinical suitability and redistribution rights still require independent review. Receipts provide no encryption. Keep the evidence read-only. Store keys, trust files and receipts outside that directory. Review source terms and project permissions before transfer.

## Sign a synthetic example

Run these commands in one Bash session at the repository root with Python 3.9 or newer. The bundled example needs no downloads. They require OpenSSH with `ssh-keygen -Y sign` and `-Y verify`. This exercise creates a temporary unencrypted key. For real data use a controlled signing key and provision the recipient’s trust file independently. Never trust a public key solely because it arrived with the bundle.

~~~bash
set -eu
work=$(mktemp -d)
run="$work/demo"
export BIOMOUNT_MODE=offline
python examples/rna/release_demo.py --work "$run" > "$work/events.json"
ssh-keygen -q -t ed25519 -N '' -f "$work/demo-key"
printf 'review@example.org namespaces="biomount-evidence-v1" %s\n' \
  "$(cat "$work/demo-key.pub")" > "$work/allowed_signers"
bundle_id=$(python -c 'import sys,json; print(json.load(open(sys.argv[1]))["bundle_id"])' "$run/handoff.json")
python -m biomount attest sign "$run/handoff" --key "$work/demo-key" \
  --identity review@example.org --expect "$bundle_id" --out "$work/proof.json"
~~~

## Verify as a recipient

Continue in the same shell. The following commands use an empty data directory so verification depends only on the handoff, its receipt and the independently trusted material.

~~~bash
export BIOMOUNT_DATA_DIR="$work/empty"
python -m biomount attest verify "$run/handoff" --receipt "$work/proof.json" \
  --identity review@example.org --allowed-signers "$work/allowed_signers" --expect "$bundle_id"
python -m biomount impact trace --bundle "$run/handoff" --claim figure-2a \
  --receipt "$work/proof.json" --identity review@example.org \
  --allowed-signers "$work/allowed_signers" --expect "$bundle_id"
~~~

Check the verified identity and bundle ID. The trace follows `figure-2a` through the registered steps and outputs. The sender and recipient can select different interface languages. Replay checks the original rendered bytes. Claim text supplied by researchers stays in its original language.

Both `attest sign` and `attest verify` also accept an individual snapshot or a workspace from `workspace build`. Verification checks the manifest, file inventory and individual digests. For a workspace or handoff, it replays comparisons using a compatible implementation. It never executes scripts bundled with the handoff. Keep the producing software version available. For an unsigned historical bundle use `biomount impact verify --bundle DIR --expect ID`. Signature verification requires the complete set of receipt, principal and trust file.

The receipt contains an [in-toto Statement v1](https://github.com/in-toto/attestation/blob/main/spec/v1/statement.md) and an OpenSSH signature. Its `subject` binds the SHA-256 of the original manifest bytes. Its `predicate` binds the object type, project version ID, signer identity and the signer’s self-reported UTC time. The signed input is the UTF-8 output of `projects.json_bytes(statement)` in namespace `biomount-evidence-v1`. Keep the canonical JSON bytes intact. A signature alone lacks an independent clock, so `timestamp_verified` defaults to `false`.

## Check an independent time stamp

If your institution provides a time-stamp authority, use OpenSSL to prepare a local request. This command sends nothing.

~~~bash
openssl ts -query -data "$work/proof.json" -sha256 -cert -out "$work/proof.tsq"
~~~

Obtain the response through your approved channel. Append `--timestamp proof.tsr --tsa-ca approved-tsa.pem` to the verification command. OpenSSL checks the signature, certificate chain and digest of the complete receipt. Biomount checks the algorithm and time fields. Supported digests are SHA-256, SHA-384 and SHA-512. A verification failure returns a nonzero exit code. The authority’s time establishes only that this signed receipt existed by then. Verification does not query online revocation services or transparency logs.

## Store and copy evidence

Within one subscription, standalone workspace or handoff, POSIX hard links can share identical read-only files of at least 4,096 bytes. A new workspace has no links back to its source snapshots. An exported handoff has none back to the subscription. If links are unavailable, Biomount writes separate copies.

Use an archive format that preserves hard links when storage matters. Extracting a ZIP can produce multiple copies without changing file contents or IDs. A forced edit to a shared inode changes every link in that directory. Export to a fresh writable path before editing.

## Managed BioMCP

The optional bridge was checked with BioMCP CLI 0.9.3 on Linux. Install a trusted local copy of `biomcp` and the pinned mcpfs binary. Use a fresh shell for the following example. Running the tools will submit the approved identifier to MyGene.info or UniProt. The offline walkthrough above requires none of these calls.

~~~bash
project=$(mktemp)
cat > "$project" <<'JSON'
{"format":"biomount.project.v1","name":"public-panel","assembly":"GRCh38",
 "privacy":"private","allow_public_ids":true,"genes":["TP53"],"proteins":["P04637"]}
JSON
python -m biomount mount "$HOME/bio" --project "$project" --mode private \
  --govern-peers --with-biomcp --biomcp-public --background
"$HOME/bio/wide/tools/get" '{"entity":"gene","id":"TP53","json":true}'
"$HOME/bio/wide/tools/search" '{"entity":"gene","query":"TP53"}'
"$HOME/bio/wide/tools/get" '{"entity":"protein","id":"P04637"}'
python -m biomount audit egress
fusermount3 -u -- "$HOME/bio"
~~~

- The public profile requires all three peer flags and a live project with `allow_public_ids=true`. A stricter parent policy still applies. Offline mounts, snapshots, workspaces and projects with sample-derived gene or protein lists cannot enable the bridge.
- Only exact project gene symbols confirmed by the local catalog and primary UniProt accessions listed in the project are accepted. The only optional field is a Boolean `json`. The broker refuses free text, variants, user-supplied URLs and extra sections. A future change in the upstream request shape requires a new review.
- The child runs in a separate network namespace. A loopback listener created there is passed to the parent. One authorized call permits one matching GET. The parent builds the HTTPS request from a fixed template, checks the source policy, records the decision before sending and refuses redirects. Caller headers, metadata and arbitrary commands never become HTTP requests. Optional Open Targets context receives a local denial. This can appear as a denied broker request even when the main lookup succeeds.
- This is network isolation for trusted programs. The child retains the operating system user's filesystem permissions. Its results are live peer responses. Freeze evidence through a supported project adapter before relying on a result in a tracked claim.
- The stdio gateway tracks up to 32 requests, limits a frame to 8 MiB, expires requests after 60 seconds and discards malformed peer log lines. The pinned mcpfs client has a shorter 5-second tool deadline. Catalog changes revoke old discovery permissions. A client may still need to refresh its view. Progress tokens are translated in both directions, and client callbacks stay disabled.
