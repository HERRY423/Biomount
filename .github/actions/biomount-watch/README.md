# Biomount watch action

The release bundle includes a pinned Biomount wheel digest. Pin the action
itself by a reviewed commit. Run only on a trusted runner and trusted workflow.
Prepare an approved reference directory and a pinned local ClinVar index before
coordinate lookup. No sample names, matches, paths or genotypes go in the job
summary. The HTML and audit ID are sensitive runner-local outputs. Decide
separately whether to retain them. Do not upload them from an untrusted PR.

## Offline review

~~~yaml
- uses: ./biomount-watch-action
  id: review
  with:
    path: research/study.vcf.gz
    assembly: GRCh38
    observatory: /approved/observatory
    allowed-signers: /trusted/allowed_signers
    signature: /approved/manifest.sig
    identity: publisher@example.org
    wheel: /approved/biomount-0.4.1-py3-none-any.whl
    wheelhouse: /approved/dependencies
    fail-on: review
~~~

An offline wheel run needs uvx, Python 3.12 and the exact wheels for PyArrow
21.0.0 and DuckDB 1.4.4. A local bundle can also use a trusted Sigstore root
or an independent digest. Omit the wheel to use a trusted installed Python
environment. For an installed legacy feed specify both stream and expect.
An optional manuscript lock requires an independent expect-lock digest.
An exit status of 1 means the selected local review policy triggered.

## Sign the local report

On a trusted runner, optionally set both `report-key` (a pre-provisioned file
path, never key contents) and `report-identity` (a local reviewer principal).
Use an Ed25519 key dedicated to automated evidence review. It must be usable
non-interactively with OpenSSH. Keep it outside the checkout, restrict access,
and never expose it to untrusted workflows or pull requests. The action signs
the audit after scanning, checks the HTML digest and sets `report-signed`.
Without these options the local report is unsigned. Supply the public key
and expected identity independently when verifying the HTML. Do not use
the publisher's key to sign local results.

## Hosted input after release

Omit both stream and observatory to select a public release. This needs a
published action, the exact wheel on PyPI, working HTTPS, and an approved
observatory release. Until those exist the action fails closed. It downloads
only fixed public data, selects the most recent dated public observation
and verifies the Cosign identity, issuer, inclusion proof and all Parquet
shards. It requires full scope and an observation date within 14 days.
Use an independent expect value to prevent replay inside this window.

Software resolution happens before any private path is passed to the CLI.
The scan and report build run offline. The report pins the local audit ID.
An upstream publisher signature authenticates the feed only. Reviewers must
independently establish trust in any local report they receive.
