# Verify a practice signature offline

[Open the exercise file](review.html) and use **Download raw file** on GitHub. Save it as `review.html`. This file includes a historical ClinVar audit, its OpenSSH Ed25519 signature, a practice public key and an offline viewer.

1. Before opening downloaded HTML, check the file against a digest you trust. From the download directory, run `sha256sum review.html` on Linux, `shasum -a 256 review.html` on macOS or `Get-FileHash review.html` in PowerShell. For this revision the SHA-256 is `945bac92fa312c2b844231d27c7ee6677a0f74655cc104af03ee17e823f00cf4`. A digest from the same download location only detects accidental changes.
2. Disconnect, open the file in a current browser with WebCrypto and select **Verify practice signature**. Expect an amber message that the signature matches the included key. No key entry, installation or server is required.
3. Search for `review_status`. Expand the proof and compare the old and new values. Clear the filter to see all three matches. Four fields have no coverage.

Anyone can sign a practice file. The disposable key cannot establish the identity of a publisher. For real records use a [trusted signer and independently supplied public key](../report-browser.md) and [replay from the original inputs](../verified-handoff.md).

## Regenerate locally

In a source checkout with Python 3.9+ and OpenSSH, run `python scripts/signed_demo.py practice.html`. The generator verifies the signature through OpenSSH before writing a new file. Each run discards its private key and produces a different file digest. For a local static site, serve only the public exercise file as `index.html`. Never copy a private report to a public site.
