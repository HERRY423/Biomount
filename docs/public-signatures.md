# Verify a public advisory offline with Sigstore

A publisher can sign public advisories through the project’s GitHub Actions workflow. Recipients can also use an [OpenSSH handoff](verified-handoff.md) or an [independent digest](quickstart.md#install-a-local-advisory). Verification keeps subscriptions and research data on the recipient’s machine.

## Publish a reviewed advisory

The [weekly workflow](../.github/workflows/hybrid-discovery.yml) creates candidates only. Protect the main branch and the workflow files. In GitHub’s `public-advisories` environment, require reviewers, block self-approval and restrict deployment to `main`. **A repository administrator must enable these protections.** Otherwise anyone able to dispatch the workflow can initiate signing. Consider immutable releases as well.

1. Choose `review-clinvar-…` or `review-app-…` from a weekly run on `main`. Check source, redistribution rights, observation date, coverage gaps and changes. Review the `feed_id` from `biomount advisory verify DIR`. Record the candidate’s numeric artifact ID separately.
2. Dispatch [Publish a reviewed public evidence feed](../.github/workflows/publish-advisory.yml) on `main`. Enter the artifact ID and the approved 64-character hexadecimal `feed_id`. The environment reviewer should confirm both. The workflow checks the repository, branch, producing workflow, event and stream, extracts one `feed.json` and verifies the content and digest.
3. The workflow signs through GitHub OIDC and Cosign and submits signing material to the public transparency log. After verification, the GitHub Release tagged `advisory-<stream>-<YYYY-MM-DD>` contains the original feed and detached `feed.sigstore.json`. Existing releases are never replaced automatically. Only the manual publication job requests OIDC and publication rights.

Publish only public candidates. The feed, signer identity, digest and signing material become public. Release retention is independent of the candidate’s 90-day lifetime. The transparency log can confirm a signing event. It cannot recover deleted content, establish freshness or validate research conclusions.

## Prepare a trust root

Install Cosign 3 from an independent trusted source. The workflow uses v3.1.5. Obtain `trusted_root.json` through Sigstore TUF. For example, run `cosign initialize` on a trusted connected administration host, export the file from the verified cache, refresh it regularly and distribute it separately. Never trust a root supplied with the feed. The file contains service keys and certificates and is distinct from TUF’s `root.json`.

## Verify and install the advisory

Save files from the same release as `incoming/clinvar/feed.json` and `incoming/feed.sigstore.json`. The feed directory must contain only the original `feed.json`. Adjust paths to match your local files.

~~~bash
biomount advisory verify incoming/clinvar \
  --sigstore-bundle incoming/feed.sigstore.json --trusted-root /etc/biomount/trusted_root.json
biomount advisory install incoming/clinvar --stream clinvar \
  --sigstore-bundle incoming/feed.sigstore.json --trusted-root /etc/biomount/trusted_root.json
~~~

By default, `advisory verify DIR` checks structure and integrity only. Both commands above require the local trust root, a signature bundle with a Rekor inclusion proof and the exact certificate values below.

| Certificate field | Required value |
| --- | --- |
| Identity | `https://github.com/HERRY423/Biomount/.github/workflows/publish-advisory.yml@refs/heads/main` |
| OIDC issuer | `https://token.actions.githubusercontent.com` |

Add `--expect FEED_ID` to pin a particular revision. A missing signature option, mixed SSH and Sigstore options, an invalid signature or unavailable Cosign stops the signed import even when the expected digest matches. Biomount verifies a local temporary copy, installs those same bytes and checks the stream, dates and reference panel. The index stores the identity, issuer and SHA-256 digests of both verification files in `trust.sigstore`. Retain the bundle and trusted root separately for later review. Continue with [checking a local advisory](quickstart.md#install-a-local-advisory).
