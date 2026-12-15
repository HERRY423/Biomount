"""Verify official public feeds against an independently provisioned Sigstore root."""

import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile

from .projects import json_bytes

IDENTITY = "https://github.com/HERRY423/Biomount/.github/workflows/publish-advisory.yml@refs/heads/main"
OBSERVATORY_IDENTITY = "https://github.com/HERRY423/Biomount/.github/workflows/publish-observatory.yml@refs/heads/main"
ISSUER = "https://token.actions.githubusercontent.com"
LIMIT = 2 * 1024 * 1024


def options(parser):
    parser.add_argument("--sigstore-bundle", type=Path, help="detached official Sigstore signature bundle")
    parser.add_argument("--trusted-root", type=Path, help="independently trusted local Sigstore trusted_root.json")


def _read(path):
    path = Path(path)
    if not path.is_file():
        raise ValueError("expected local Sigstore files")
    with path.open("rb") as stream:
        data = stream.read(LIMIT + 1)
    if not data or len(data) > LIMIT:
        raise ValueError("empty or oversized Sigstore verification material")
    return data


def verify(feed, bundle, trusted_root):
    return _verify(feed, bundle, trusted_root, IDENTITY, "feed.json")


def verify_observatory(manifest, bundle, trusted_root):
    """Authenticate the canonical manifest. The caller also checks the referenced Parquet objects."""
    return _verify(manifest, bundle, trusted_root, OBSERVATORY_IDENTITY, "manifest.json")


def _verify(document, bundle, trusted_root, identity, filename):
    if not bundle or not trusted_root:
        raise ValueError("supply both --sigstore-bundle and --trusted-root")
    proof, root = _read(bundle), _read(trusted_root)
    # Require a blob signature and an inclusion proof. Cosign checks the proof,
    # certificate, signed time and signature against the supplied trust root.
    try:
        data = json.loads(proof)
        entries = data["verificationMaterial"]["tlogEntries"]
        if not data["messageSignature"] or not isinstance(entries, list) or not entries or not all(
            entry["inclusionProof"]["checkpoint"]["envelope"] for entry in entries
        ):
            raise ValueError
    except (ValueError, RecursionError, TypeError, KeyError) as exc:
        raise ValueError("expected a Sigstore blob bundle with a Rekor inclusion proof") from exc

    # Both validators require canonical bytes. Never reopen the incoming path
    # between validation, verification and import.
    with tempfile.TemporaryDirectory() as directory:
        tmp = Path(directory)
        (tmp / filename).write_bytes(json_bytes(document))
        (tmp / "bundle.json").write_bytes(proof)
        (tmp / "root.json").write_bytes(root)
        env = {k: os.environ[k] for k in ("PATH", "SystemRoot") if k in os.environ}
        env["HOME"] = directory
        try:
            result = subprocess.run(
                ["cosign", "verify-blob", "--offline", "--bundle", "bundle.json", "--trusted-root", "root.json",
                 "--certificate-identity", identity, "--certificate-oidc-issuer", ISSUER, filename],
                cwd=directory, env=env, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL, timeout=30,
            )
        except (OSError, subprocess.TimeoutExpired) as exc:
            raise ValueError("could not run offline Sigstore verification with cosign") from exc
        if result.returncode:
            raise ValueError("untrusted Sigstore feed, certificate or transparency proof")
    return {"sigstore": {
        "certificate_identity": identity, "certificate_oidc_issuer": ISSUER,
        "bundle_sha256": hashlib.sha256(proof).hexdigest(), "trusted_root_sha256": hashlib.sha256(root).hexdigest(),
    }}
