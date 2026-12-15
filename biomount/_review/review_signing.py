"""Detached, role-bound review receipts. Only raw Ed25519 keys count as independent."""

import base64
import json
import os
from pathlib import Path
import tempfile

from . import advisory_store, attest
from .projects import json_bytes
from .recheck import _safe_output
from .snapshots import digest

NAMESPACE = "biomount-review-v1"
ROLES = ("first", "second", "arbitration")


def _statement(panel_id, role, reviewer, form_sha256, identity):
    attest._identity(identity)
    if role not in ROLES:
        raise ValueError("unknown review role")
    return {"format": "biomount.review-signature.v1", "panel_id": panel_id, "role": role,
            "identity": identity, "reviewer": reviewer, "form_sha256": form_sha256}


def _fingerprint(signature):
    # OpenSSH PROTOCOL.sshsig: magic, uint32 version, string publickey.
    # Reject certificates and alternate key encodings. Two principals on one
    # key must not qualify as independent, regardless of labels or comments.
    lines = signature.split(b"\n")
    if (len(lines) < 4 or lines[0] != b"-----BEGIN SSH SIGNATURE-----"
            or lines[-2:] != [b"-----END SSH SIGNATURE-----", b""]):
        raise ValueError("expected one OpenSSH review signature")
    binary = base64.b64decode(b"".join(lines[1:-2]), validate=True)
    size = int.from_bytes(binary[10:14], "big")
    key = binary[14:14 + size]
    if (not binary.startswith(b"SSHSIG\x00\x00\x00\x01") or len(key) != size
            or len(key) != 51 or not key.startswith(b"\x00\x00\x00\x0bssh-ed25519\x00\x00\x00\x20")):
        raise ValueError("reviews require an ordinary Ed25519 key without a certificate")
    return digest(key)


def sign(panel_id, role, reviewer, form_sha256, identity, key, out):
    dest = out.resolve()
    _safe_output(dest)
    if out.is_symlink() or dest.exists() or dest.is_relative_to(advisory_store._root()):
        raise ValueError("choose a new signature file outside the public store")
    body = _statement(panel_id, role, reviewer, form_sha256, identity)
    signature = attest._run(
        ["ssh-keygen", "-Y", "sign", "-n", NAMESPACE, "-f", str(key.resolve())],
        json_bytes(body), "review signing failed")
    fingerprint = _fingerprint(signature)
    raw = json_bytes({"statement": body, "signature": signature.decode("ascii")})
    dest.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        path = Path(tmp) / "receipt.json"
        path.write_bytes(raw)
        path.chmod(0o600)
        os.link(path, dest)
    return {"panel_id": panel_id, "role": role, "form_sha256": form_sha256,
            "key_sha256": fingerprint, "signature_file_sha256": digest(raw)}


def _verify(panel_id, role, reviewer, form_sha256, identity, receipt, trust):
    body = _statement(panel_id, role, reviewer, form_sha256, identity)
    with receipt.open("rb") as stream:
        raw = stream.read(65537)
    if len(raw) > 65536:
        raise ValueError("oversized review receipt")
    envelope = json.loads(raw)
    if (not isinstance(envelope, dict) or set(envelope) != {"statement", "signature"}
            or not isinstance(envelope["signature"], str) or envelope["statement"] != body
            or json_bytes(envelope) != raw):
        raise ValueError("review receipt differs from the panel, form, identity or role")
    signature = envelope["signature"].encode("ascii")
    fingerprint = _fingerprint(signature)
    # Require literal principal enrollment. OpenSSH enforces the remaining signer
    # options (including namespace and validity) against the same trusted bytes.
    lines = [line for line in trust.splitlines() if line.strip()
             and identity.encode() in line.split(None, 1)[0].split(b",")]
    if not lines:
        raise ValueError("review principal missing from the independent trust list")
    with tempfile.TemporaryDirectory() as tmp:
        detached, allowed = Path(tmp) / "form.sig", Path(tmp) / "allowed_signers"
        detached.write_bytes(signature)
        allowed.write_bytes(b"\n".join(lines) + b"\n")
        attest._run(
            ["ssh-keygen", "-Y", "verify", "-n", NAMESPACE, "-I", identity, "-f", str(allowed), "-s", str(detached)],
            json_bytes(body), "untrusted key or invalid review signature")
    return {"role": role, "key_sha256": fingerprint, "identity_sha256": digest(identity.encode()),
            "signature_file_sha256": digest(raw)}


def authenticate(panel_id, forms, strict, allowed_signers, identities, signatures):
    if not strict:
        if allowed_signers is not None or identities or signatures:
            raise ValueError("review verification options require --strict")
        return {"authentication": "unauthenticated", "signatures_verified": False}
    if (not allowed_signers or not identities or not signatures
            or set(identities) != set(forms) or set(signatures) != set(forms)):
        raise ValueError("strict scoring requires the trust list, identity and signature for each submitted role")
    if len({identity.casefold() for identity in identities.values()}) != len(forms):
        raise ValueError("review roles require different signer identities")
    trust = allowed_signers.read_bytes()
    checked = [_verify(panel_id, role, author, sha, identities[role], signatures[role], trust)
               for role, (author, sha) in forms.items()]
    if len({row["key_sha256"] for row in checked}) != len(forms):
        raise ValueError("review roles require different signing keys")
    return {"authentication": "distinct_trusted_keys", "signatures_verified": True,
            "allowed_signers_sha256": digest(trust), "signatures": checked}
