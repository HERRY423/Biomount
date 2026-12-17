"""Domain-separated OpenSSH signatures for portable claim artifacts."""

from pathlib import Path
import tempfile

from . import attest
from .projects import json_bytes
from .snapshots import digest

PURPOSES = {"cache", "badge", "badge-index", "contribution", "approval", "report", "observatory", "watch", "claim-v3", "bcr"}


def _subject(purpose, data, identity):
    if not isinstance(purpose, str) or purpose not in PURPOSES:
        raise ValueError("unknown claim signing purpose")
    if not isinstance(data, bytes) or not data or not isinstance(identity, str):
        raise ValueError("expected claim artifact bytes and signer identity")
    attest._identity(identity)
    namespace = f"biomount-claim-{purpose}-v1"
    return namespace, json_bytes({"namespace": namespace, "identity": identity, "sha256": digest(data)})


def sign(purpose, data, identity, key):
    namespace, subject = _subject(purpose, data, identity)
    return attest._run(["ssh-keygen", "-Y", "sign", "-n", namespace, "-f", str(Path(key).resolve())],
                       subject, "claim artifact signing failed")


def verify(purpose, data, identity, allowed_signers, signature):
    namespace, subject = _subject(purpose, data, identity)
    if (not isinstance(signature, bytes) or not 0 < len(signature) <= 65536 or
            signature.count(b"-----BEGIN SSH SIGNATURE-----") != 1 or
            signature.count(b"-----END SSH SIGNATURE-----") != 1 or
            not signature.startswith(b"-----BEGIN SSH SIGNATURE-----\n") or
            not signature.endswith(b"-----END SSH SIGNATURE-----\n")):
        raise ValueError("invalid claim artifact signature")
    with tempfile.TemporaryDirectory() as folder:
        detached = Path(folder) / "signature"
        detached.write_bytes(signature)
        attest._run(["ssh-keygen", "-Y", "verify", "-n", namespace, "-I", identity,
                     "-f", str(Path(allowed_signers).resolve()), "-s", str(detached)],
                    subject, "untrusted signer or invalid claim artifact signature")
