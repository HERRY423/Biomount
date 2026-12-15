"""Detached publisher attestations for frozen evidence. Trust roots are provided by the recipient."""

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

from . import policy
from .projects import json_bytes
from .recheck import _safe_output
from .snapshots import Snapshot, digest, safe_path

NAMESPACE = "biomount-evidence-v1"
FORMAT = "biomount.attestation.v1"
MANIFESTS = {"manifest.json": "snapshot", "workspace.json": "workspace", "bundle.json": "bundle",
             "feed.json": "drift-feed"}


def _external(root, path):
    path = Path(path).resolve()
    if path == root or root in path.parents:
        raise ValueError("keep keys, trust roots and receipts outside the evidence directory")
    return path


def _subject(root, expected=None, trace=None):
    from . import impact_bundle, workspace

    found = [name for name in MANIFESTS if (root / name).is_file()]
    if len(found) != 1:
        raise ValueError("expected one snapshot, workspace, drift feed or impact bundle")
    for path in root.rglob("*"):
        if path.is_symlink() or not (path.is_dir() or path.is_file()):
            raise ValueError("unexpected symlink or special file in evidence")
    (name,) = found
    manifest = safe_path(root, name)
    if name == "feed.json":
        from . import advisory
        if manifest.stat().st_size > advisory.LIMIT:
            raise ValueError("public feed exceeds size limit")
    data = manifest.read_bytes()
    kind = MANIFESTS[name]
    report = None
    if trace is not None and kind != "bundle":
        raise ValueError("expected a signed impact bundle")
    if kind == "snapshot":
        ident = Snapshot(root, expected).verify()
    elif kind == "drift-feed":
        ident = advisory.verify(root, expected)["feed_id"]
    elif kind == "workspace":
        view = workspace.Workspace(root, expected)
        view.verify(replay=True)
        ident = view.id
    else:
        report = impact_bundle.verify(root, expect=expected, **(trace or {}))
        ident = report["bundle_id"]
    if manifest.read_bytes() != data:
        raise ValueError("evidence manifest changed during validation")
    return {"name": name, "digest": {"sha256": digest(data)}}, {"kind": kind, "id": ident}, report


def _statement(root, identity, signed_at, expected=None, trace=None):
    subject, info, report = _subject(root, expected, trace)
    return {
        "_type": "https://in-toto.io/Statement/v1",
        "subject": [subject],
        "predicateType": "https://github.com/HERRY423/Biomount/attestation/v1",
        "predicate": {**info, "identity": identity, "signed_at": signed_at},
    }, report


def _run(args, data, error):
    try:
        proc = subprocess.run(args, input=data, capture_output=True, timeout=30)
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise ValueError(f"{error}. Check {args[0]} and key availability") from exc
    if proc.returncode != 0:
        raise ValueError(error)
    if args[:3] == ["ssh-keygen", "-Y", "sign"]:
        # Windows OpenSSH writes CRLF in the ASCII armor. Keep one portable
        # representation at creation. Never transform the signed subject or
        # relax validation of signatures received from others.
        return proc.stdout.replace(b"\r\n", b"\n")
    return proc.stdout


def sign(root, identity, key, out, expected=None):
    key = _external(root, key)
    if out.is_symlink() or out.exists():
        raise ValueError("choose a new receipt path")
    out = _external(root, out)
    _safe_output(out)
    if any((p / "bundle.json").is_file() for p in out.parents):
        raise ValueError("receipt would modify an impact bundle")
    statement, _ = _statement(root, identity, datetime.now(timezone.utc).isoformat(), expected)
    signature = _run(
        ["ssh-keygen", "-Y", "sign", "-n", NAMESPACE, "-f", str(key)],
        json_bytes(statement),
        "publisher signing failed",
    )
    body = json_bytes({"format": FORMAT, "statement": statement, "signature": signature.decode("ascii")})
    with os.fdopen(os.open(out, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600), "wb") as stream:
        stream.write(body)
    return {**statement["predicate"], "receipt": str(out), "receipt_sha256": digest(body)}


def _timestamp(root, directory, receipt, timestamp, ca):
    # The TSA binds the receipt including its signature, not the publisher's clock.
    path = directory / "receipt.json"
    path.write_bytes(receipt)
    stamp = directory / "stamp.tsr"
    stamp.write_bytes(Path(timestamp).read_bytes())
    _run(
        ["openssl", "ts", "-verify", "-data", str(path), "-in", str(stamp), "-CAfile", str(_external(root, ca))],
        b"",
        "timestamp is invalid or untrusted",
    )
    details = _run(["openssl", "ts", "-reply", "-in", str(stamp), "-text"], b"", "invalid timestamp")
    match = re.search(rb"^Time stamp: (.+)$", details, re.M)
    if not match or not re.search(rb"^Hash Algorithm: sha(256|384|512)$", details, re.M):
        raise ValueError("expected a SHA-256, SHA-384 or SHA-512 timestamp")
    return match[1].decode("ascii")


def verify(root, identity, allowed_signers, receipt, expected=None, timestamp=None, tsa_ca=None, *, trace=None):
    if not (identity and allowed_signers and receipt):
        raise ValueError("signed handoff requires --receipt, --identity and --allowed-signers")
    _identity(identity)
    if bool(timestamp) != bool(tsa_ca):
        raise ValueError("supply both --timestamp and --tsa-ca")
    trusted = _external(root, allowed_signers)
    raw = _external(root, receipt).read_bytes()
    if len(raw) > 65536:
        raise ValueError("oversized attestation")
    record = json.loads(raw)
    if (
        not isinstance(record, dict)
        or record.get("format") != FORMAT
        or set(record) != {"format", "statement", "signature"}
        or json_bytes(record) != raw
        or not isinstance(record["signature"], str)
    ):
        raise ValueError("invalid attestation envelope")
    statement = record["statement"]
    with tempfile.TemporaryDirectory() as tmp:
        sig = Path(tmp) / "signature"
        sig.write_bytes(record["signature"].encode("ascii"))
        _run(
            ["ssh-keygen", "-Y", "verify", "-n", NAMESPACE, "-I", identity, "-f", str(trusted), "-s", str(sig)],
            json_bytes(statement),
            "untrusted publisher or invalid signature",
        )
        stamp = _timestamp(root, Path(tmp), raw, timestamp, tsa_ca) if timestamp else None
    if not isinstance(statement, dict) or not isinstance(statement.get("predicate"), dict):
        raise ValueError("invalid signed statement")
    signed_at = statement["predicate"].get("signed_at")
    if not isinstance(signed_at, str) or datetime.fromisoformat(signed_at).tzinfo is None:
        raise ValueError("expected a timezone-aware publisher date")
    with policy.mount("offline"):
        checked, report = _statement(root, identity, signed_at, expected, trace)
    if statement != checked:
        raise ValueError("attestation does not match the publisher or the verified evidence")
    info = {
        **statement["predicate"],
        "receipt_sha256": digest(raw),
        "timestamp_verified": stamp is not None,
        "tsa_time": stamp,
    }
    return info if trace is None else {**report, "attestation": info}


def _identity(value):
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9@._+-]{0,253}", value):
        raise ValueError("expected a single explicit signer identity")


def verification_options(parser, *, required=False):
    parser.add_argument("--identity", required=required, help="expected OpenSSH signer principal")
    parser.add_argument("--allowed-signers", required=required, type=Path)
    parser.add_argument("--receipt", required=required, type=Path)
    parser.add_argument("--timestamp", type=Path, help="detached RFC 3161 reply for the receipt")
    parser.add_argument("--tsa-ca", type=Path, help="trusted timestamp authority PEM chain")


def command(argv):
    parser = argparse.ArgumentParser(prog="biomount attest", description=__doc__, allow_abbrev=False)
    actions = parser.add_subparsers(dest="action", required=True)
    for name in ("sign", "verify"):
        action = actions.add_parser(name, allow_abbrev=False)
        action.add_argument("directory", type=Path)
        action.add_argument("--expect", help="pin the evidence ID to prevent rollback")
        if name == "sign":
            action.add_argument("--identity", required=True, help="OpenSSH signer principal")
            action.add_argument("--key", required=True, type=Path)
            action.add_argument("--out", required=True, type=Path)
        else:
            verification_options(action, required=True)
    args = parser.parse_args(argv)
    _identity(args.identity)
    root = args.directory.resolve()
    with policy.mount("offline"):
        try:
            if args.action == "sign":
                info = sign(root, args.identity, args.key, args.out, args.expect)
            else:
                info = verify(
                    root,
                    args.identity,
                    args.allowed_signers,
                    args.receipt,
                    args.expect,
                    args.timestamp,
                    args.tsa_ca,
                )
        except (TypeError, AttributeError, KeyError, RecursionError) as exc:
            raise ValueError("malformed attestation or evidence") from exc
    print(json.dumps(info, indent=2))
    return 0
