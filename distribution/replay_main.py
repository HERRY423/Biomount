"""Check a public ClinVar receipt against two independently pinned documents."""

import argparse
from pathlib import Path

from biomount import policy, study

parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
parser.add_argument("study", type=Path, help="public study with baseline, current, review.claim, biomount.lock and crate")
parser.add_argument("--expect-lock", required=True, help="trusted biomount.lock SHA-256")
parser.add_argument("--expect-statement", required=True, help="trusted statement.json SHA-256")
parser.add_argument("--identity")
parser.add_argument("--allowed-signers", type=Path)
args = parser.parse_args()
if bool(args.identity) != bool(args.allowed_signers):
    parser.error("use both --identity and --allowed-signers for an OpenSSH receipt")
root = args.study.resolve()
options = ["--locked", str(root / "biomount.lock"), "--verify", str(root / "crate"),
           "--expect-lock=" + args.expect_lock, "--expect-statement=" + args.expect_statement]
if args.identity:
    options.extend(["--identity=" + args.identity, "--allowed-signers=" + str(args.allowed_signers.resolve())])
try:
    with policy.mount("offline"):
        raise SystemExit(study.locked("publish", options))
except (OSError, ValueError, KeyError, ImportError, TypeError, RecursionError) as exc:
    raise SystemExit("Replay blocked. Check the trusted pins, inputs and supported profile. "
                     f"Use the full CLI for other studies ({type(exc).__name__}).") from exc
