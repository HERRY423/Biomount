"""Create the one-file public exercise using a disposable OpenSSH key."""

import argparse
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from biomount import claim_signing, policy, report_browser, watch_demo
from biomount.projects import json_bytes

PRINCIPAL = "biomount-practice"


def render(audit, public_key, signature):
    # Match the order seen when a recipient loads the serialized audit.
    audit = report_browser._json(json_bytes(audit))
    items = report_browser._audit(audit)
    preimage = report_browser._id(audit, "audit_id")
    result = {"id": audit["audit_id"], "source": "watch", "items": len(items),
              "pinned": False, "signature": "unchecked"}
    files = {"audit.json": json_bytes(audit), "audit.sig": signature}
    view = report_browser._view(audit, audit, result, files, {})
    return report_browser._page(view, files, preimage, result["id"], practice_key=public_key)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="A new HTML file for the bundled historical exercise")
    args = parser.parse_args()
    if args.output.suffix != ".html":
        parser.error("expected a new .html file")
    with policy.mount("offline"), tempfile.TemporaryDirectory() as folder:
        audit = watch_demo.run()
        body = json_bytes(audit)
        key = Path(folder) / "practice"
        subprocess.run(["ssh-keygen", "-q", "-t", "ed25519", "-N", "", "-f", str(key), "-C", PRINCIPAL], check=True)
        public = key.with_suffix(".pub").read_text(encoding="ascii").strip()
        allowed = key.with_name("allowed_signers")
        allowed.write_text(f"{PRINCIPAL} {public}\n", encoding="ascii")
        signature = claim_signing.sign("watch", body, PRINCIPAL, key)
        claim_signing.verify("watch", body, PRINCIPAL, allowed, signature)
        data = render(audit, public, signature)
    with args.output.open("xb") as out:
        out.write(data)
    print(sha256(data).hexdigest(), args.output, sep="  ")


if __name__ == "__main__":
    main()
