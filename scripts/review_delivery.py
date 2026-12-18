"""Plan GitHub issue delivery from fresh verified inputs. Sending needs a reviewed, repo-bound pin."""

import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

from biomount import execution, policy
from biomount.projects import json_bytes
from scripts import public_feed


def plan(repository, folder, result):
    if (result["trust"], result["scope"]) != ("sigstore", "full"):
        raise ValueError("delivery requires full publisher-signed observations")
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9-]{0,38}/[A-Za-z0-9_][A-Za-z0-9._-]{0,99}", repository):
        raise ValueError("expected owner/repository")
    requests = []
    for path in sorted(folder.glob("*.json")):
        draft = json.loads(path.read_bytes())
        marker = "<!-- biomount-" + draft["key"] + " -->"
        if (not re.fullmatch("[0-9a-f]{64}", draft["key"]) or not draft["body"].startswith(marker+"\n")
                or len(draft["body"]) > 65000 or path.stem != draft["key"]):
            raise ValueError("invalid issue draft")
        requests.append({"title": draft["title"], "body": draft["body"].replace(
            "Local review only · sigstore · full", "Review requested · sigstore · full", 1)})
    if len(requests) != result["drafts"] or len(requests) > 20:
        raise ValueError("review at most twenty issues at once")
    return {"repository": repository, "requests": requests}


def _github(endpoint, body=None):
    command = ["gh", "api", "--hostname", "github.com", endpoint]
    command += ["--paginate", "--slurp"] if body is None else ["--method", "POST", "--input", "-"]
    return json.loads(subprocess.check_output(command, input=json_bytes(body) if body else None, timeout=90))


def deliver(review, approve):
    pin = execution.digest(review)
    if approve is None:
        return {**review, "approval_sha256": pin, "sent": []}
    if pin != approve:
        raise ValueError("destination or reviewed issue bytes changed")
    endpoint = "repos/" + review["repository"] + "/issues"
    existing = _github(endpoint + "?state=all&per_page=100")
    markers = {(r.get("body") or "").partition("\n")[0].strip() for page in existing for r in page
               if "pull_request" not in r}
    sent = []
    for request in review["requests"]:
        marker = request["body"].partition("\n")[0]
        if marker not in markers:
            sent.append(_github(endpoint, request)["number"])
            markers.add(marker)
    return {"approval_sha256": pin, "sent": sent}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--repository", required=True)
    parser.add_argument("--approve", help="send this exact previously reviewed plan")
    for field in ("release", "trusted-root", "paper", "lock", "rules", "baseline", "current"):
        parser.add_argument("--"+field, type=Path, required=True)
    for pin in ("expect", "expect-lock", "expect-evaluation"):
        parser.add_argument("--"+pin, required=True)
    parser.set_defaults(max_age_days=14, exercise=False, identity=None, signature=None, allowed_signers=None)
    args = parser.parse_args(argv)
    if args.approve is not None and (os.getenv("BIOMOUNT_MODE") != "open" or policy.current().mode != "open"):
        parser.error("delivery requires explicit open network mode")
    with policy.mount("offline"), tempfile.TemporaryDirectory() as root:
        result = public_feed._issues(args, Path(root))
        review = plan(args.repository, Path(root), result)
    print(json.dumps(deliver(review, args.approve), indent=2))


if __name__ == "__main__":
    main()
