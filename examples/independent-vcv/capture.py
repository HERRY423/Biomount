"""Optional online refresh of the 100 exact public VCV revisions, never run by the verifier."""

import argparse
from datetime import datetime, timezone
from http.client import HTTPException
import json
from pathlib import Path
import time
from urllib.error import HTTPError
from urllib.request import build_opener, HTTPRedirectHandler

from reference import EFETCH, panel, sha


class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


def capture(directory):
    # No custom server, local project inputs, credentials, search terms or latest-version fallback.
    todo = [pair[side]["accession"] for pair in panel() for side in ("a", "b")]
    raw = directory / "raw"
    directory.mkdir(mode=0o700, parents=True)
    raw.mkdir(mode=0o700)
    fetch = build_opener(NoRedirect()).open
    with (directory / "attempts.jsonl").open("x", encoding="utf-8") as log:
        for batch in range(3):
            if not todo:
                break
            if batch:
                time.sleep(30)
            retry = []
            for key in todo:
                url = EFETCH + key
                outcome = {"url": url, "accession": key, "requested_utc": datetime.now(timezone.utc).isoformat()}
                pause = 1
                try:
                    with fetch(url, timeout=45) as response:
                        data = response.read(32 * 1024 * 1024 + 1)
                        if len(data) > 32 * 1024 * 1024:
                            raise ValueError("oversize XML response")
                except (OSError, HTTPException) as exc:
                    error = {"code": type(exc).__name__}
                    if isinstance(exc, HTTPError):
                        error["http_status"] = exc.code
                        if exc.code == 429:
                            delay = exc.headers.get("Retry-After", "")
                            pause = max(60, int(delay) if delay.isdigit() else 60)
                        exc.close()
                    outcome.update(ok=False, error=error)
                    retry.append(key)
                else:
                    with (raw / (key + ".xml")).open("xb") as f:
                        f.write(data)
                    outcome.update(ok=True, size=len(data), sha256=sha(data))
                print(json.dumps(outcome, sort_keys=True), file=log, flush=True)
                time.sleep(pause)
            todo = retry
    return len(todo)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--out", type=Path, required=True, help="new local capture directory")
    missing = capture(parser.parse_args().out)
    print(json.dumps({"unavailable": missing}))
    raise SystemExit(int(bool(missing)))
