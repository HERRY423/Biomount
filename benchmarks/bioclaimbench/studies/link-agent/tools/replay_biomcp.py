"""Feed untouched, verified response bytes to the official BioMCP binary over loopback."""

import argparse
from contextlib import contextmanager
from hashlib import sha256
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
from pathlib import Path
import re
import selectors
import subprocess
import tempfile
from threading import Thread
from time import monotonic_ns

from fetch_records import inputs, require, ROOT, urls

DISABLED = (
    "pubmed,pmc-oa,ncbi-e-utilities,ncbi-id-converter,semantic-scholar,commercial-restricted,mygene-info"
)
HEADER = re.compile(r"^\W*(retracted|retraction|withdrawal|withdrawn)\b", re.I)


def project(doc, pmid):
    # Explicit allowlist. Neither titles, snippets, abstract text nor names enter the files.
    if doc.get("error"):
        return {"pmid": pmid, "available": False, "error": "source_unavailable"}
    require(str(doc["pmid"]) == str(pmid), "different work")
    marker = HEADER.match(doc.get("title") or "")
    code = doc.get("publication_type") or ""
    require(isinstance(code, str), "unexpected publication type")
    doi = doc.get("doi")
    if doi:
        doi = doi.strip().lower()
        if not re.fullmatch(r"10\.\d{4,9}/[-._;()/:a-z0-9+]{1,240}", doi):
            doi = None
    return dict(
        pmid=pmid,
        available=True,
        doi=doi or None,
        publication_type=code.lower().strip()
        if re.fullmatch(r"[a-zA-Z., \d/()_-]{0,96}", code)
        else "other",
        title_marker=marker[1].lower() if marker else None,
    )


@contextmanager
def mirror(data, records, ids):
    sources = {}
    for uid in ids:
        for name, path in urls(uid).items():
            meta = records[str(uid)][name]
            raw = None
            if not meta.get("failed"):
                raw = (data / f"{uid}-{name}.json").read_bytes()
                require(
                    len(raw) == meta["bytes"] and sha256(raw).hexdigest() == meta["sha256"],
                    "different raw source",
                )
            sources["/" + name + path] = (uid, name, raw)
    seen = []

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *args):
            pass

        def do_CONNECT(self):
            seen.append([None, "outside"])
            self.send_error(403)

        def do_GET(self):
            if self.path not in sources:
                seen.append([None, "unexpected"])
                return self.send_error(404)
            uid, name, raw = sources[self.path]
            seen.append([uid, name])
            if raw is None:
                return self.send_error(503)
            self.send_response(200)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(raw)))
            self.end_headers()
            self.wfile.write(raw)

    with ThreadingHTTPServer(("127.0.0.1", 0), Handler) as host:
        worker = Thread(target=host.serve_forever, daemon=True)
        worker.start()
        try:
            yield f"http://127.0.0.1:{host.server_port}", seen
        finally:
            host.shutdown()
            worker.join()


def collect(binary, data, records, ids):
    design = json.loads((ROOT / "protocol/design.json").read_bytes())
    require(
        sha256(binary.read_bytes()).hexdigest() == design["biomcp_binary_sha256"],
        "different BioMCP binary",
    )
    evidence, timings, requested = {}, {}, {}
    with tempfile.TemporaryDirectory() as home, mirror(data, records, ids) as (base, seen):
        env = dict(
            HOME=home,
            LANG="C.UTF-8",
            PATH="/usr/bin:/bin",
            BIOMCP_PUBTATOR_BASE=base + "/pub",
            BIOMCP_EUROPEPMC_BASE=base + "/europe",
            HTTPS_PROXY=base,
            HTTP_PROXY=base,
            NO_PROXY="127.0.0.1",
        )
        cmd = [str(binary.resolve()), "--no-cache", "serve", "--disable-sources", DISABLED]
        t0 = monotonic_ns()
        with (
            subprocess.Popen(
                cmd,
                cwd=home,
                env=env,
                stdin=subprocess.PIPE,
                stdout=subprocess.PIPE,
                stderr=subprocess.DEVNULL,
            ) as proc,
            selectors.DefaultSelector() as selector,
        ):
            selector.register(proc.stdout, selectors.EVENT_READ)

            def rpc(index, method, params):
                request = dict(jsonrpc="2.0", method=method, params=params)
                if index is not None:
                    request["id"] = index
                proc.stdin.write(json.dumps(request).encode() + b"\n")
                proc.stdin.flush()
                if index is None:
                    return
                require(selector.select(timeout=60), "local tool timeout")
                response = json.loads(proc.stdout.readline(8 << 20))
                require(response.get("id") == index and "result" in response, "unexpected MCP response")
                return response["result"]

            try:
                intro = rpc(
                    1,
                    "initialize",
                    dict(
                        protocolVersion="2025-11-25",
                        clientInfo=dict(name="bm-review", version="1.0.0"),
                        capabilities={},
                    ),
                )
                require(intro["serverInfo"] == dict(name="biomcp", version="0.9.3"), "unexpected server")
                rpc(None, "notifications/initialized", {})
                listing = rpc(2, "tools/list", {})
                names = [r["name"] for r in listing["tools"]]
                require("get" in names, "missing typed get")
                startup = monotonic_ns() - t0
                for i, uid in enumerate(ids):
                    before = len(seen)
                    t = monotonic_ns()
                    out = rpc(
                        i + 3,
                        "tools/call",
                        dict(name="get", arguments=dict(entity="article", id=str(uid), json=True)),
                    )
                    timings[str(uid)] = monotonic_ns() - t
                    requests = seen[before:]
                    require(
                        requests and all(k == uid for k, _ in requests),
                        "unexpected request, missing call or cache hit",
                    )
                    requested[str(uid)] = sorted(k for _, k in requests)
                    if out.get("isError"):
                        record = dict(error=True)
                    else:
                        (item,) = out["content"]
                        require(item["type"] == "text", "expected a single JSON result")
                        record = json.loads(item["text"])
                    evidence[str(uid)] = project(record, uid)
            finally:
                proc.stdin.close()
                try:
                    status = proc.wait(timeout=8)
                except subprocess.TimeoutExpired:
                    proc.terminate()
                    raise
            require(status == 0, "BioMCP process failed")
    require(sum(map(len, requested.values())) == len(seen), "unaccounted network activity")
    return (
        dict(
            server=intro["serverInfo"],
            protocol=intro["protocolVersion"],
            tools=names,
            calls=len(ids),
            requested=requested,
            records=evidence,
        ),
        dict(startup_ns=startup, call_ns=timings),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("binary", type=Path)
    p.add_argument("source_dir", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    _, ids = inputs()
    provenance = json.loads((ROOT / "protocol/services.json").read_bytes())
    require(set(provenance) == set(map(str, ids)), "unexpected service records")
    first, a = collect(args.binary, args.source_dir, provenance, ids)
    second, b = collect(args.binary, args.source_dir, provenance, list(reversed(ids)))
    require(first == second, "lookup order affects results")
    args.out.mkdir(exist_ok=False)
    for name, entry in (("metadata", first), ("time", dict(first=a, reverse=b))):
        (args.out / (name + ".json")).write_text(json.dumps(entry, sort_keys=True, indent=2) + "\n")
    print(first["server"], len(ids), "records, two orders, identical")


if __name__ == "__main__":
    main()
