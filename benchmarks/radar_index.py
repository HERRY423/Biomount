"""One-wheel, loopback-only PEP 503 index for measuring a fresh uvx install."""

from contextlib import contextmanager
from hashlib import sha256
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import io
import json
import os
import re
import secrets
import subprocess
import sys
from tempfile import TemporaryDirectory
from threading import Thread
import time
from urllib.parse import urlsplit
from zipfile import ZipFile


def _files(wheel):
    if not re.fullmatch(r"biomount-[A-Za-z0-9_.+]+-py3-none-any\.whl", wheel.name):
        raise ValueError("expected a reviewed Biomount wheel")
    blob = wheel.read_bytes()
    with ZipFile(io.BytesIO(blob)) as z:
        metadata, = (p for p in z.namelist() if p.endswith(".dist-info/METADATA"))
        info = z.read(metadata)
    link = f"../../files/{wheel.name}"
    digest = sha256(info).hexdigest()
    page = (f'<!DOCTYPE html><a href="{link}#sha256={sha256(blob).hexdigest()}" '
            f'data-core-metadata="sha256={digest}" data-dist-info-metadata="sha256={digest}">'
            f'{wheel.name}</a>\n').encode()
    return {"simple/biomount/": ("text/html", page),
            "files/"+wheel.name+".metadata": ("text/plain", info),
            "files/"+wheel.name: ("application/octet-stream", blob)}


@contextmanager
def index(files, mbps, delay_ms=0):
    """Serve exactly three objects. No local directory, request logging or upstream fallback."""
    if type(delay_ms) is not int or not 0 <= delay_ms <= 2000:
        raise ValueError("expected 0 to 2000 ms per response")
    prefix = "/" + secrets.token_hex(16) + "/"
    requests = []

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *args):
            pass

        def _serve(self, body):
            key = self.path.removeprefix(prefix)
            if not self.path.startswith(prefix) or key not in files:
                requests.append((self.command, "unexpected", 0))
                self.send_error(404)
                return
            content_type, data = files[key]
            if delay_ms:
                time.sleep(delay_ms / 1000)
            self.send_response(200)
            self.send_header("Content-Type", content_type)
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            if body:
                # Pace the actual response. Do not add artificial delays to the measured time afterwards.
                start = time.monotonic()
                for offset in range(0, len(data), 65536):
                    part = data[offset:offset+65536]
                    if mbps:
                        due = start + 8*(offset+len(part))/(mbps*1_000_000)
                        if (delay := due - time.monotonic()) > 0:
                            time.sleep(delay)
                    self.wfile.write(part)
            requests.append((self.command, key, len(data) if body else 0))

        def do_HEAD(self):
            self._serve(False)

        def do_GET(self):
            self._serve(True)

    with ThreadingHTTPServer(("127.0.0.1", 0), Handler) as server:
        server.daemon_threads = False
        thread = Thread(target=server.serve_forever, kwargs={"poll_interval": .02}, daemon=True)
        thread.start()
        try:
            yield f"http://127.0.0.1:{server.server_port}{prefix}simple/", requests
        finally:
            server.shutdown()
            thread.join()


def environment(home, endpoint):
    env = {k: os.environ[k] for k in ("PATH", "SystemRoot", "LD_LIBRARY_PATH") if k in os.environ}
    url = urlsplit(endpoint)
    if (url.scheme != "http" or not url.port or url.netloc != f"127.0.0.1:{url.port}"
            or not re.fullmatch(r"/[0-9a-f]{32}/simple/", url.path) or url.query or url.fragment):
        raise ValueError("expected a private loopback package index")
    # An unrecognised proxy request is rejected by the same three-object server.
    proxy = "http://" + url.netloc
    return dict(env, HOME=home, USERPROFILE=home, XDG_CONFIG_HOME=home, XDG_DATA_HOME=home,
                TMP=home, TMPDIR=home, TEMP=home, UV_TOOL_DIR=home+"/tools", UV_TOOL_BIN_DIR=home+"/bin",
                UV_CACHE_DIR=home+"/cache", UV_NO_CACHE="1", UV_NO_CONFIG="1", UV_PYTHON=sys.executable,
                UV_PYTHON_DOWNLOADS="never", UV_INDEX_URL=endpoint, UV_NO_PROGRESS="1", NO_PROXY="127.0.0.1",
                HTTP_PROXY=proxy, HTTPS_PROXY=proxy, NO_COLOR="1", BIOMOUNT_MODE="offline")


def _verified_download(files, wheel, log):
    fetched = [key for verb, key, size in log if verb == "GET" and size]
    return (fetched.count("files/" + wheel.name) == 1 and "simple/biomount/" in fetched
            and all(key in files for _, key, _ in log))


def _registry_command(server, wheel):
    # Never let the descriptor supply arbitrary programs, paths or arguments.
    version = server.get("version")
    package = dict(registryType="pypi", identifier="biomount", version=version, runtimeHint="uvx",
                   packageArguments=[dict(type="named", name="--mode", value="offline"),
                                     dict(type="positional", value="serve")], transport=dict(type="stdio"))
    if (server.get("name") != "io.github.HERRY423/biomount" or server.get("packages") != [package]
            or not isinstance(version, str) or not re.fullmatch(r"[0-9]+\.[0-9]+\.[0-9]+", version)
            or wheel.name != f"biomount-{version}-py3-none-any.whl"):
        raise ValueError("expected the offline stdio MCP package matching this wheel")
    return ["uvx", f"biomount@{version}", "--mode", "offline", "serve"]


def launches(wheel, root, options, reference, rates, repeats, stats, delay_ms=0):
    files = _files(wheel)
    cmd = ["uvx", "biomount", *options]
    timings = {rate: [] for rate in rates}
    receipts = []
    for i in range(repeats):
        for rate in (rates if not i % 2 else reversed(rates)):
            with TemporaryDirectory(dir=root) as home, index(files, rate, delay_ms) as (url, log):
                env = environment(home, url)
                start = time.perf_counter_ns()
                raw = subprocess.run(cmd, cwd=root, env=env, timeout=150, check=True,
                                     stdout=subprocess.PIPE, stderr=subprocess.PIPE).stdout
                elapsed = time.perf_counter_ns()-start
            if raw != reference or not _verified_download(files, wheel, log):
                raise ValueError("expected a fresh index lookup, one complete wheel and the same radar report")
            timings[rate].append(elapsed)
            receipts.append(dict(mbps=rate, requests=log, wall_ns=elapsed, bytes=sum(n for _, _, n in log)))
    return dict(command=cmd, runs=receipts, rates={str(k): stats(v) for k, v in timings.items()},
                delay_ms_per_response=delay_ms,
                scope="Loopback PEP 503. Decimal Mbit/s per response, 0 means unthrottled. "
                      "The fixed delay precedes each response header. A new cache and tool home per launch. "
                      "No WAN, TLS or interpreter downloads.")


def registry_launch(wheel, manifest):
    """Run the candidate stdio contract against a fresh loopback wheel index."""
    source = manifest.read_bytes()
    server = json.loads(source)
    command = _registry_command(server, wheel)
    gene = dict(op="lookup", name="gene_lookup", arguments={"gene": "HBB"})
    protocol = "2025-11-25"
    requests = [
        ("initialize", dict(protocolVersion=protocol, clientInfo=dict(name="local-launch", version="1"), capabilities={})),
        ("notifications/initialized", {}),
        ("tools/list", {}),
        ("tools/call", dict(name="schema_search", arguments=dict(domain="lookup/gene_lookup"))),
        ("tools/call", dict(name="epistemic_exec", arguments=dict(script=[gene]))),
    ]
    payload = b"".join((json.dumps(dict(jsonrpc="2.0", method=m, params=p,
                                        **({} if i == 1 else {"id": i})))+"\n").encode()
                       for i, (m, p) in enumerate(requests))
    files = _files(wheel)
    with TemporaryDirectory() as home, index(files, 0) as (url, log):
        output = subprocess.run(command, input=payload, cwd=home, env=environment(home, url), timeout=150,
                                check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE).stdout
    if not _verified_download(files, wheel, log):
        raise ValueError("expected one complete wheel from the local index")
    replies = [json.loads(s) for s in output.splitlines()]
    if ([r.get("id") for r in replies] != [0, 2, 3, 4]
            or any(r.get("jsonrpc") != "2.0" or "error" in r or "result" not in r for r in replies)):
        raise ValueError("invalid MCP stdio exchange")
    init, listing, schema, call = (r["result"] for r in replies)
    hints = dict(readOnlyHint=True, destructiveHint=False, idempotentHint=True, openWorldHint=False)
    if (init.get("protocolVersion") != protocol
            or init.get("serverInfo") != dict(name="biomount", version=server["version"])
            or sorted(t["name"] for t in listing["tools"]) != ["epistemic_exec", "schema_search"]
            or any(not t.get("outputSchema") or t.get("annotations") != hints for t in listing["tools"])
            or schema.get("isError") or call.get("isError")
            or schema["structuredContent"]["results"][0]["schema"]["name"] != gene["name"]
            or call["structuredContent"]["results"][0]["entrez_id"] != 3043):
        raise ValueError("unexpected MCP package, tools, offline annotations or query result")
    return dict(scope="Local index and real uvx stdio process. No registry or PyPI access.",
                server_sha256=sha256(source).hexdigest(), wheel_sha256=sha256(wheel.read_bytes()).hexdigest(),
                command=command, requests=log, server=init["serverInfo"], protocol=protocol,
                tools=[t["name"] for t in listing["tools"]], verified_annotations=hints, query=gene, entrez_id=3043)
