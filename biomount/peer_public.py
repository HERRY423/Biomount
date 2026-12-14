"""One-shot, project-scoped public BioMCP lookups. No CONNECT or generic HTTP forwarding."""

import hashlib
import json
import re
import socket
import sys
import threading
from contextlib import contextmanager
from contextvars import copy_context
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import NamedTuple
from urllib.parse import urlencode

from . import fetch, ledger, local_knowledge, policy
from .projects import json_bytes
from .sources import UNIPROT_ACC

# BioMCP 0.9.3 typed get. A change to the client's request shape must be reviewed.
FIELDS = (
    "symbol,name,summary,alias,type_of_gene,ensembl.gene,entrezgene,genomic_pos.chr,"
    "genomic_pos.start,genomic_pos.end,genomic_pos.strand,MIM,uniprot,pathway.kegg,HGNC"
)
SEARCH_FIELDS = (
    "symbol,name,entrezgene,alias,type_of_gene,genomic_pos.chr,genomic_pos.start,"
    "genomic_pos.end,MIM,uniprot,pathway.kegg.id,pathway.reactome.id,go.BP.id,go.CC.id,go.MF.id"
)
MAX_RESPONSE = 4 * 1024 * 1024


def fingerprint(project):
    return hashlib.sha256(json_bytes(project.spec())).hexdigest()


class Lookup(NamedTuple):
    tool: str
    path: str
    request: fetch.Request


class Lookups:
    def __init__(self, mode, project):
        with policy.mount(mode, project) as effective:
            if (
                not project
                or not project.allow_public_ids
                or effective.mode == "offline"
                or effective.mode != mode
                or {"genes", "proteins"} & set(project.sample_derived)
                or not (project.genes or project.proteins)
            ):
                raise ValueError(
                    "--biomcp-public requires a live project with approved, non-sample "
                    "genes or proteins and allow_public_ids=true"
                )
        self.mode, self.project = mode, project
        self.lock = threading.Lock()
        self.active = {}

    def tools(self, rows):
        """Describe the mediated contract without enumerating the project's identifiers."""
        for row in rows:
            name = row.get("name") if isinstance(row, dict) else None
            if name not in ("get", "search"):
                continue
            entities = ["gene"] if self.project.genes else []
            if name == "get" and any("-" not in acc for acc in self.project.proteins):
                entities.append("protein")
            if not entities:
                continue
            key = "id" if name == "get" else "query"
            properties = {
                "entity": {"type": "string", "enum": entities},
                key: {"type": "string"},
                "json": {"type": "boolean", "default": False},
            }
            yield {
                "name": name,
                "description": "One approved public project identifier only. "
                "Use an exact gene symbol or, for protein get, a canonical UniProt accession.",
                "inputSchema": {
                    "type": "object",
                    "additionalProperties": False,
                    "required": ["entity", key],
                    "properties": properties,
                },
            }

    def route(self, name, args):
        key = {"get": "id", "search": "query"}.get(name)
        if (
            not key
            or not isinstance(args, dict)
            or set(args) - {"entity", key, "json"}
            or not isinstance(args.get(key), str)
            or type(args.get("json", False)) is not bool
        ):
            return
        value = args[key]
        if (
            args.get("entity") == "gene"
            and value in self.project.genes
            and re.fullmatch("[A-Z][A-Z0-9-]{0,19}", value)
        ):
            try:
                if local_knowledge.lookup(value)["symbol"] != value:
                    return
            except fetch.LocalMiss:
                return
            if name == "search":
                query = {
                    "q": f"(symbol:{value} OR alias:{value})",
                    "species": "human",
                    "fields": SEARCH_FIELDS,
                    "size": 50,
                    "from": 0,
                }
            else:
                query = dict(q=f'symbol:"{value}"', species="human", fields=FIELDS, size=1)
            path = "/query?" + urlencode(query)
            source, base = "MyGene.info", "https://mygene.info/v3"
        elif (
            name == "get"
            and args.get("entity") == "protein"
            and value in self.project.proteins
            and UNIPROT_ACC.fullmatch(value)
            and "-" not in value
        ):
            path = "/uniprotkb/" + value + ".json"
            source, base = "UniProt REST", "https://rest.uniprot.org"
        else:
            return
        req = fetch.Request(base + path, source, input_class="S0", audit_inputs=(value,), allow_redirects=False)
        with policy.mount(self.mode, self.project):
            if policy.permits(req):
                return Lookup(name, path, req)

    def grant(self, ident, route):
        with self.lock:
            self.active[ident] = route

    def revoke(self, ident):
        with self.lock:
            self.active.pop(ident, None)

    def take(self, path):
        with self.lock:
            for ident, lookup in self.active.items():
                if lookup.path == path:
                    return self.active.pop(ident)

    def deny(self, method, path):
        request = fetch.Request("stdio://wide", "BioMCP broker", body=(method + " " + path).encode())
        ledger.record(request, "peer/biomcp/unmatched", self.mode, False)

    def read(self, path):
        with policy.mount(self.mode, self.project):
            lookup = self.take(path)
            if lookup is None:
                self.deny("GET", path)
                return
            fetch.start_call(None, tool="peer/biomcp/" + lookup.tool)
            with fetch.open_stream(lookup.request) as response:
                body = response.read(MAX_RESPONSE + 1)
            if len(body) > MAX_RESPONSE or not isinstance(json.loads(body), dict):
                raise ValueError("invalid public response")
            return body


class _BrokerServer(ThreadingHTTPServer):
    """HTTP workers are created by socketserver outside the serving context."""

    def __init__(self, *args, **kwargs):
        self._context = copy_context()
        super().__init__(*args, **kwargs)

    def process_request_thread(self, request, client_address):
        self._context.copy().run(super().process_request_thread, request, client_address)


class _Handler(BaseHTTPRequestHandler):
    timeout = 8

    def log_message(self, *args):
        pass  # never log the peer's request line

    def do_POST(self):
        self.server.lookups.deny("POST", self.path)
        self.send_error(403)

    def do_GET(self):
        try:
            body = self.server.lookups.read(self.path)
        except (OSError, ValueError, RecursionError, policy.PolicyDenied, fetch.UpstreamError):
            self.send_error(502)
            return
        if body is None:
            self.send_error(403)
            return
        self.send_response(200)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)


@contextmanager
def launch(unshare, command, lookups):
    if not lookups:
        yield [unshare, "-Urn", "--", *command], ()
        return
    parent, child = socket.socketpair()
    with parent, child:
        fd = child.fileno()
        helper = Path(__file__).with_name("peer_listener.py").resolve()
        yield [unshare, "-Urn", "--", sys.executable, "-IS", str(helper), str(fd), *command], (fd, parent, child)


@contextmanager
def broker(handles, lookups):
    if not handles:
        yield
        return
    _, control, child = handles
    child.close()
    control.settimeout(5)
    msg, fds, _, _ = socket.recv_fds(control, 1, 1)
    if msg != b"L" or len(fds) != 1:
        raise OSError("Isolated BioMCP listener unavailable")
    with socket.socket(fileno=fds[0]) as listener:
        with _BrokerServer(listener.getsockname(), _Handler, bind_and_activate=False) as server:
            server.socket.close()
            server.socket = listener
            server.lookups = lookups
            thread = threading.Thread(target=server.serve_forever, daemon=True)
            thread.start()
            try:
                yield
            finally:
                server.shutdown()
                thread.join()
