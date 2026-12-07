"""Command line entry point.

    biomount                     # serve MCP over stdio (what mcpfs launches)
    biomount serve
    biomount tools               # list tools
    biomount call TOOL --key value ... | 'JSON'   # run a tool directly, no 5 s deadline
    biomount read URI            # read a resource directly
    biomount freeze --store DIR [--genes GENE ...]
    biomount verify DIRECTORY [--expect SHA256]
    biomount serve --snapshot DIRECTORY
    biomount read --snapshot DIRECTORY PATH
    biomount list [--project FILE | --snapshot DIRECTORY]
    biomount freeze --store DIR --project FILE
    biomount warm [GENE ...]     # prefetch gene dossiers into the cache
    biomount check               # reachability/latency of every upstream
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor


def _parse_tool_args(argv: list[str], schema: dict) -> dict:
    if len(argv) == 1 and argv[0].lstrip().startswith("{"):
        return json.loads(argv[0])
    props = schema.get("properties", {})
    out, i = {}, 0
    while i < len(argv):
        tok = argv[i]
        if not tok.startswith("--"):
            raise SystemExit(f"unexpected argument {tok!r}; use --name value")
        name, _, value = tok[2:].partition("=")
        kind = props.get(name, {}).get("type", "string")
        if not _:
            if kind == "boolean" and (i + 1 == len(argv) or argv[i + 1].startswith("--")):
                value = "true"
            else:
                i += 1
                if i >= len(argv):
                    raise SystemExit(f"--{name} needs a value")
                value = argv[i]
        if kind == "integer":
            out[name] = int(value)
        elif kind == "boolean":
            out[name] = value.lower() in ("1", "true", "yes")
        else:
            out[name] = value
        i += 1
    return out


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    cmd = argv.pop(0) if argv else "serve"

    if cmd in ("serve", "stdio", "read", "list", "freeze", "verify"):
        from .config import CONFIG
        from .fetch import UpstreamError, start_call
        from .projects import Project
        from .resources import ResourceNotFound, list_resources, read_resource
        from .snapshots import Snapshot, freeze

        parser = argparse.ArgumentParser(prog=f"biomount {cmd}")
        if cmd != "verify":
            mode = parser.add_mutually_exclusive_group()
            mode.add_argument("--project")
            if cmd != "freeze":
                mode.add_argument("--snapshot")
        if cmd == "read":
            parser.add_argument("uri")
        if cmd == "freeze":
            parser.add_argument("--store", required=True)
            mode.add_argument("--genes", nargs="+")
        if cmd == "verify":
            parser.add_argument("directory")
            parser.add_argument("--expect")
        opts = parser.parse_args(argv)
        try:
            if cmd == "verify":
                print(Snapshot(opts.directory, opts.expect).verify())
                return 0
            project_path = opts.project
            snapshot_path = getattr(opts, "snapshot", None)
            if not (project_path or snapshot_path or getattr(opts, "genes", None)):
                project_path = os.environ.get("BIOMOUNT_PROJECT")
                if cmd != "freeze":
                    snapshot_path = os.environ.get("BIOMOUNT_SNAPSHOT")
            if project_path and snapshot_path:
                raise ValueError("select one of BIOMOUNT_PROJECT and BIOMOUNT_SNAPSHOT")
            project = Project.load(project_path) if project_path else None
            if cmd == "freeze":
                genes = None if project else (opts.genes or CONFIG.genes)
                print(json.dumps(freeze(opts.store, genes, project=project), indent=2))
                return 0
            snapshot = Snapshot(snapshot_path) if snapshot_path else None
            if cmd == "list":
                catalog = snapshot.list_resources() if snapshot else list_resources(project)
                print(json.dumps(catalog, ensure_ascii=True, indent=2))
                return 0
            if cmd == "read":
                if snapshot:
                    _, body = snapshot.read_uri(opts.uri) if "://" in opts.uri else snapshot.read(opts.uri)
                else:
                    uri = project.prefix + opts.uri if project and "://" not in opts.uri else opts.uri
                    _, value = read_resource(uri, start_call(None), project)
                    body = value.encode("utf-8")
                if hasattr(sys.stdout, "buffer"):
                    sys.stdout.buffer.write(body)
                else:
                    sys.stdout.write(body.decode("utf-8"))
            else:
                from .server import serve_stdio
                serve_stdio(snapshot=snapshot, project=project)
            return 0
        except (ValueError, OSError, ResourceNotFound, UpstreamError) as exc:
            print(f"biomount: {exc}", file=sys.stderr)
            return 1

    if cmd in ("-h", "--help", "help"):
        print(__doc__)
        return 0

    from .tools import TOOLS

    if cmd == "tools":
        for t in TOOLS.values():
            print(f"{t.name:20s} {t.description.split('. ')[0]}")
        return 0

    if cmd == "call":
        from .server import call_tool

        if not argv:
            raise SystemExit("usage: biomount call TOOL [--name value ...]")
        name = argv.pop(0)
        if name not in TOOLS:
            raise SystemExit(f"unknown tool {name}; see `biomount tools`")
        if argv and argv[0] in ("-h", "--help"):
            print(json.dumps(TOOLS[name].schema(), indent=2))
            return 0
        args = _parse_tool_args(argv, TOOLS[name].schema()["inputSchema"])
        res = call_tool(name, args, deadline=None)
        if "structuredContent" in res:
            print(json.dumps(res["structuredContent"], indent=2, ensure_ascii=False))
        else:
            sys.stdout.write(res["content"][0]["text"])
            if not res["content"][0]["text"].endswith("\n"):
                print()
        return 1 if res.get("isError") else 0

    if cmd == "warm":
        from .config import CONFIG
        from .fetch import start_call
        from .resources import read_resource

        genes = [g.upper() for g in argv] or CONFIG.genes

        def one(g):
            t = time.time()
            try:
                read_resource(f"bio://gene/{g}/record.json", start_call(None))
                return g, "ok", time.time() - t
            except Exception as exc:  # noqa: BLE001
                return g, f"error: {exc}", time.time() - t

        with ThreadPoolExecutor(max_workers=4) as pool:
            for g, status, dt in pool.map(one, genes):
                print(f"{g:10s} {status} ({dt:.1f}s)", flush=True)
        return 0

    if cmd == "check":
        from .fetch import Request, start_call, fetch
        from .config import CONFIG

        probes = [
            ("MyGene.info", "https://mygene.info/v3/metadata", None),
            ("Ensembl REST", f"{CONFIG.ensembl_url}/info/ping", None),
            ("UniProt", "https://rest.uniprot.org/uniprotkb/search?query=P04637&fields=accession&size=1&format=json", None),
            ("NCBI E-utilities", "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi?db=clinvar&retmode=json", None),
            ("gnomAD GraphQL", "https://gnomad.broadinstitute.org/api", b'{"query":"{ meta { clinvar_release_date } }"}'),
            ("RCSB PDB", "https://data.rcsb.org/rest/v1/core/entry/4HHB", None),
            ("AlphaFold DB", "https://alphafold.ebi.ac.uk/api/prediction/P69905", None),
            ("Reactome", "https://reactome.org/ContentService/data/database/version", None),
            ("PubChem", "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2244/property/MolecularFormula/JSON", None),
        ]
        bad = 0
        for name, url, body in probes:
            start_call(None)
            t = time.time()
            try:
                fetch(Request(url, name, body=body, ttl=0, parse="text"))
                print(f"OK    {name:18s} {time.time() - t:5.2f}s")
            except Exception as exc:  # noqa: BLE001
                bad += 1
                print(f"FAIL  {name:18s} {time.time() - t:5.2f}s  {exc}")
        if bad:
            print("\nSome upstreams are unreachable. Behind a proxy set HTTPS_PROXY; "
                  "see README (网络与代理).")
        return 1 if bad else 0

    raise SystemExit(f"unknown command {cmd!r}; see `biomount --help`")


if __name__ == "__main__":
    raise SystemExit(main())
