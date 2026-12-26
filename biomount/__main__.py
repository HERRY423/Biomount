"""Public bm routes and compatibility handlers. With no arguments, serve MCP over stdio."""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time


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
        elif kind == "array":
            out[name] = json.loads(value)
        elif kind == "boolean":
            out[name] = value.lower() in ("1", "true", "yes")
        else:
            out[name] = value
        i += 1
    return out


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    from . import brief_cli, policy
    prefix = []
    modes, legacy = [], False
    while argv and (argv[0] in ("--private", "--mode") or argv[0].startswith("--mode=")):
        arg = argv.pop(0)
        if arg == "--private":
            legacy = True
        elif arg == "--mode" and not argv:
            raise SystemExit("--mode requires open, private or offline")
        else:
            modes.append(arg.split("=", 1)[1] if "=" in arg else argv.pop(0))
    cmd = argv.pop(0) if argv else "serve"
    if cmd in brief_cli.COMMANDS:
        translated = brief_cli.route(cmd, argv)
        if translated is None:
            return 0
        cmd, *argv = translated
    if cmd == "check":
        opts = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
        opts.add_argument("--mode", choices=policy.MODES, action="append", default=[])
        args, argv = opts.parse_known_args(argv)
        modes.extend(args.mode)
    if any(m not in policy.MODES for m in modes):
        print("biomount: --mode must be open, private or offline", file=sys.stderr)
        return 2
    if cmd in ("-h", "--help", "help"):
        brief_cli.parser().print_help()
        return 0
    mode = max(modes, key=policy.MODES.index, default=None)
    if legacy:
        prefix.append("--private")
    if mode:
        prefix.extend(("--mode", mode))
    try:
        if cmd == "watch" and argv[:1] == ["--scan"]:
            from . import radar
            with policy.mount(mode, None, legacy):
                return radar.command(argv[1:])
        if cmd in ("serve", "stdio"):
            explicit = any(v.partition("=")[0] in ("--code", "--profile") for v in argv)
            classic = "--classic" in argv
            if classic and explicit:
                raise ValueError("choose --classic or --code")
            if classic:
                argv.remove("--classic")
            bound = os.environ.get("BIOMOUNT_PROJECT") or os.environ.get("BIOMOUNT_SNAPSHOT")
            if explicit or not (argv or classic or bound):
                from . import code_host
                with policy.mount(mode, None, legacy):
                    return code_host.command(argv)
        if (cmd in brief_cli.LOCAL or brief_cli.is_locked(cmd, argv)
                or (cmd, argv[:1]) in (("serve", ["--daemon"]), ("verify", ["--grounded"]))):
            with policy.mount(mode, None, legacy), policy.mount("offline"):
                if cmd == "watch" and argv[:1] == ["--triage"]:
                    from . import triage
                    return triage.command(argv[1:])
                from . import study
                if brief_cli.is_locked(cmd, argv):
                    return study.locked(cmd, argv)
                return study.dispatch(cmd, argv)
        project = None
        if cmd in ("call", "read", "serve", "stdio", "list", "freeze", "warm", "check", "data"):
            select = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
            select.add_argument("--project")
            select.add_argument("--snapshot")
            select.add_argument("--workspace")
            options, rest = select.parse_known_args(argv)
            if options.workspace and cmd not in ("read", "serve", "stdio", "list"):
                raise ValueError("--workspace is for resource reads")
            path = options.project or (None if options.snapshot or options.workspace else os.environ.get("BIOMOUNT_PROJECT"))
            if path:
                from .projects import Project
                project = Project.load(path)
            if cmd in ("call", "check", "data") and options.snapshot:
                raise ValueError("--snapshot is for resource reads")
            if cmd == "data":
                argv = rest
        with policy.mount(mode, project, legacy):
            return _main(cmd, argv, project, prefix)
    except ModuleNotFoundError as exc:
        if not (exc.name or "").startswith(("biomount.rna_", "biomount.spatial_")):
            raise
        print("Install the matching biomount-reference-stats package for this analysis.", file=sys.stderr)
        return 2
    except policy.PolicyDenied as exc:
        print(str(exc), file=sys.stderr)
        return 77
    except (ValueError, OSError, KeyError) as exc:
        print(f"biomount: {exc}", file=sys.stderr)
        from .claim_operations import ALL_OPERATIONS
        evidence = cmd == "impact" and argv and (argv[0] == "evaluate" or argv[0] in ALL_OPERATIONS)
        return 2 if (cmd in brief_cli.LOCAL or brief_cli.is_locked(cmd, argv)
                     or (cmd, argv[:1]) == ("verify", ["--grounded"]) or cmd in ("recheck", "observatory", "incremental", "columnar", "report", "domain", "omics") or
                     (cmd == "audit" and argv[:1] != ["egress"]) or evidence) else 1


def _main(cmd, argv, selected_project, prefix):
    from . import policy
    if cmd in ("report", "domain", "omics"):
        if cmd == "report" and argv[:1] == ["review"]:
            from .report_review import command
            with policy.mount("offline"):
                return command(argv[1:])
        if cmd == "report" and argv[:1] == ["compile"]:
            from .living_report import command
            with policy.mount("offline"):
                return command(argv[1:])
        if cmd == "report" and argv[:1] == ["verify"]:
            from .report import command
            return command(argv[1:])
        if cmd == "report":
            from .report_browser import command
        elif cmd == "domain":
            from .experimental.domain_evidence import command
        else:
            from .experimental.omics import command
        with policy.mount("offline"):
            return command(argv)
    # Keep a snapshot directory named "report" usable with legacy verify flags.
    if cmd == "verify" and argv[:1] == ["report"] and any(
            arg.partition("=")[0] in ("--template", "--rules", "--workspace", "--baseline", "--verify",
                                      "--out", "-h", "--help") for arg in argv[1:]):
        from .report import command
        return command(argv[1:])
    if cmd == "observatory":
        from .observatory import command
        return command(argv)
    if cmd == "columnar":
        from .columnar import command
        return command(argv)
    if cmd == "incremental":
        from .experimental.incremental import command
        return command(argv)
    if cmd == "advisory":
        from .advisory_cli import command
        return command(argv)
    if cmd == "attest":
        from .attest import command
        return command(argv)
    if cmd == "impact":
        if argv[:1] == ["evaluate"]:
            from .claims import command
            return command(argv[1:], prog="bm claim")
        from .impact import command
        return command(argv)
    if cmd == "sandbox":
        from .sandbox import command
        return command(argv)
    if cmd == "backing":
        from .experimental.backing import command
        return command(argv)
    if cmd == "mount":
        from .mount import run
        return run(argv, prefix)
    if cmd == "workspace":
        from .workspace import command
        return command(argv)
    if cmd == "evidence":
        from .readset import command
        return command(argv)
    if cmd == "workflow":
        from .workflow import command
        return command(argv)
    if cmd == "recheck":
        from .recheck import command
        return command(argv)
    if cmd in ("call", "read"):
        limit = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
        limit.add_argument("--wait", type=float)
        wait, argv = limit.parse_known_args(argv)
        if wait.wait is not None:
            import subprocess
            if not math.isfinite(wait.wait) or wait.wait <= 0:
                limit.error("--wait must be a finite, positive number of seconds")
            # A Python interpreter joins its HTTP workers on exit. Supervise the CLI
            # process so a slow socket cannot extend the workflow's wall-clock budget.
            try:
                child = subprocess.run([sys.executable, "-m", "biomount", *prefix, cmd, *argv],
                                       capture_output=True, timeout=wait.wait)
            except subprocess.TimeoutExpired:
                print(f"BIOMOUNT_PENDING: CLI wait budget of {wait.wait:g}s expired. "
                      "Retry with a longer --wait or prefetch with biomount warm.", file=sys.stderr)
                return 75
            for stream, data in ((sys.stdout, child.stdout), (sys.stderr, child.stderr)):
                if hasattr(stream, "buffer"):
                    stream.buffer.write(data)
                else:
                    stream.write(data.decode("utf-8", "replace"))
            return child.returncode

    if cmd == "project":
        from .discovery import command
        return command(argv)

    if cmd == "audit":
        if argv[:1] == ["claims"]:
            from .claims import command
            return command(argv[1:])
        if argv and argv[0] != "egress" and not argv[0].startswith("-"):
            from .advisory_cli import audit
            return audit(argv)
        from .ledger import report
        parser = argparse.ArgumentParser(prog="biomount audit")
        parser.add_argument("kind", choices=["egress", "advisories", "claims"])
        parser.add_argument("--since")
        parser.add_argument("--check-variant")
        parser.add_argument("--expect-head")
        opts = parser.parse_args(argv)
        result = report(verify=True, since=opts.since, variant=opts.check_variant)
        if opts.expect_head and opts.expect_head != result["head"]:
            raise ValueError("egress ledger differs from the expected head")
        print(json.dumps(result, indent=2))
        return 0

    if cmd == "data":
        from .fetch import UpstreamError
        from .local import data_command
        try:
            return data_command(argv, selected_project, open_requested=prefix == ["--mode", "open"])
        except UpstreamError as exc:
            print(str(exc), file=sys.stderr)
            return 1

    if cmd == "eval":
        from pathlib import Path
        from .evaluation import describe, grade, parse_submission
        from .snapshots import Snapshot
        parser = argparse.ArgumentParser(prog="biomount eval")
        parser.add_argument("--snapshot", required=True)
        parser.add_argument("--expect")
        mode = parser.add_mutually_exclusive_group(required=True)
        mode.add_argument("--describe", action="store_true")
        mode.add_argument("--submission")
        opts = parser.parse_args(argv)
        try:
            snapshot = Snapshot(opts.snapshot, opts.expect)
            report = describe(snapshot) if opts.describe else grade(
                snapshot, parse_submission(Path(opts.submission).read_text(encoding="utf-8-sig")))
            print(json.dumps(report, indent=2))
            return 0 if report.get("pass", True) else 1
        except (OSError, ValueError, KeyError, TypeError) as exc:
            print(f"biomount eval: {exc}", file=sys.stderr)
            return 2

    if cmd == "index-reference":
        from .reference import index_reference
        parser = argparse.ArgumentParser(prog="biomount index-reference")
        parser.add_argument("--fasta", required=True)
        parser.add_argument("--store", required=True)
        parser.add_argument("--build", choices=["GRCh37", "GRCh38"], required=True)
        opts = parser.parse_args(argv)
        try:
            print(json.dumps(index_reference(opts.fasta, opts.store, opts.build), indent=2))
            return 0
        except (ValueError, OSError) as exc:
            print(f"biomount: {exc}", file=sys.stderr)
            return 1

    if cmd == "index-clinvar":
        from .clinvar_index import build_index
        parser = argparse.ArgumentParser(prog="biomount index-clinvar")
        parser.add_argument("--input", required=True)
        parser.add_argument("--output", required=True)
        opts = parser.parse_args(argv)
        try:
            print(json.dumps(build_index(opts.input, opts.output), indent=2))
            return 0
        except (OSError, ValueError) as exc:
            print(f"biomount: {exc}", file=sys.stderr)
            return 1

    if cmd in ("serve", "stdio", "read", "list", "freeze", "verify"):
        from .config import CONFIG
        from .fetch import UpstreamError, start_call
        from .resources import list_resources, read_resource
        from .snapshots import Snapshot, freeze

        extra = {"verify": "Use bm verify --grounded --help for reports or bm verify --locked FILE --verify PROOF.",
                 "serve": "Use bm serve --daemon DIR to start a private local session."}
        parser = argparse.ArgumentParser(prog=f"biomount {cmd}", epilog=extra.get(cmd))
        if cmd in ("serve", "stdio"):
            parser.add_argument("--code", action="store_true", help="two-tool default, use --code --help for sources")
            parser.add_argument("--profile", help="combine Code Mode sources in a host-owned JSON file")
            parser.add_argument("--classic", action="store_true", help="use the previous catalog and wire format")
            parser.add_argument("--full-catalog", action="store_true",
                                help="include local study, spatial and literature network tools on stdio")
            parser.add_argument("--http-config", metavar="FILE",
                                help="serve a public verification workspace over OAuth-protected Streamable HTTP")
            parser.add_argument("--http-port", type=int, help="loopback port behind an HTTPS proxy (default 8765)")
            parser.add_argument("--dynamic", action="store_true", help="offline, lazy resource templates")
            parser.add_argument("--live", action="store_true", help="follow changes to local release selections")
            parser.add_argument("--session", metavar="DIR", help="record successful tool reads in a new local session")
            parser.add_argument("--report-rules", help="enable read-only report compilation on a public --workspace")
            parser.add_argument("--watch-observatory", help="audit the current public workspace snapshot at startup")
            parser.add_argument("--watch-expect", help="independent Observatory release ID pin")
            parser.add_argument("--watch-trusted-root", help="independent Sigstore trust root for signed releases")
            parser.add_argument("--watch-max-age-days", type=int, help="reject older or future observations")
            parser.add_argument("--watch-allow-sample", action="store_true", help="allow sample observations")
        if cmd != "verify":
            mode = parser.add_mutually_exclusive_group()
            mode.add_argument("--project")
            if cmd != "freeze":
                mode.add_argument("--snapshot")
                mode.add_argument("--workspace")
        if cmd == "read":
            parser.add_argument("uri")
        if cmd == "freeze":
            parser.add_argument("--store", required=True)
            parser.add_argument("--use", action="append", default=[], metavar="DATASET=RELEASE")
            parser.add_argument("--redact-sample", action="store_true")
            mode.add_argument("--genes", nargs="+")
        if cmd == "verify":
            parser.add_argument("directory")
            parser.add_argument("--expect")
            output = parser.add_mutually_exclusive_group()
            output.add_argument("--ids", action="store_true", help="show archive, evidence and execution identifiers")
            output.add_argument("--compare", metavar="DIRECTORY", help="verify and compare both archives")
        opts = parser.parse_args(argv)
        try:
            if cmd == "verify":
                snapshot = Snapshot(opts.directory, opts.expect)
                snapshot.verify()
                if opts.compare:
                    other = Snapshot(opts.compare)
                    other.verify()
                    print(json.dumps(snapshot.compare_content(other), sort_keys=True))
                elif opts.ids:
                    print(json.dumps(snapshot.identifiers(), sort_keys=True))
                else:
                    print(snapshot.id)
                return 0
            project_path = opts.project
            snapshot_path = getattr(opts, "snapshot", None)
            workspace_path = getattr(opts, "workspace", None)
            if not (project_path or snapshot_path or workspace_path or getattr(opts, "genes", None)):
                project_path = os.environ.get("BIOMOUNT_PROJECT")
                if cmd != "freeze":
                    snapshot_path = os.environ.get("BIOMOUNT_SNAPSHOT")
            if project_path and snapshot_path:
                raise ValueError("select one of BIOMOUNT_PROJECT and BIOMOUNT_SNAPSHOT")
            if cmd in ("serve", "stdio"):
                if opts.session and (workspace_path or snapshot_path or opts.report_rules or opts.http_config):
                    raise ValueError("capture sessions require a local stdio data server")
                if opts.http_config is not None:
                    if (cmd == "stdio" or not opts.report_rules or not workspace_path or opts.full_catalog
                            or opts.watch_allow_sample or opts.live or opts.dynamic):
                        print("biomount: HTTP requires serve --workspace DIR --report-rules FILE "
                              "and a frozen public comparison", file=sys.stderr)
                        return 2
                elif opts.http_port is not None:
                    print("biomount: --http-port requires --http-config", file=sys.stderr)
                    return 2
                watch = (opts.watch_observatory, opts.watch_expect, opts.watch_trusted_root, opts.watch_max_age_days)
                if any(value is not None for value in watch) or opts.watch_allow_sample:
                    if not (opts.report_rules and opts.watch_observatory and opts.watch_expect):
                        print("biomount: watch requires --report-rules, --watch-observatory and --watch-expect",
                              file=sys.stderr)
                        return 2
                if opts.report_rules is not None:
                    from .server import serve_stdio
                    from .verification_tools import open_workspace
                    if not workspace_path or opts.live or opts.dynamic:
                        raise ValueError("--report-rules requires a frozen --workspace")
                    with policy.mount("offline"):
                        view = open_workspace(opts)
                        if opts.http_config is not None:
                            from .mcp_http import serve
                            return serve(view, opts.http_config, opts.http_port)
                        serve_stdio(snapshot=view)
                    return 0
            project = selected_project if project_path else None
            if cmd == "freeze":
                from .local import release_overrides
                genes = None if project else (opts.genes or CONFIG.genes)
                receipt = freeze(opts.store, genes, project=project, redact_sample=opts.redact_sample,
                                 use=release_overrides(opts.use))
                print(json.dumps(receipt, indent=2))
                if opts.redact_sample or (project and project.sample_derived):
                    print("contains_sample_data: true. This snapshot contains sample-derived records.", file=sys.stderr)
                if receipt["source_providers"]:
                    print("Raw source evidence from " + ", ".join(receipt["source_providers"])
                          + ". Review manifest.json source_notices before redistribution.", file=sys.stderr)
                return 0
            if workspace_path:
                from .workspace import open_view
                snapshot = open_view(workspace_path)
            else:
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
                from contextlib import nullcontext
                from . import session
                with session("stdio", root=opts.session) if opts.session else nullcontext() as observed:
                    serve_stdio(snapshot=snapshot, project=project, live=opts.live, dynamic=opts.dynamic,
                                full_catalog=opts.full_catalog)
                if observed:
                    print(json.dumps(observed.receipt), file=sys.stderr)
            return 0
        except (ValueError, OSError, KeyError, UpstreamError, TypeError, RecursionError, OverflowError) as exc:
            if getattr(opts, "report_rules", None) is not None:
                print("biomount: cannot verify public workspace, report rules or requested observation", file=sys.stderr)
                return 2
            if isinstance(exc, (TypeError, RecursionError, OverflowError)):
                raise
            print(f"biomount: {exc}", file=sys.stderr)
            return 1

    from .tools import TOOLS

    if cmd == "tools":
        for t in TOOLS.values():
            print(f"{t.name:20s} {t.description.split('. ')[0]}")
        return 0

    if cmd == "call":
        from .server import call_tool
        parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
        parser.add_argument("--project")
        _, argv = parser.parse_known_args(argv)

        if not argv:
            raise SystemExit("usage: biomount call TOOL [--name value ...]")
        name = argv.pop(0)
        if name not in TOOLS:
            raise SystemExit(f"unknown tool {name}; see `biomount tools`")
        if argv and argv[0] in ("-h", "--help"):
            print(json.dumps(TOOLS[name].schema(), indent=2))
            return 0
        args = _parse_tool_args(argv, TOOLS[name].schema()["inputSchema"])
        res = call_tool(name, args, deadline=None, project=selected_project)
        value = res.get("structuredContent")
        raw_text = (isinstance(value, dict) and set(value) == {"text", "mime_type"}
                    and isinstance(value["mime_type"], str) and isinstance(value["text"], str)
                    and res["content"] == [{"type": "text", "text": value["text"]}])
        if value is not None and not raw_text:
            print(json.dumps(value, indent=2, ensure_ascii=False))
        else:
            sys.stdout.write(res["content"][0]["text"])
            if not res["content"][0]["text"].endswith("\n"):
                print()
        if res.get("_meta", {}).get("biomount/status") == "pending":
            return 75
        if res.get("_meta", {}).get("biomount/status") == "policy_denied":
            return 77
        return 1 if res.get("isError") else 0

    if cmd == "warm":
        from .config import CONFIG
        from .fetch import start_call
        from .projects import acquire
        from .policy import PolicyDenied

        parser = argparse.ArgumentParser(prog="biomount warm")
        parser.add_argument("--project")
        parser.add_argument("genes", nargs="*")
        opts = parser.parse_args(argv)
        if opts.genes and opts.project:
            parser.error("choose either positional genes or --project")
        project_file = opts.project or (os.environ.get("BIOMOUNT_PROJECT") if not opts.genes else None)
        project = selected_project if project_file else None
        if project:
            work = [(kind, key) for kind, key, _ in project.groups()]
        else:
            work = [("gene", g.upper()) for g in (opts.genes or CONFIG.genes)]

        def one(group):
            kind, key = group
            t = time.monotonic()
            start_call(None)
            try:
                value = acquire(kind, key, project.assembly if project else "GRCh38")
                failures = []
                if kind == "releases":
                    failures = value.get("errors", [])
                elif kind == "gene":
                    failures = [name for name, entry in value["components"].items()
                                if entry["status"] in ("upstream_error", "error")]
                status = "error: " + ", ".join(failures) if failures else "ok"
            except PolicyDenied as exc:
                return kind, key, str(exc), time.monotonic() - t, 77
            except Exception as exc:  # noqa: BLE001
                status = f"error: {exc}"
            return kind, key, status, time.monotonic() - t, int(status != "ok")

        code = 0
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=4) as pool:
            from contextvars import copy_context
            jobs = [pool.submit(copy_context().run, one, group) for group in work]
            for kind, key, status, dt, result_code in (job.result() for job in jobs):
                print(f"{kind} {key}  {status} ({dt:.1f}s)", flush=True)
                code = max(code, result_code)
        return code

    if cmd == "check":
        parser = argparse.ArgumentParser(prog="biomount check")
        parser.add_argument("--project")
        parser.parse_args(argv)
        from .fetch import Request, start_call, fetch
        from .config import CONFIG
        if CONFIG.restricted:
            from .local import readiness
            print(json.dumps(readiness(selected_project), indent=2))
            return 0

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
                fetch(Request(url, name, input_class="S0", body=body, ttl=0, parse="text"))
                print(f"OK    {name:18s} {time.time() - t:5.2f}s")
            except Exception as exc:  # noqa: BLE001
                bad += 1
                print(f"FAIL  {name:18s} {time.time() - t:5.2f}s  {exc}")
        if bad:
            print("\nSome upstreams are unreachable. If your network requires a proxy, "
                  "set HTTPS_PROXY and retry.")
        return 1 if bad else 0

    raise SystemExit(f"unknown command {cmd!r}; see `biomount --help`")


if __name__ == "__main__":
    raise SystemExit(main())
