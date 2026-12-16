"""Five public routes. Experimental tools require an explicit opt-in."""

import argparse

from . import __main__ as cli, claim_operations, policy

ROUTES = {
    "watch": ("audit", "advisories"),
    "claim": ("impact", "evaluate"),
    "report": ("report",),
    "serve": ("serve",),
    "data": ("data",),
}
_DATA = {"verify-snapshot": "verify", "freeze": "freeze", "advisory": "advisory",
         "observatory": "observatory", "columnar": "columnar", "check": "check",
         "index-reference": "index-reference", "index-clinvar": "index-clinvar"}
_EXPERIMENTS = ("domain", "omics", "backing", "sandbox", "mount")


def _route(parser, command, tail):
    first = tail[0] if tail else None
    if command == "exp":
        choices = (*claim_operations.EXPERIMENTAL, *_EXPERIMENTS)
        if first in (None, "-h", "--help"):
            print("Experimental only. These tools have no stability guarantee.\n"
                  "Usage: bm exp {" + ",".join(choices) + "} [OPTIONS]")
            return None
        if first in claim_operations.EXPERIMENTAL:
            return ["impact", *tail]
        if first in _EXPERIMENTS:
            return tail
        parser.error("unknown experiment. Run bm exp --help")
    if command not in ROUTES:
        parser.error("choose one of " + ", ".join(ROUTES))
    if command == "claim":
        if first in claim_operations.EXPERIMENTAL:
            parser.error(f"this operation requires bm exp {first}")
        if first in claim_operations.OPERATIONS:
            return ["impact", *tail]
    if command == "report":
        if first in (None, "-h", "--help"):
            print("bm report verify   Compile anchored evidence or replay a report with --verify\n"
                  "bm report build    Build an offline HTML viewer, optionally with a signature")
            return None
        if first == "verify":
            if not tail[1:]:
                parser.error("see bm report verify --help")
            return ["report", *tail]
    if command == "data":
        if first in _DATA:
            return [_DATA[first], *tail[1:]]
        if first in ("-h", "--help"):
            print("Additional data commands: " + ", ".join(_DATA))
    return [*ROUTES[command], *tail]


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog="bm",
        allow_abbrev=False,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description="""Try the offline ClinVar example with no setup or private data.

  bm watch --demo --text
  bm watch --demo --html review.html

  watch    Check a local file against trusted changes
  claim    Compile or evaluate claims and inspect dependencies
  report   Verify a report or build an offline proof browser
  serve    Serve MCP over stdio
  data     Manage local datasets, snapshots and advisories""",
        epilog="Use bm COMMAND --help for options. Put --mode before COMMAND.",
    )
    parser.add_argument("--mode", choices=policy.MODES, action="append")
    parser.add_argument("--private", action="store_true", help="legacy local-only mode")
    parser.add_argument("command", nargs="?", metavar="{" + ",".join(ROUTES) + "}")
    parser.add_argument("args", nargs=argparse.REMAINDER, help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    if not args.command:
        parser.print_help()
        return 0
    route = _route(parser, args.command, args.args)
    if route is None:
        return 0
    prefix = ["--private"] if args.private else []
    if args.mode:
        prefix.extend(("--mode", max(args.mode, key=policy.MODES.index)))
    return cli.main([*prefix, *route])


if __name__ == "__main__":
    raise SystemExit(main())
