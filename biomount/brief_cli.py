"""Short entry points sharing Biomount's policy, argument validation and exit codes."""

import argparse

from . import __main__ as cli, claim_operations, policy

ROUTES = {
    "watch": ("audit", "advisories"),
    "claim": ("impact", "evaluate"),
    "verify": ("verify",),
    "serve": ("serve",),
    "admin": (),
}


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog="bm",
        allow_abbrev=False,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description="""Run a local evidence check or serve an MCP client.

  watch    Check an installed advisory stream once against local evidence
  claim    Evaluate rules or manage evidence with a claim operation
  verify   Check a snapshot and its files
  serve    Serve MCP over stdio

  admin    Run any original biomount command, e.g. bm admin advisory list""",
        epilog="Use bm COMMAND --help for options. Put --mode before COMMAND.\n\n" + claim_operations.HELP,
    )
    parser.add_argument("--mode", choices=policy.MODES, action="append")
    parser.add_argument("--private", action="store_true", help="legacy local-only mode")
    parser.add_argument("command", nargs="?", choices=ROUTES)
    parser.add_argument("args", nargs=argparse.REMAINDER, help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    if not args.command:
        parser.print_help()
        return 0

    prefix = ["--private"] if args.private else []
    if args.mode:
        prefix.extend(("--mode", max(args.mode, key=policy.MODES.index)))
    if args.command == "admin":
        # A nested global option could replace a stricter mode in the original CLI.
        if not args.args:
            args.args.append("--help")
        elif args.args[0].startswith("-") and args.args[0] not in ("-h", "--help"):
            parser.error("put global options before admin, e.g. bm --mode offline admin check")
    if args.command == "claim" and args.args and args.args[0] in claim_operations.OPERATIONS:
        return cli.main([*prefix, "impact", *args.args])
    return cli.main([*prefix, *ROUTES[args.command], *args.args])


if __name__ == "__main__":
    raise SystemExit(main())
