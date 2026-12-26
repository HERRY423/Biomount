"""One public command map for both entry points. Experiments require explicit opt-in."""

import argparse

from . import __main__ as cli, claim_operations, policy

ROUTES = {
    "init": ("init",), "lock": ("lock",), "cite": ("cite",),
    "claim": ("impact", "evaluate", "--graph"), "verify": ("verify",),
    "watch": ("audit", "advisories"), "trace": ("impact", "trace"), "publish": ("publish",),
}
SUPPORT = {"report": ("report",), "serve": ("serve",), "data": ("data",), "pack": ("pack",)}
COMMANDS = {**ROUTES, **SUPPORT, "gaps": ("watch", "--gaps"), "triage": ("watch", "--triage"),
            "radar": ("watch", "--scan"), "review": ("report", "review"), "x": (), "exp": ()}
LOCAL = {"init", "lock", "cite", "publish", "pack"}


def is_locked(command, args):
    if command == "serve" and any(x.partition("=")[0] == "--evidence-cache" for x in args):
        return True
    if command == "watch" and args[:1] in (["--gaps"], ["--triage"], ["--scan"]):
        return True
    return command in {"cite", "claim", "verify", "watch", "trace", "publish", "serve"} and any(
        arg.partition("=")[0] == "--locked" for arg in args)


_DATA = {"workspace": "workspace", "verify-snapshot": "verify", "freeze": "freeze", "advisory": "advisory",
         "observatory": "observatory", "columnar": "columnar", "check": "check",
         "index-reference": "index-reference", "index-clinvar": "index-clinvar"}
_EXPERIMENTS = ("domain", "omics", "backing", "sandbox", "mount")


def parser():
    root = argparse.ArgumentParser(
        prog="bm",
        usage="bm [--mode MODE] COMMAND [OPTIONS]",
        allow_abbrev=False,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description="""Review evidence changes offline. Try bm watch --demo --text
  init     Run bm init study to prepare two snapshots and review.claim
  lock     Pin the evidence and rules in biomount.lock
  cite     Attach verifiable tokens to report text
  claim    Evaluate conditions and save receipts
  verify   Replay proofs, check --grounded text or verify a snapshot
  watch    Review changes with bm watch --locked biomount.lock --radar
  radar    Scan references, VCF sites and DE tables together, or try bm radar --demo
  review   Recheck an existing report against local evidence, or try bm review --demo
  gaps     Rank missing evidence with bm gaps --locked biomount.lock
  triage   Screen planned observations by information per cost before calling tools
  trace    Follow dependencies to affected outputs
  publish  Export a local claim receipt and RO-Crate
  serve    Start MCP or a local --daemon
  pack     Check, install or run a reviewed rule pack
  x        Explore optional tools""",
        epilog="Use bm COMMAND --help or add --locked biomount.lock.",
    )
    root.add_argument("--mode", choices=policy.MODES, action="append")
    root.add_argument("--private", action="store_true", help=argparse.SUPPRESS)
    root.add_argument("command", nargs="?", help=argparse.SUPPRESS)
    root.add_argument("args", nargs=argparse.REMAINDER, help=argparse.SUPPRESS)
    return root


def route(command, tail):
    """Translate public routes into existing handlers without changing arguments."""
    first = tail[0] if tail else None
    if command in ("gaps", "triage", "radar"):
        # Discovery subview. Both entry points use the same offline watch route.
        return [*COMMANDS[command], *tail]
    if is_locked(command, tail):
        return [command, *tail]
    if command in ("exp", "x"):
        if first in ("report", "data"):
            return route(first, tail[1:])
        choices = ("report", "data", *claim_operations.EXPERIMENTAL, *_EXPERIMENTS)
        if first in (None, "-h", "--help"):
            print("Experimental only. These tools have no stability guarantee.\n"
                  "Usage: bm x {" + ",".join(choices) + "} [OPTIONS]")
            return None
        if first in claim_operations.EXPERIMENTAL:
            return ["impact", *tail]
        if first in _EXPERIMENTS:
            return tail
        parser().error("unknown experiment. Run bm x --help")
    if command not in COMMANDS:
        parser().error("choose one of " + ", ".join(ROUTES))
    if command == "verify" and first == "report" and not tail[1:]:
        parser().error("see bm report verify --help")
    if command == "claim":
        if first == "migrate":
            return ["impact", "v3", *tail]
        if first in claim_operations.EXPERIMENTAL:
            parser().error(f"this operation requires bm exp {first}")
        if first in claim_operations.OPERATIONS:
            return ["impact", *tail]
    if command == "report":
        if first in (None, "-h", "--help"):
            print("bm report review   Link existing prose to evidence and monitor reviewed rules\n"
                  "bm report compile  Render a living Markdown report from pinned observations\n"
                  "bm report verify   Check a report against .claim rules or replay it with --verify\n"
                  "bm report build    Build an offline HTML viewer, optionally with a signature")
            return None
        if first == "verify" and not tail[1:]:
            parser().error("see bm report verify --help")
    if command == "data":
        if first in _DATA:
            return [_DATA[first], *tail[1:]]
        if first in (None, "-h", "--help"):
            print("Prepare evidence for bm watch and bm claim.\n\n"
                  "  bm data feed sync         Install a signed Observatory release\n"
                  "  bm data advisory list     List installed advisory streams\n"
                  "  bm data check             Check available data and upstreams\n"
                  "  bm data freeze            Capture a snapshot for comparison\n"
                  "  bm data workspace build   Pair two snapshots for an MCP review\n"
                  "  bm data verify-snapshot   Check a snapshot against its manifest\n\n"
                  "Use bm data COMMAND --help for options.")
            return None
    return [*COMMANDS[command], *tail]


def main(argv=None):
    root = parser()
    args = root.parse_args(argv)
    if not args.command:
        root.print_help()
        return 0
    translated = route(args.command, args.args)
    if translated is None:
        return 0
    prefix = ["--private"] if args.private else []
    if args.mode:
        prefix.extend(("--mode", max(args.mode, key=policy.MODES.index)))
    return cli.main([*prefix, *translated])


if __name__ == "__main__":
    raise SystemExit(main())
