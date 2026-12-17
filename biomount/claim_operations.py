"""Claim operations shared by the short CLI and the impact subcommands."""

import importlib

from . import policy

OPERATIONS = {
    "lock": ("watch_lock", "Bind manuscript identifiers to local claim and figure labels"),
    "draft": ("capture", "Draft candidates from frozen evidence and local work"),
    "index": ("claim_index", "Build or query a pinned persistent dependency index"),
    "v3": ("claim_v3", "Migrate v2 or evaluate a three-valued claim graph"),
    "compile": ("claim_dsl", "Compile text into a claim graph"),
}
EXPERIMENTAL = {
    "adjudicate": ("adjudication", "Prepare a blinded panel or compare independent judgements"),
    "cache": ("action_cache", "Reuse signed results of a public calculation"),
    "timeline": ("temporal", "Read as-of evidence or compare historical views"),
    "fragility": ("fragility", "Rank review work from observed follow-up and dependencies"),
    "badge": ("badges", "Issue, verify or subscribe to evidence badges"),
    "contribute": ("writeback", "Prepare or check a local contribution for human review"),
    "incremental": ("incremental", "Preview changes and check them against full replay"),
}
ALL_OPERATIONS = {**OPERATIONS, **EXPERIMENTAL}
HELP = "Optional preparation and lookup (use bm claim COMMAND --help)\n" + "\n".join(
    f"  {verb:13} {help_text}" for verb, (_, help_text) in OPERATIONS.items() if verb != "v3"
) + "\n  migrate       Convert legacy JSON into a claim graph"


def dispatch(argv):
    # The module names are fixed by the application, never supplied by the rules file.
    prefix = ".experimental." if argv[0] in EXPERIMENTAL else "."
    module = importlib.import_module(prefix + ALL_OPERATIONS[argv[0]][0], __package__)
    with policy.mount("offline"):
        return module.command(argv[1:])
