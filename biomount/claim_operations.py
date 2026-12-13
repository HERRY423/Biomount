"""Claim operations shared by the short CLI and the impact subcommands."""

import importlib

from . import policy

OPERATIONS = {
    "compile": ("claim_dsl", "Compile a text rule into a typed claim"),
    "adjudicate": ("adjudication", "Prepare a blinded panel or compare independent judgements"),
    "cache": ("action_cache", "Reuse signed results of a public calculation"),
    "timeline": ("temporal", "Read as-of evidence or compare historical views"),
    "fragility": ("fragility", "Rank review work from observed follow-up and dependencies"),
    "badge": ("badges", "Issue, verify or subscribe to evidence badges"),
    "contribute": ("writeback", "Prepare or check a local contribution for human review"),
    "incremental": ("incremental", "Preview changes and check them against full replay"),
}
HELP = "Additional operations, e.g. bm claim compile --help\n" + "\n".join(
    f"  {verb:13} {help_text}" for verb, (_, help_text) in OPERATIONS.items()
)


def dispatch(argv):
    # The module names are fixed by the application, never supplied by the rules file.
    module = importlib.import_module("." + OPERATIONS[argv[0]][0], __package__)
    with policy.mount("offline"):
        return module.command(argv[1:])
