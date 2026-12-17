"""Run BioClaimBench v0 offline against an answer file or a deterministic control."""

import argparse
import json
from pathlib import Path

from .score import PROMPT, answer, cards, read_report, score


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--split", choices=["all", "vcv", "historical", "synthetic"], default="all")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--questions", action="store_true")
    group.add_argument("--score", type=Path, metavar="REPORT.json")
    group.add_argument("--control", choices=["carry-forward", "abstain", "field-replay", "biomount-v3"])
    options = parser.parse_args()
    try:
        tasks = {k: c for k, c in cards().items() if options.split in ("all", c["source"])}
        if options.questions:
            result = {"instructions": PROMPT, "questions": list(tasks.values())}
        else:
            if options.control == "biomount-v3":
                if options.split != "vcv":
                    parser.error("biomount-v3 requires --split vcv")
                from .replay import replay
                rows = replay(tasks)
            elif options.score:
                rows = read_report(options.score)
            else:
                rows = [answer(card, options.control) for card in tasks.values()]
            result = {"deterministic_control": options.control, "split": options.split, **score(tasks, rows)}
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
