"""Render an already replayed bm claim --verify summary as MultiQC custom content."""

import argparse
import json
from pathlib import Path
import re

STATUS = ("still_holds", "now_false", "undetermined", "baseline_false")


def content(summary):
    ident, counts = summary["evaluation_id"], summary["summary"]
    if (not re.fullmatch("[a-f0-9]{64}", ident) or set(counts) != set(STATUS)
            or any(type(n) is not int or n < 0 for n in counts.values()) or not sum(counts.values())):
        raise ValueError("invalid Biomount summary")
    return {
        "id": "biomount_claims", "section_name": "Biomount claim review",
        "description": "Counts by verified evaluation ID. Unknown evidence requires review.",
        "plot_type": "table", "pconfig": {"id": "claim_counts", "title": "Claim status"},
        "data": {ident: {status: counts[status] for status in STATUS}},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("summary", type=Path)
    args = parser.parse_args()
    print(json.dumps(content(json.loads(args.summary.read_bytes()))))
