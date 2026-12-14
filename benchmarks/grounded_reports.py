"""Offline slot accuracy and refusal controls. No model, no human labels, no holdout access."""

import argparse
import json
from pathlib import Path
import runpy

from biomount import claims, policy
from biomount.report import Refusal, ReportCompiler
from biomount.snapshots import digest

ROOT = Path(__file__).resolve().parents[1]


def run(args):
    reference = runpy.run_path(str(ROOT / "examples/independent-vcv/reference.py"))
    fixed = reference["reference"](reference["panel"](), args.capture)
    if args.capture and fixed["basis"] != {"two_xml": 50}:
        raise ValueError("XML mode needs both archived versions for all pairs")
    compiler = ReportCompiler(args.rules, baseline=args.baseline, current=args.current)
    template, expected = [], []
    for case in fixed["cases"]:
        prefix = "{{bio:" + case["id"] + ":"
        slots = [prefix + k + "}}" for k in ("1.entity", "1.baseline", "1.current", "2.baseline", "2.current", "status")]
        values = [case["id"], *case["classification"], *case["stars"], case["status"]]
        for lines, fields in ((template, slots), (expected, values)):
            lines.append("{}   Classification {} → {}    Review stars {} → {}    Rule {}\n".format(*fields))
    text = "".join(template)
    info, files = compiler.render(text)
    if files["report.txt"].decode() != "".join(expected) or len(info["bindings"]) != 300:
        raise ValueError("rendered values differ from independent reference")
    if len(fixed["cases"]) != 50 or len(set(expected)) != 50:
        raise ValueError("expected the entire fixed public panel")
    sample = "{{bio:VCV000598618:2.current}}"
    controls = {
        "unbound_accession": ("VCV000598618 " + sample, "unbound_number_or_id"),
        "unbound_assembly": ("GRCh37 " + sample, "unbound_number_or_id"),
        "unbound_statistic": ("q=1.24e-5 " + sample, "unbound_number_or_id"),
        "unknown_paper": ("{{bio:pmid:1671712}} " + sample, "unknown_or_ambiguous_paper"),
        "invalid_format": ("{{bio:VCV000598618:1.current|f2}}", "format_requires_number"),
        "unknown_rule": ("{{bio:none:status}}", "unknown_claim"),
        "missing_term": ("{{bio:VCV000598618:3.current}}", "unknown_premise"),
        "synthetic_sign": ("− " + sample, "ambiguous_slot_boundary"),
        "inline_expression": (sample[:-2] + "+1}}", "invalid_slot"),
        "substituted_id": ("PMID_" + sample, "ambiguous_slot_boundary"),
    }
    refused = {}
    for name, (invalid, code) in controls.items():
        try:
            compiler.render(invalid)
        except Refusal as exc:
            if exc.issue["code"] != code:
                raise
            refused[name] = code
        else:
            raise ValueError("failed refusal control " + name)
    # Known false narrative on purpose. A field compiler cannot check the direction in prose.
    wrong = "Review stars fell from {{bio:VCV000598618:2.baseline}} to " + sample + "."
    _, negative = compiler.render(wrong)
    if negative["report.txt"] != b"Review stars fell from 1 to 2.":
        raise ValueError("revisit the narrative limitation control")
    claims.publish(files, args.out, None)
    return {"pairs": len(expected), "scope": info["scope"], "reference": fixed["basis"],
            "reference_sha256": fixed["panel_sha256"], "slots_checked": len(info["bindings"]),
            "statuses": fixed["statuses"], "changed_classes": fixed["changed_classes"],
            "text_sha256": digest(files["report.txt"]), "refused": refused,
            "accepted_wrong_direction_control": True, "model": "not_run", "human_review": False}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for name in ("baseline", "current", "rules", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    parser.add_argument("--capture", type=Path, help="optional independent-vcv directory with all 100 archived XML files")
    with policy.mount("offline"):
        print(json.dumps(run(parser.parse_args()), indent=2, sort_keys=True))
