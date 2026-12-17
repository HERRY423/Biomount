"""Recompute public claim evidence for a paper. No publication or credential access."""

import argparse
import json
import os
from pathlib import Path
import re
import sys

if __name__ == "__main__" and sys.flags.isolated:
    # A pinned action checkout takes precedence over code in the paper repository.
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from biomount import claims, claim_v3, drift, policy
from biomount.projects import json_bytes
from biomount.snapshots import Snapshot


def replay(baseline, current, rules, expect):
    with policy.mount("offline"):
        snaps = {"baseline": Snapshot(baseline), "current": Snapshot(current)}
        delta = drift.compare(**snaps)
        spec = claims.load_rules(rules, snaps["baseline"].root)
        summary, files = claims.evaluate(snaps, delta, spec)
        if expect is not None and summary["evaluation_id"] != expect:
            raise ValueError("unexpected evaluation")
        doc = json.loads(files["claims.json"])
        if doc["redacted"] or doc["contains_sample_data"]:
            raise ValueError("paper outputs require public evidence")
        return snaps, spec, doc, files


def badge(doc):
    counts = doc["summary"]
    color = "#b42318" if counts["now_false"] or counts["baseline_false"] else (
        "#92400e" if counts["undetermined"] else "#066752")
    label = (f'{counts["still_holds"]} hold · {counts["now_false"]} now false · '
             f'{counts["undetermined"]} unknown')
    if counts["baseline_false"]:
        label += f' · {counts["baseline_false"]} failed at baseline'
    width = 75 + 8 * len(label)
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="24" role="img" '
            f'aria-label="Claims {label}"><title>Claims {label} / {doc["evaluation_id"]}</title>'
            f'<rect width="100%" height="24" fill="{color}"/><rect width="64" height="24" fill="#1e293b"/>'
            '<g fill="white" font-family="DejaVu Sans, sans-serif" font-size="12">'
            f'<text x="10" y="16">Claims</text><text x="72" y="16">{label}</text></g></svg>\n').encode()


def _safe(value):
    # Keep both HTML and Markdown punctuation inert, including directives and links.
    return "".join(c if c.isascii() and (c.isalnum() or c == " ") else f"&#{ord(c)};" for c in str(value))


def render(doc, template):
    """Substitute explicit slots only. Surrounding manuscript prose remains unverified."""
    rows = claim_v3.presentation(doc) if "proof_tree" in doc else doc["claims"]
    by_id = {r["id"]: r for r in rows}
    token = re.compile(r"\{bm-cite\}[ \t]+([a-zA-Z0-9][a-zA-Z0-9_.-]{0,95}?)"
                       r"(?:#([1-9][0-9]{0,5})(?:@(baseline|current))?)?(?=$|[\s,;:!?)]|\.(?=\s|$))")
    cites = []

    def substitute(match):
        name, number, side = match.groups()
        row = by_id.get(name)
        if not row or row["status"] == "undetermined" or (number is None and len(row["premises"]) != 1):
            raise ValueError("unknown, unresolved or ambiguous citation")
        position, side = int(number or 1), side or "current"
        if position > len(row["premises"]) or len(cites) >= 4096:
            raise ValueError("invalid citation index or too many citations")
        premise = row["premises"][position - 1]
        value = premise[side]
        entry = dict(claim=name, premise=position, side=side, status=row["status"],
                     field=premise["field"], snapshot=doc["snapshots"][side], **value)
        cites.append(entry)
        label = f'{name} / {entry["status"]} / {side} / {entry["field"]} / {entry["snapshot"]}'
        if "pointer" in value:
            label += " #" + value["pointer"]
        label += " / receipt " + value["receipt"]
        return (f'<span class="bm-cite" title="{_safe(label)}" '
                f'data-receipt="{_safe(value["receipt"])}">{_safe(value["actual"])}</span>')

    text = token.sub(substitute, template)
    if not cites or "{bm-cite}" in text:
        raise ValueError("supply at least one complete citation")
    return text, cites


def build(args):
    _, _, doc, proofs = replay(args.baseline, args.current, args.rules, args.expect)
    result = {"evaluation_id": doc["evaluation_id"], **doc["summary"]}
    files = {"claims.svg": badge(doc), "counts.json": json_bytes(result), **proofs}
    if args.template:
        with args.template.open("rb") as stream:
            raw = stream.read(65537)
        if len(raw) > 65536 or args.template.suffix not in (".md", ".qmd"):
            raise ValueError("expected a Markdown or Quarto template of up to 64 KiB")
        text, cites = render(doc, raw.decode("utf-8"))
        files["paper" + args.template.suffix] = text.encode()
        files["citations.json"] = json_bytes({"evaluation_id": doc["evaluation_id"],
                                              "prose_verified": False, "citations": cites})
    claims.publish(files, args.out, None)
    if args.action:
        with Path(os.environ["GITHUB_OUTPUT"]).open("a", encoding="utf-8") as stream:
            for key, value in result.items():
                print(f"{key}={value}", file=stream)
    print(json.dumps(result))
    return int(args.fail_on != "none" and (
        result["now_false"] or result["baseline_false"] or
        (args.fail_on == "any" and result["undetermined"])) > 0)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for field in ("baseline", "current", "rules", "out"):
        parser.add_argument("--" + field, type=Path, required=True)
    parser.add_argument("--template", type=Path)
    parser.add_argument("--expect")
    parser.add_argument("--action", action="store_true")
    parser.add_argument("--fail-on", choices=["any", "false", "none"], default="any")
    args = parser.parse_args()
    try:
        return build(args)
    except Exception:
        if not args.action:
            raise
        print("Could not verify public paper inputs. Check them locally.", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
