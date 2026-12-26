"""Review existing prose against local evidence, then monitor confirmed predicates offline."""

import argparse
import json
import sys
import tempfile
from pathlib import Path

from . import evidence_session, policy, predicate_core, report_sources, review_bundle
from .review_import import import_review, preview, verify_preview

_DEFAULT = "biomount-review"


def create(report, evidence=(), *, out, baseline=(), assembly=None, link_symbols=False, auto_map=False):
    """Write a new, private review. No proposed rule is accepted during discovery."""
    if type(auto_map) is not bool or (auto_map and assembly is not None):
        raise ValueError("auto_map is a boolean for table data without an assembly filter")
    if auto_map:
        from . import review_import

        return review_import.automatic(report, evidence, out=out, baseline=baseline, link_symbols=link_symbols)
    if type(link_symbols) is not bool:
        raise ValueError("expected a boolean gene marker setting")
    with policy.mount("offline"):
        plan, raw, files = review_bundle.inputs(report, evidence, baseline, assembly)
        if link_symbols:
            plan["markers"] = None
        return review_bundle.write(out, plan, raw, files)


def update(
    folder,
    evidence=(),
    *,
    out,
    expect=None,
    decisions=None,
    confirm_all=False,
    replacements=None,
    revise=None,
    apply=None,
):
    """Replay the parent, apply pinned decisions, then advance all supplied editions."""
    with policy.mount("offline"):
        args = review_bundle.update(
            folder,
            evidence,
            expect=expect,
            decisions=decisions,
            confirm_all=confirm_all,
            replacements=replacements,
            revise=revise,
            apply=apply,
        )
        return review_bundle.write(out, *args)


def verify(folder, *, expect, parent=None):
    """Compare a full local replay, including the evidence session, with an independent pin."""
    with policy.mount("offline"):
        return review_bundle.verify(folder, review_bundle._pin(expect), parent=parent)[1]


def _demo(out):
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        report = root / "example.md"
        report.write_text(
            "# Example study · illustrative data\n\n"
            "AlleleID 101: ClinicalSignificance == Pathogenic.\n"
            "AlleleID 101 is P/LP.\n"
            "VCV000000202 has at least two review stars.\n"
            "AlleleID 303 is P/LP.\n"
            "gene:Example has padj < 0.05 and log2FC > 1.\n"
            "gene:Other has padj < 0.05.\n"
            "The mechanism remains an open question.\n",
            encoding="utf-8",
        )
        before, after = [], []
        for version, dest in (("before", before), ("after", after)):
            changed = version == "after"
            variants, genes = root / f"labels-{version}.tsv", root / f"expression-{version}.tsv"
            variants.write_text(
                "AlleleID\tVariationID\tClinicalSignificance\tstars\n"
                + ("101\t201\tLikely pathogenic\t2\n" if changed else "101\t201\tPathogenic\t2\n")
                + ("102\t202\tBenign\t1\n" if changed else "102\t202\tBenign\t3\n")
                + (
                    "303\t203\tConflicting classifications of pathogenicity\t1\n"
                    if changed
                    else "303\t203\tLikely pathogenic\t1\n"
                ),
                encoding="utf-8",
            )
            genes.write_text(
                "gene_id\tpadj\tlog2FoldChange\n"
                + ("Example\t0.08\t1.6\n" if changed else "Example\t0.01\t1.4\nOther\t0.03\t1.2\n"),
                encoding="utf-8",
            )
            dest.extend([variants, genes])
        return create(report, after, out=out, baseline=before)


def _gated(summary, condition):
    monitored = summary["monitored"]
    semantic = summary.get("semantic", {})
    if condition == "revision":
        return any(summary.get("revision", {}).values()) or bool(summary.get("symbol_links", {}).get("pending"))
    if condition == "semantic":
        return not semantic or semantic["admissible"] != semantic["statements"]
    if condition == "change":
        return monitored["changed"] > 0 or semantic.get("changed", 0) > 0
    if condition == "attention":
        return monitored["attention"] > 0 or semantic.get("attention", 0) > 0
    if condition == "incomplete":
        return bool(
            summary["unlinked"]
            or summary["proposed"]
            or monitored["states"].get("undetermined")
            or monitored["events"].get("gained_coverage")
            or monitored["events"].get("not_refreshed")
        )
    return False


def _print(result, pin, folder, verified):
    s = result["summary"]
    print(f"{'Verified' if verified else 'Created'} private report review · edition {result['generation']}")
    print(
        f"Linked spans {s['linked_spans']}/{s['spans']} · Checks {s['checks']} · "
        f"Unlinked {s['unlinked']} · Rejected {s['rejected']}"
    )
    print(f"Proposed {s['proposed']} · Unconfirmed changes {s['preview']['changed']}")
    print(
        f"Monitored {s['accepted']} · State changes {s['monitored']['changed']} · "
        f"Value only {s['monitored']['value_only']} · Pending review {s['monitored']['attention']}"
    )
    print(f"Paragraphs to revisit {s['review_paragraphs']} · Reopened checks {s['reopened']}")
    if "imports" in result:
        print(
            "Table mappings · "
            + " · ".join(
                k + " " + ("confirmed" if m["mapping"]["confirmed"] else "automatic")
                for k, m in sorted(result["imports"].items())
            )
        )
        print("Next actions · " + " · ".join(f"{k} {n}" for k, n in sorted(s["actions"].items())))
    for row in sorted(
        [r for r in result["checks"] if r["attention"]], key=lambda r: (r["status"] != "accepted", not r["changed"])
    )[:10]:
        detail = " · ".join(x for x in (row["event"], row["issue"]) if x)
        print(
            f"  L{row['span']['line']}  {row['id']}  {row['status']}  {detail}  {(row['rule'] or {}).get('column', '')}"
        )
    if "revision" in result:
        print(
            f"Individual decisions needed {s['revision']['pending']} · Detached monitored checks {s['revision']['removed_monitored']}"
        )
        print("Revision · " + " · ".join(f"{k} {n}" for k, n in sorted(result["revision"]["summary"].items())))
    if "statements" in result:
        semantics = s["semantic"]
        if "symbol_links" in s:
            markers = s["symbol_links"]
            print(
                f"Gene markers in linked.md {markers['marked']} · Individual field checks pending {markers['pending']}"
            )
        if "verification" in s:
            print("Verification · " + " · ".join(f"{k} {n}" for k, n in sorted(s["verification"].items())))
        if "proposals" in s:
            print(f"Rechecked edit proposals {s['proposals']} · Inspect in review.html before selecting with --apply")
        if "recheck" in s:
            print("Recheck · " + " · ".join(f"{k} {n}" for k, n in sorted(s["recheck"].items())))
        print(
            f"Statements eligible {semantics['admissible']}/{semantics['statements']} · "
            f"Unverified fragments {semantics['unverified_fragments']} · Monitored statement changes {semantics['changed']}"
        )
        flagged = [claim for claim in result["statements"] if claim["issues"] or claim["changed"]]
        for claim in flagged[:10]:
            print(
                f"  L{claim['line']}  {claim['id']}  {claim['state']}  {', '.join(claim['issues']) or claim['event']}"
            )
    if result["carried"]:
        print("Retained without refresh", ", ".join(result["carried"]))
    coverage = result["coverage"]
    if coverage["references"]:
        print(
            f"Citation mentions {len(coverage['references'])} · Distinct identifiers {coverage['distinct_references']} · "
            f"With leads {coverage['citations_with_leads']}"
        )
    hits = result["advisories"]
    print(f"Separate Radar leads {len(hits['findings']) + hits['omitted']} · absence does not establish stability")
    print(f"Open {folder / 'review.html'} locally. Keep the whole directory private.")
    print("Review SHA-256", pin)


def _client_config(args):
    # Keep the venv launcher path intact. Resolving its symlink may select a different installation.
    command = str(Path(sys.executable).absolute())
    options = [
        "-I",
        "-m",
        "biomount",
        "report",
        "review",
        "--serve",
        str(args.serve.absolute()),
        "--expect",
        args.expect,
    ]
    if args.share_excerpts:
        options.append("--share-excerpts")
    if args.allow_drafts:
        options.append("--allow-drafts")
    server = {"command": command, "args": options}
    if args.client_config == "codex":
        cmd = json.dumps(command, ensure_ascii=False)
        argv = json.dumps(options, ensure_ascii=False)
        return f"[mcp_servers.biomount_review]\ncommand = {cmd}\nargs = {argv}"
    if args.client_config == "biomni":
        config = {"mcp_servers": {"biomount_review": {"command": [command, *options]}}}
    elif args.client_config == "langchain":
        config = {"biomount_review": dict(server, transport="stdio")}
    else:
        config = {"mcpServers": {"biomount_review": server}}
    return json.dumps(config, ensure_ascii=False, indent=2)


def _preview_command(parser, args):
    if (
        args.files
        and args.verify_preview
        or args.assembly
        or args.link_symbols
        or args.fail_on not in (None, "mapping")
    ):
        parser.error("preview takes report tables or --verify-preview DIR. Apply --link-symbols at import")
    if args.verify_preview:
        if args.out or args.baseline or not args.expect:
            parser.error("--verify-preview requires --expect PIN and writes no output")
        folder, pin = args.verify_preview, args.expect
        view = verify_preview(folder, expect=pin)
    else:
        if len(args.files) < 2 or args.expect:
            parser.error("--preview requires a report and at least one table")
        folder = args.out or Path("biomount-preview")
        view, pin = preview(args.files[0], args.files[1:], out=folder, baseline=args.baseline)
    if args.json:
        print(json.dumps(dict(preview_sha256=pin, **view), ensure_ascii=False, allow_nan=False))
    else:
        print("Verified table preview" if args.verify_preview else "Table preview", folder / "preview.html")
        for slot, s in view["sources"].items():
            print(
                f"{slot} · {s['status']} · {(s['selection'] or {}).get('table', '—')} · "
                + (", ".join(s["reasons"]) or "unique mapping")
            )
        print("Preview pin", pin)
        print("Keep this pin separately. Use --import DIR --expect PIN and --mapping FILE for reviewed choices.")
    pending = any(s["status"] != "ready" for s in view["sources"].values())
    return int(args.fail_on == "mapping" and pending)


def command(argv):
    parser = argparse.ArgumentParser(
        prog="bm review",
        description=__doc__,
        allow_abbrev=False,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""Examples
  bm review paper.md article.xml --preview --out prep
  bm review --import prep --expect SHA256 --mapping selected.json --link-symbols --out draft
  bm review paper.md results.tsv --auto-map --out mapped
  bm review paper.md results.tsv --baseline earlier.tsv --out first
  bm review --update first --decisions reviewed.json --out approved
  bm review --update approved next.tsv --out next
  bm review --update approved --replace s1=next.tsv --out partial
  bm review --update approved --expect SHA256 --revise new.md --out edited
  bm review --update approved --expect SHA256 --apply S0002 --out corrected
  bm review --verify approved --expect SHA256 --attach answers.json
  bm review --verify next --expect SHA256
  bm review --serve next --expect SHA256

The output contains private report and evidence bytes. Keep the pin separately.
Exit 1 means a requested check fired. Invalid input or replay returns 2.""",
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--preview", action="store_true", help="inspect CSV, TSV, XLSX or JATS XML tables offline")
    mode.add_argument("--verify-preview", type=Path, metavar="DIR", help="replay a preview against --expect")
    mode.add_argument(
        "--import", dest="prepared", type=Path, metavar="DIR", help="build a review from a pinned preview"
    )
    mode.add_argument("--auto-map", action="store_true", help="import only unambiguous table mappings directly")
    parser.add_argument("--mapping", type=Path, metavar="JSON", help="explicit choices for --import")
    mode.add_argument("--demo", action="store_true", help="run a synthetic, offline example")
    mode.add_argument(
        "--update",
        type=Path,
        metavar="DIR",
        nargs="?",
        const=Path(_DEFAULT),
        help="read a prior review and apply decisions or new files in original order",
    )
    mode.add_argument("--verify", type=Path, metavar="DIR", help="replay a review against --expect")
    parser.add_argument(
        "--attach",
        type=Path,
        metavar="ANSWERS.json",
        help="with --verify, return private JSON traces for matching pinned verdicts",
    )
    parser.add_argument(
        "--apply",
        action="append",
        metavar="S0001",
        help="select a rechecked edit for a fresh, unapproved revision (repeatable)",
    )
    mode.add_argument("--serve", type=Path, metavar="DIR", help="serve a single verified review on MCP stdio")
    parser.add_argument(
        "--client-config",
        choices=("mcp", "biomni", "langchain", "codex"),
        help="print client settings for this installed server instead of starting stdio",
    )
    parser.add_argument(
        "--share-excerpts", action="store_true", help="allow this client to see report text and measurements"
    )
    parser.add_argument("--allow-drafts", action="store_true", help="allow new draft queries against pinned evidence")
    parser.add_argument(
        "--link-symbols",
        action="store_true",
        help="mark unique exact leading gene names in a separate copy for individual review",
    )
    parser.add_argument("files", nargs="*", type=Path, help="report.md followed by evidence (only evidence on update)")
    parser.add_argument("--baseline", action="append", type=Path, default=[], help="earlier file per source, in order")
    parser.add_argument("--assembly", choices=report_sources.ASSEMBLIES, help="filter rows and disambiguate VCF sites")
    parser.add_argument(
        "--replace",
        metavar="SLOT=PATH",
        action="append",
        default=[],
        help="update selected sources by handle and retain unrefreshed sources",
    )
    parser.add_argument(
        "--revise", type=Path, metavar="FILE", help="align a new manuscript with a pinned prior review"
    )
    parser.add_argument("--parent", type=Path, metavar="DIR", help="recompute revision links with the prior review")
    parser.add_argument("--decisions", type=Path, help="apply the JSON exported from the previous HTML review")
    parser.add_argument("--confirm-all", action="store_true", help="accept eligible proposals from --expect PIN")
    parser.add_argument("--expect", metavar="SHA256", help="independent pin for the previous review.lock")
    parser.add_argument("--out", type=Path, help="new private directory (default biomount-review, DIR-next on update)")
    parser.add_argument("--json", action="store_true", help="print the full private result including the pin")
    parser.add_argument(
        "--fail-on",
        choices=("change", "attention", "incomplete", "semantic", "revision", "answers", "mapping"),
        help="gate on changes, review, missing evidence, eligibility, revisions, answers or pending mappings",
    )
    args = parser.parse_intermixed_args(argv)
    if args.mapping and not args.prepared:
        parser.error("--mapping requires --import DIR and --expect PIN")
    if args.fail_on == "mapping" and not (args.preview or args.verify_preview):
        parser.error("--fail-on mapping requires --preview or --verify-preview")
    if args.link_symbols and (args.update or args.serve or args.demo or args.verify):
        parser.error("--link-symbols applies to new reviews only")
    if args.attach and not args.verify:
        parser.error("--attach requires --verify DIR and --expect PIN")
    if args.fail_on == "answers" and not args.attach:
        parser.error("--fail-on answers requires --attach ANSWERS.json")
    if args.apply and not args.update:
        parser.error("--apply requires --update DIR and --expect PIN")
    if args.serve:
        from . import open_review, server

        if (
            not args.expect
            or args.files
            or any(
                (
                    args.out,
                    args.json,
                    args.confirm_all,
                    args.decisions,
                    args.revise,
                    args.parent,
                    args.replace,
                    args.assembly,
                    args.baseline,
                    args.fail_on,
                )
            )
        ):
            parser.error("--serve DIR requires --expect PIN and accepts only client options")
        with policy.mount("offline"):
            agent = open_review(
                args.serve, expect=args.expect, share_excerpts=args.share_excerpts, allow_drafts=args.allow_drafts
            )
            if args.client_config:
                print(_client_config(args))
            else:
                server.serve_stdio(snapshot=agent)
        return 0
    if args.share_excerpts or args.allow_drafts or args.client_config:
        parser.error("client settings require --serve")
    if (args.update or args.demo or args.verify) and (args.assembly or args.baseline):
        parser.error("--assembly and --baseline apply to a new report only")
    if args.parent and not args.verify:
        parser.error("--parent requires --verify")
    if not args.update and (args.confirm_all or args.decisions or args.replace or args.revise):
        parser.error("apply author decisions with --update DIR")
    if args.preview or args.verify_preview:
        return _preview_command(parser, args)
    if args.prepared and (not args.expect or args.files or args.baseline or args.assembly):
        parser.error("--import requires --expect PIN and uses only the preview's pinned inputs")
    if not (args.verify or args.update or args.prepared) and args.expect:
        parser.error("--expect needs --verify or --update")
    if (args.verify or args.demo) and args.files:
        parser.error("unexpected positional inputs")
    folder = args.out or (args.update.with_name(args.update.name + "-next") if args.update else Path(_DEFAULT))
    if args.prepared:
        choices = predicate_core._decode(evidence_session._bytes(args.mapping)) if args.mapping else None
        if args.mapping and not isinstance(choices, dict):
            parser.error("expected a JSON object of mapping choices")
        result, pin = import_review(
            args.prepared, expect=args.expect, out=folder, mapping=choices, link_symbols=args.link_symbols
        )
    elif args.verify:
        if args.out or not args.expect:
            parser.error("--verify needs --expect and writes no output")
        folder, pin = args.verify, args.expect
        result = verify(folder, expect=pin, parent=args.parent)
    elif args.demo:
        result, pin = _demo(folder)
    elif args.update:
        replacements = {}
        for mapping in args.replace:
            slot, _, path = mapping.partition("=")
            if not slot or not path or slot in replacements:
                parser.error("provide one --replace SLOT=PATH per updated source")
            replacements[slot] = Path(path)
        changes = None
        if args.decisions:
            changes = predicate_core._decode(evidence_session._bytes(args.decisions))
            if not isinstance(changes, dict):
                parser.error("expected a JSON object of review decisions")
        result, pin = update(
            args.update,
            args.files,
            out=folder,
            expect=args.expect,
            decisions=changes,
            confirm_all=args.confirm_all,
            replacements=replacements,
            revise=args.revise,
            apply=args.apply,
        )
    else:
        if not args.files:
            parser.error("provide a report, --demo, --update or --verify")
        result, pin = create(
            args.files[0],
            args.files[1:],
            out=folder,
            baseline=args.baseline,
            assembly=args.assembly,
            link_symbols=args.link_symbols,
            auto_map=args.auto_map,
        )
    if args.attach:
        from . import report_delivery

        payload = predicate_core._decode(evidence_session._bytes(args.attach))
        batch = report_delivery.batch(pin, result, {r["id"]: r for r in result["checks"]}, payload, excerpts=True)
        reply = dict(review_sha256=pin, scope=report_delivery.SCOPE, redacted=False, **batch)
        print(json.dumps(reply, ensure_ascii=False, allow_nan=False))
        if args.fail_on == "answers":
            return int(report_delivery.needs_review(batch))
    elif args.json:
        print(json.dumps(dict(review_sha256=pin, **result), ensure_ascii=False, allow_nan=False))
    else:
        _print(result, pin, folder, bool(args.verify))
    return int(_gated(result["summary"], args.fail_on))
