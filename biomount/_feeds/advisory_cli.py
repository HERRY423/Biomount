"""Create public candidates on the producer. Verify, import and match them on the recipient."""

import argparse
import json
from pathlib import Path
import sqlite3
import sys
import tempfile
import zlib

from .config import msg
from . import advisory, advisory_store as store, attest, execution, impact, policy, review
from .advisory_audit import Index
from .projects import Project, json_bytes
from .recheck import _atomic, _safe_output
from .snapshots import Snapshot, freeze


def _write(out, result, *, draft_stream=None):
    """Never write local findings to the public resource tree or a frozen evidence directory."""
    dest = out.resolve()
    _safe_output(dest)
    if dest.exists() or out.is_symlink() or store._root() in (dest, *dest.parents):
        raise ValueError("choose a new private output directory outside the public feed store")
    dest.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    fields = [
        "state",
        "reason",
        "advisory_id",
        "field",
        "stratum",
        "record",
        "pointer",
        "keys",
        "versions",
        "local_release",
        "before",
        "after",
        "severity",
        "claims",
        "steps",
        "outputs",
        "clinvar_changes",
    ]
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        staged = Path(tmp) / "review"
        staged.mkdir(mode=0o700)
        _atomic(staged / "audit.json", json_bytes(result))
        reports = result.get("reports", [result])
        lines = [
            msg("# Local evidence audit"),
            "",
            msg("Keep this directory in controlled storage. It contains research dependencies."),
            "",
            msg("Matches agree on identity, scope, prior release and prior value. Review leads need more "
                "evidence. Uncovered fields may have changed."),
            msg("Install the corresponding releases locally and run `impact sync` or `recheck` before deciding "
                "what to rerun."),
            "",
            msg("Public feed `") + result["feed_id"] + "`",
            "",
            msg("| Local baseline | Matches | Review leads | Uncovered fields | Out of scope | Unresolved "
                "dependencies | Claims | Steps | Outputs |"),
            "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
        ]
        if "demo" in result:
            lines[2:2] = [msg("**Historical demo only. The publisher has not signed this example. Keep it "
                              "separate from real projects.**"), ""]
        rows = []
        for report in reports:
            if report.get("error"):
                lines.append(msg("| Subscription verification failed | — | — | — | — | — | — | — | — |"))
                continue
            stats = report["summary"]
            lines.append(
                "| "
                + review._md(report["baseline"][:16])
                + " | "
                + " | ".join(
                    str(stats[k])
                    for k in (
                        "matches",
                        "review",
                        "uncovered",
                        "unassessed_records",
                        "unresolved_dependencies",
                        "claims",
                        "steps",
                        "outputs",
                    )
                )
                + " |"
            )
            rows.extend({"baseline": report["baseline"], **f} for f in report["findings"])
        if "demo" in result or "normalization" in result or "observatory" in result:
            _atomic(staged / "SUMMARY.txt", (_brief(result) + "\n").encode())
        selected = [r for r in rows if r["claims"] or r["steps"]]
        if selected:
            lines += [
                "",
                msg("## Related research dependencies (first 30 rows)"),
                "",
                msg("| Status | Evidence | Previous value | New value | Local claims | Steps | Outputs |"),
                "|---|---|---|---|---|---|---|",
            ]
            for row in selected[:30]:
                lines.append(
                    "| "
                    + " | ".join(
                        review._md(row.get(k))
                        for k in ("state", "field", "before", "after", "claims", "steps", "outputs")
                    )
                    + " |"
                )
        lines.extend(["", msg("See `findings.tsv` for claims, steps and outputs and `audit.json` for the full "
                              "audit."), ""])
        if draft_stream:
            from .contribution import draft
            proposal = draft(draft_stream, result)
            _atomic(staged / "draft.json", json_bytes(proposal))
            lines += [msg("## Public records for manual review"), "",
                      msg("`draft.json` lists {} candidates. Nothing was sent. Even public matches can reveal "
                          "research interests. Review the evidence and disclosure scope before sharing.", len(proposal['entries'])), ""]
        _atomic(staged / "findings.tsv", review._tsv(["baseline", *fields], rows))
        _atomic(staged / "README.md", "\n".join(lines).encode())
        staged.rename(dest)


def _all(index, labels=False):
    root = impact._root()
    reports = []
    for path in sorted(root.iterdir()) if root.exists() else ():
        if not path.name.startswith(".") and (path / "registration.json").is_file():
            name = path.name if labels else execution.digest(path.name)
            try:
                report = index.subscription(path.name, labels=labels)
            except (ValueError, OSError, KeyError, TypeError, AttributeError):
                report = {"error": "subscription verification failed"}
            reports.append({"tracker": name, **report})
    data = {
        "format": "biomount.advisory-batch.v1",
        "feed_id": index.feed["feed_id"],
        "reports": reports,
        "failed": sum("error" in r for r in reports),
    }
    return {**data, "audit_id": execution.digest(data)}


def _summary(result):
    if "reports" in result:
        return {
            **{k: result[k] for k in ("audit_id", "feed_id", "failed")},
            "subscriptions": len(result["reports"]),
            "matches": sum(r["summary"]["matches"] for r in result["reports"] if "summary" in r),
        }
    return {k: result[k] for k in ("audit_id", "feed_id", "summary", "demo", "normalization",
                                   "observatory", "vcf_annotations", "literature_notices", "clinvar_changes") if k in result}


def _brief(result):
    """Never echo a private filename, row, variant, revision or annotation to the terminal."""
    lines = [msg("Biomount | Offline evidence check")]
    if "demo" in result:
        lines += [msg(result["demo"]["notice"]), result["demo"]["source"] + " | " + msg(result["demo"]["trust"]),
                  msg(result["demo"]["coverage"])]
        for item in result["findings"]:
            lines.append(f"{' -> '.join(item['versions'])}  {item['field']}  {item['before']} -> {item['after']}")
    if "observatory" in result:
        info = result["observatory"]
        events = msg("current literature notices") if info["current_events"] else msg("literature changes only")
        lines.append(f"Observatory | {info['scope']} | {info['observed']} | {events}")
        if "since" in info:
            lines.append(msg("Verified history since {} | {} observations", info["since"], len(info["release_ids"])))
    if result.get("clinvar_changes"):
        lines.append(msg("ClinVar projected differences (groups may overlap)") + " | " + " | ".join(
            f"{k} {n}" for k, n in sorted(result["clinvar_changes"].items())))
        if "version_only" in result["clinvar_changes"]:
            lines.append(msg("version_only means only the revision differs in the compared fields. Review the original record."))
    if result.get("literature_notices"):
        lines.append(msg("Distinct notices") + " | " + " | ".join(
            f"{k} {n}" for k, n in sorted(result["literature_notices"].items())))
    if result.get("vcf_annotations"):
        lines.append(msg("Annotations") + " | " + " | ".join(f"{k} {n}" for k, n in sorted(result["vcf_annotations"].items())))
    if result.get("input_kind") in ("vcf", "manuscript") or "observatory" in result:
        lines.append(msg("Identifier leads require review. They do not establish a change to your study."))
    if result.get("input_kind") in ("manuscript", "snapshot") and result.get("dependencies_sha256"):
        lines.append(msg("Linked for review | {} claims | {} outputs", result["summary"]["claims"], result["summary"]["outputs"]))
    if "normalization" in result:
        info = result["normalization"]
        if result.get("input_kind") == "snapshot":
            lines.append(msg("{} | {} frozen variants | {} normalized locally | {} ClinVar links",
                             info["assembly"], info["records"], info["normalized"], info["clinvar_links"]))
        else:
            lines.append(msg("{} | {} VCF rows | {} annotated | {} normalized locally | {} ClinVar links",
                             info["assembly"] or msg("Assembly unconfirmed"), info["records"],
                             info["provided_identifiers"], info["normalized"], info["clinvar_links"]))
        if info.get("mode") == "observatory":
            lines.append(msg("{} literal leads | {} no_delta_match (ref_unverified_genomewide)",
                             info["literal_links"], info["no_delta_match"]))
            if not info["assembly"]:
                lines.append(msg("No trusted assembly declaration. Supply --assembly GRCh37 or GRCh38 for coordinates."))
        elif info["clinvar_index_missing"] or info["clinvar_unmapped"]:
            lines.append(msg("ClinVar lookup gaps | {} without local index | {} without a local mapping",
                             info["clinvar_index_missing"], info["clinvar_unmapped"]))
        if info["multiallelic_records"]:
            lines.append(msg("{} ALT entries | {} multiallelic rows | {} partially assessed rows",
                             info["alleles"], info["multiallelic_records"], info["partial_records"]))
        if info["failures"]:
            lines.append(msg("Unresolved alleles or malformed rows") + " | " + " | ".join(
                f"{k} {n}" for k, n in sorted(info["failures"].items())))
    reports = result.get("reports", [result])
    if "failed" in result:
        lines.append(msg("Subscriptions checked: {} | verification failures: {}", len(reports), result["failed"]))
    totals = {k: sum(r["summary"][k] for r in reports if "summary" in r)
              for k in ("matches", "review", "uncovered", "unassessed_records", "unresolved_dependencies")}
    lines.extend([msg("{} matches | {} review leads | {} uncovered | {} unassessed records | "
                      "{} unresolved dependencies", *totals.values()),
                  msg("Coverage gaps are not evidence of no change."), msg("Feed ID: {}", result["feed_id"])])
    return "\n".join(lines)


def _run_audit(args):
    from . import watch_demo
    if args.demo:
        return watch_demo.run()
    if args.observatory:
        from . import feed_sync, observatory
        root = feed_sync.installed(args.observatory)
        prior = args.prior or []
        if root != args.observatory:
            if not args.trusted_root or args.prior:
                raise ValueError("installed feeds require --trusted-root and use their own verified history")
            if args.expect and root.name != args.expect:
                raise ValueError("unexpected release ID for installed feed")
            if args.since:
                history = feed_sync.history(args.observatory)
                if history[-1] != root:
                    raise ValueError("installed feed changed during selection")
                prior = [(path, path.name) for path in history[:-1]]
        with observatory.watch_index(
            root, expect=args.expect, require_full=not args.allow_sample, since=args.since, prior=prior,
            trusted_root=args.trusted_root, sigstore_bundle=args.sigstore_bundle,
            signature=args.signature, identity=args.identity, allowed_signers=args.allowed_signers,
            max_age_days=args.max_age_days,
        ) as observations:
            if root != args.observatory and root.name != observations.info["release_id"]:
                raise ValueError("installed release ID mismatch")
            index = Index({"feed_id": observations.info["release_id"]}, observations=observations)
            return _audit_input(args, index)
    if args.stream is None:
        streams = store.catalog()["streams"]
        if not streams:
            raise ValueError(msg("no installed feed. Install a trusted feed with bm data advisory install, "
                                 "or run bm watch --demo --text without private input"))
        if len(streams) != 1:
            raise ValueError(msg("multiple installed feeds. Choose --stream NAME using bm data advisory list"))
        args.stream = next(iter(streams))
    entry = store.resolve(args.stream, args.revision if args.revision is not None else "latest")
    trust = entry.get("trust") or {}
    sigstore = trust.get("sigstore") if isinstance(trust, dict) else None
    signed = isinstance(sigstore, dict) and all(
        advisory.SHA.fullmatch(str(sigstore.get(k))) for k in ("bundle_sha256", "trusted_root_sha256")
    )
    if not isinstance(trust, dict) or not (
        trust.get("pinned") is True or advisory.SHA.fullmatch(str(trust.get("receipt_sha256"))) or signed
    ):
        raise ValueError("missing verified installation record. Reinstall a trusted feed")
    feed = store.load(args.stream, entry["feed_id"], args.expect)
    if feed["feed_id"] == watch_demo.FEED:
        raise ValueError("the bundled watch exercise cannot be used to audit local inputs")
    return _audit_input(args, Index(feed))


def _watch_rules(path, snapshot):
    from . import claim_dsl, claim_v3, claims
    try:
        with path.open("rb") as stream:
            raw = stream.read(claim_v3.MAX_BYTES + 1)
        if len(raw) > claim_v3.MAX_BYTES:
            raise ValueError("oversized rules")
        if path.suffix == ".claim":
            return claim_dsl.compile_rules(raw.decode("utf-8-sig"), snapshot.root)
        return claims.read_rules(raw)
    except (OSError, ValueError, RecursionError, TypeError, KeyError) as exc:
        # Compiler diagnostics can contain local names, paths or identifiers.
        raise ValueError("cannot read or validate local claim rules") from exc


def _audit_input(args, index):
    if args.show_local_labels and not args.out:
        raise ValueError("--show-local-labels requires --out for private local files")
    if args.manuscript or args.vcf:
        if args.dependencies or args.read_set:
            raise ValueError("workflow dependencies require a frozen study")
        if args.manuscript:
            from . import watch_lock
            bindings = watch_lock.load(args.claims, args.expect_lock) if args.claims else None
            try:
                return index.mentions(args.manuscript, labels=args.show_local_labels, bindings=bindings)
            except (OSError, UnicodeError, EOFError, zlib.error) as exc:
                raise ValueError("cannot read local manuscript") from exc
        try:
            if index.observations is not None and not args.local_reference:
                from .watch_vcf import DeltaAlleles
                resolver = DeltaAlleles(args.assembly, index.observations)
                return index.mentions(args.vcf, vcf=True, labels=args.show_local_labels, resolver=resolver)
            if args.assembly:
                from . import local
                from .watch_vcf import LocalAlleles
                with local.pin_releases({}), LocalAlleles(args.assembly, index.sources) as resolver:
                    return index.mentions(args.vcf, vcf=True, labels=args.show_local_labels, resolver=resolver)
            return index.mentions(args.vcf, vcf=True, labels=args.show_local_labels)
        except (OSError, UnicodeError, EOFError, zlib.error, sqlite3.Error) as exc:
            raise ValueError("could not read local VCF or reference data") from exc
    if (args.name or args.all) and (args.dependencies or args.read_set):
        raise ValueError("registered subscriptions already bind their own dependencies and read sets")
    if args.name:
        return index.subscription(args.name, labels=args.show_local_labels)
    if args.all:
        return _all(index, args.show_local_labels)
    with tempfile.TemporaryDirectory() as tmp:
        graph = json.loads(args.dependencies.read_bytes()) if args.dependencies else None
        path = args.snapshot
        if args.project:
            path = freeze(Path(tmp), project=Project.load(args.project), allow_local_miss=True)["directory"]
        snapshot = Snapshot(path)
        rules = _watch_rules(args.rules, snapshot) if getattr(args, "rules", None) else None
        return index.scan(snapshot, graph, args.read_set, labels=args.show_local_labels, rules=rules)


def _bad_request(message):
    raise ValueError(message)


def _execute_audit(args, *, invalid=_bad_request):
    """Validate, check offline and write the same artifacts for Python and the CLI."""
    if args.path:
        path = args.path
        if path.is_dir():
            args.snapshot = path
        elif path.name.lower().endswith((".vcf", ".vcf.gz")):
            args.vcf = path
        elif path.name.lower().endswith((".md", ".markdown", ".txt", ".bib", ".bib.gz")):
            args.manuscript = path
        elif path.suffix.lower() == ".json":
            args.project = path
        else:
            invalid("expected a snapshot, project JSON, VCF or manuscript")
    if args.observatory:
        if args.demo or args.stream is not None or args.revision is not None or args.draft:
            invalid("--observatory excludes --demo, --stream, --revision and --draft")
    elif args.allow_sample or args.prior or args.since is not None or any(x is not None for x in (args.signature, args.identity, args.allowed_signers,
                                                         args.max_age_days, args.trusted_root, args.sigstore_bundle)):
        invalid("observatory verification options require --observatory")
    if args.claims and not args.manuscript:
        invalid("--claims requires a manuscript")
    if getattr(args, "rules", None) and not (args.snapshot or args.project):
        invalid("--rules requires a snapshot or project")
    if args.expect_lock is not None and not args.claims:
        invalid("--expect-lock requires --claims")
    if args.assembly and not args.vcf:
        invalid("--assembly requires a VCF")
    if args.local_reference and not (args.observatory and args.assembly):
        invalid("--local-reference requires --observatory and --assembly")
    if args.demo and (args.stream is not None or args.revision is not None or args.expect is not None
                      or args.dependencies or args.read_set or args.show_local_labels or args.draft):
        invalid("--demo uses only the bundled public exercise")
    if args.draft and not args.out:
        invalid("--draft requires --out")
    if args.html and args.all:
        invalid("--html requires a single audit")
    with policy.mount("offline"):
        result = _run_audit(args)
        if args.out:
            _write(args.out, result, draft_stream=args.stream if args.draft else None)
        if args.html:
            from .report_browser import watch_page
            with tempfile.TemporaryDirectory() as tmp:
                folder = Path(tmp) / "audit"
                folder.mkdir(mode=0o700)
                _atomic(folder / "audit.json", json_bytes(result))
                watch_page(folder, args.html, result["audit_id"])
    return result


def audit(argv):
    p = argparse.ArgumentParser(
        prog="bm watch",
        allow_abbrev=False,
        usage="%(prog)s (--demo | FILE | --snapshot DIR | --project FILE | --name NAME | --all) [OPTIONS]",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description="""Try the bundled historical example offline, without a feed or private data.

  bm watch --demo --text
  bm watch --demo --html review.html

For local files, install a trusted feed or supply a verified --observatory.
Terminal output is a short summary. Pipes and redirected files receive JSON.""",
    )
    from . import feed_signature
    p.add_argument("--stream", help="installed stream, required when several are installed")
    auth = p.add_argument_group("local observatory delta")
    auth.add_argument("--observatory", type=Path, help="directory with a verified four-source Parquet delta")
    auth.add_argument("--since", metavar="YYYY-MM", help="include continuous weekly history up to 12 months")
    auth.add_argument("--prior", nargs=2, action="append", metavar=("DIR", "RELEASE_ID"),
                      help="independently pinned previous observation, repeat oldest first for --since")
    auth.add_argument("--allow-sample", action="store_true", help="allow a non-production subset")
    auth.add_argument("--signature", type=Path, help="detached OpenSSH observatory signature")
    auth.add_argument("--identity", help="independently trusted OpenSSH identity")
    auth.add_argument("--allowed-signers", type=Path, help="independently provisioned SSH trust file")
    auth.add_argument("--max-age-days", type=int, help="reject future or older observation dates")
    feed_signature.options(auth)
    p.add_argument("--revision", help="latest (default), ISO week or installed feed digest")
    p.add_argument("--expect", help="independent pin of the selected feed digest")
    target = p.add_mutually_exclusive_group(required=True)
    target.add_argument("path", nargs="?", type=Path, help="VCF, manuscript, project JSON or snapshot")
    target.add_argument("--demo", action="store_true", help="use only the bundled public historical exercise")
    target.add_argument("--name", help="registered impact subscription")
    target.add_argument("--all", action="store_true", help="all registered impact subscriptions")
    target.add_argument("--project", type=Path, help="freeze using current local data only")
    target.add_argument("--snapshot", type=Path)
    target.add_argument("--manuscript", type=Path, help="review stable identifiers in text, Markdown, BibTeX or gzipped BibTeX")
    target.add_argument("--vcf", type=Path, help="review stable IDs in VCF or VCF.gz")
    p.add_argument("--claims", type=Path, help="local manuscript lock made with bm claim lock")
    p.add_argument("--rules", type=Path, help="link local .claim or JSON rules for snapshot or project review")
    p.add_argument("--expect-lock", help="independent pin of the canonical manuscript lock ID")
    p.add_argument("--assembly", choices=["GRCh37", "GRCh38"],
                   help="declare the VCF assembly and check for conflicts with the header")
    p.add_argument("--local-reference", action="store_true",
                   help="use the local reference and ClinVar index instead of Observatory placements")
    output = p.add_mutually_exclusive_group()
    output.add_argument("--text", action="store_true", help="print a short summary even when redirected")
    output.add_argument("--json", action="store_true", help="print JSON even in a terminal")
    p.add_argument("--html", type=Path, help="write one offline review to a new private HTML file")
    p.add_argument("--dependencies", type=Path)
    p.add_argument("--read-set", type=Path)
    p.add_argument("--out", type=Path, help="write a private audit directory and summarize on stdout")
    p.add_argument("--show-local-labels", action="store_true", help="include private names in --out and any --html file")
    p.add_argument("--draft", action="store_true", help="prepare a local draft for human review in --out")
    p.add_argument("--fail-on", choices=["matches", "review", "incomplete", "any"],
                   help="exit with status 1 when the selected condition occurs")
    args = p.parse_args(argv[1:] if argv[:1] == ["advisories"] else argv)
    result = _execute_audit(args, invalid=p.error)
    if args.text or (not args.json and sys.stdout.isatty()):
        print(_brief(result))
        if args.html:
            print(msg("Open the HTML file you requested in a local browser."))
        if args.out:
            print(msg("Start with README.md in your private audit directory."))
    else:
        print(json.dumps(_summary(result) if args.out else result, indent=2))
    if result.get("failed"):
        return 2
    reports = result.get("reports", [result])
    if args.fail_on in ("incomplete", "any"):
        if any(f["reason"] == "coverage_gap" for report in reports for f in report["findings"]):
            return 1
        # A mixed-source feed may cover a VRS while the corresponding ClinVar
        # lookup is still unresolved. Preserve that gap in the exit status.
        if any(result.get("normalization", {}).get(k) for k in ("clinvar_unmapped", "clinvar_index_missing", "partial_records")):
            return 1
    incomplete = ("uncovered", "unassessed_records", "unresolved_dependencies")
    checks = {"incomplete": incomplete, "any": ("matches", "review", *incomplete)}.get(
        args.fail_on, (args.fail_on,)
    )
    return int(any(r["summary"].get(k) for r in reports for k in checks))


def command(argv):
    from . import clinvar_delta, feed_signature
    p = argparse.ArgumentParser(prog="biomount advisory", description=__doc__)
    sub = p.add_subparsers(dest="action", required=True)
    clinvar_delta.add_delta_parser(sub)
    build = sub.add_parser("build", allow_abbrev=False)
    build.add_argument("--baseline", type=Path, required=True)
    build.add_argument("--current", type=Path, required=True)
    build.add_argument("--stream", required=True)
    build.add_argument(
        "--source",
        action="append",
        choices=sorted(advisory.SOURCES),
        help="restrict to an upstream family, repeat for more than one",
    )
    build.add_argument("--observed", required=True, help="UTC observation date YYYY-MM-DD")
    build.add_argument(
        "--public", action="store_true", required=True, help="both inputs are public reference panels"
    )
    build.add_argument("--out", type=Path, required=True)
    check = sub.add_parser("verify", allow_abbrev=False)
    check.add_argument("directory", type=Path)
    check.add_argument("--expect")
    feed_signature.options(check)
    install = sub.add_parser("install", allow_abbrev=False)
    install.add_argument("directory", type=Path)
    install.add_argument("--stream", required=True)
    install.add_argument("--expect", help="trusted feed ID obtained independently")
    attest.verification_options(install)
    feed_signature.options(install)
    install.add_argument("--audit-all", type=Path, metavar="DIR", help="also scan local impact subscriptions")
    sub.add_parser("list")
    args = p.parse_args(argv)
    rc = 0
    with policy.mount("offline"):
        if args.action == "build":
            feed = advisory.build(
                Snapshot(args.baseline),
                Snapshot(args.current),
                args.stream,
                args.observed,
                public=args.public,
                sources=args.source,
            )
            result = store.publish(args.out, feed)
        elif args.action == "delta":
            result = clinvar_delta.run_delta(args)
        elif args.action == "verify":
            result = store.verify(args.directory, args.expect, sigstore_bundle=args.sigstore_bundle,
                                  trusted_root=args.trusted_root)
        elif args.action == "list":
            result = store.catalog()
        else:
            result = store.install(
                args.directory,
                args.stream,
                expected=args.expect,
                identity=args.identity,
                allowed_signers=args.allowed_signers,
                receipt=args.receipt,
                timestamp=args.timestamp,
                tsa_ca=args.tsa_ca,
                sigstore_bundle=args.sigstore_bundle,
                trusted_root=args.trusted_root,
            )
            if args.audit_all:
                batch = _all(Index(store.load(args.stream, result["feed_id"])))
                _write(args.audit_all, batch)
                result = {**result, "audit": _summary(batch)}
                rc = 2 if batch["failed"] else 0
    print(json.dumps(result, indent=2))
    return rc
