"""Create public candidates on the producer. Verify, import and match them on the recipient."""

import argparse
import json
from pathlib import Path
import tempfile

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
    ]
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        staged = Path(tmp) / "review"
        staged.mkdir(mode=0o700)
        _atomic(staged / "audit.json", json_bytes(result))
        reports = result.get("reports", [result])
        lines = [
            "# 本地证据公告审计",
            "",
            "本目录包含研究依赖，请保存在受限环境。",
            "",
            "匹配表示已核对标识、范围、旧版本和原值。待复核项缺少充分依据，未覆盖项不能推断为无变化。",
            "请在本地安装相应数据后运行 `impact sync` 或 `recheck`，再决定是否重算。",
            "",
            "公共公告包 `" + result["feed_id"] + "`",
            "",
            "| 本地基线 | 匹配 | 待复核 | 未覆盖字段 | 范围外记录 | 未解析依赖 | 相关结论 | 步骤 | 产物 |",
            "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
        ]
        rows = []
        for report in reports:
            if report.get("error"):
                lines.append("| 订阅验证失败 | — | — | — | — | — | — | — | — |")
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
        selected = [r for r in rows if r["claims"] or r["steps"]]
        if selected:
            lines += [
                "",
                "## 相关研究依赖（最多显示 30 行）",
                "",
                "| 状态 | 证据 | 公告旧值 | 公告新值 | 本地结论 | 步骤 | 产物 |",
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
        lines.extend(["", "`findings.tsv` 逐行列出相关结论、步骤与产物。`audit.json` 保存完整审计结果。", ""])
        if draft_stream:
            from .contribution import draft
            proposal = draft(draft_stream, result)
            _atomic(staged / "draft.json", json_bytes(proposal))
            lines += ["## 待人工核对的公开记录", "",
                      f"`draft.json` 列出 {len(proposal['entries'])} 条候选。没有发送任何内容。"
                      "命中哪些公开记录也可能暴露研究兴趣，分享前请复核证据和披露范围。", ""]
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
    return {k: result[k] for k in ("audit_id", "feed_id", "summary")}


def _run_audit(args):
    index = Index(store.load(args.stream, args.revision, args.expect))
    if args.show_local_labels and not args.out:
        raise ValueError("--show-local-labels requires --out for private local files")
    if args.manuscript or args.vcf:
        if args.dependencies or args.read_set:
            raise ValueError("workflow dependencies require a frozen study")
        return index.mentions(args.manuscript or args.vcf, vcf=bool(args.vcf), labels=args.show_local_labels)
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
        return index.scan(Snapshot(path), graph, args.read_set, labels=args.show_local_labels)


def audit(argv):
    p = argparse.ArgumentParser(
        prog="biomount audit advisories",
        allow_abbrev=False,
        description="Check private evidence against a verified local public stream offline.",
    )
    p.add_argument("--stream", required=True)
    p.add_argument("--revision", default="latest", help="latest, ISO week or installed feed digest")
    p.add_argument("--expect", help="independent pin of the selected feed digest")
    target = p.add_mutually_exclusive_group(required=True)
    target.add_argument("--name", help="registered impact subscription")
    target.add_argument("--all", action="store_true", help="all registered impact subscriptions")
    target.add_argument("--project", type=Path, help="freeze using current local data only")
    target.add_argument("--snapshot", type=Path)
    target.add_argument("--manuscript", type=Path, help="review explicit stable identifiers in Markdown")
    target.add_argument("--vcf", type=Path, help="review explicit stable identifiers in an annotated VCF")
    p.add_argument("--dependencies", type=Path)
    p.add_argument("--read-set", type=Path)
    p.add_argument("--out", type=Path)
    p.add_argument("--show-local-labels", action="store_true", help="include private names only in --out")
    p.add_argument("--draft", action="store_true", help="prepare a local draft for human review in --out")
    p.add_argument("--fail-on", choices=["matches", "review", "incomplete", "any"])
    path = Path(argv[0])
    if argv[0] == "advisories":
        argv = argv[1:]
    else:
        if path.is_dir():
            option = "--snapshot"
        elif path.name.lower().endswith((".vcf", ".vcf.gz")):
            option = "--vcf"
        elif path.name.lower().endswith((".md", ".markdown", ".txt")):
            option = "--manuscript"
        elif path.suffix.lower() == ".json":
            option = "--project"
        else:
            p.error("expected a snapshot, project JSON, annotated VCF or manuscript")
        argv = [option, *argv]
    args = p.parse_args(argv)
    if args.draft and not args.out:
        p.error("--draft requires --out")
    with policy.mount("offline"):
        result = _run_audit(args)
        if args.out:
            _write(args.out, result, draft_stream=args.stream if args.draft else None)
    print(json.dumps(_summary(result) if args.out else result, indent=2))
    if result.get("failed"):
        return 2
    incomplete = ("uncovered", "unassessed_records", "unresolved_dependencies")
    checks = {"incomplete": incomplete, "any": ("matches", "review", *incomplete)}.get(
        args.fail_on, (args.fail_on,)
    )
    return int(any(r["summary"].get(k) for r in result.get("reports", [result]) for k in checks))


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
