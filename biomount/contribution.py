"""Prepare local review questions. Only the verified public feed supplies exportable fields."""

from . import advisory, advisory_store
from .execution import digest


def draft(stream, result):
    """Select by local dependencies, then reconstruct each notice from the exact audited revision."""
    if digest({k: v for k, v in result.items() if k != "audit_id"}) != result["audit_id"]:
        raise ValueError("audit digest mismatch")
    feed_id = result["feed_id"]
    feed = advisory_store.load(stream, feed_id, expected=feed_id)
    notices = {n["id"]: n for n in feed["advisories"]}
    selected = set()
    for report in result.get("reports", [result]):
        if "error" in report:
            continue
        if report["feed_id"] != feed_id:
            raise ValueError("audit refers to a different feed")
        if report["input_kind"] != "snapshot":
            continue
        for finding in report["findings"]:
            if finding["state"] != "match" or finding["reason"] not in ("matched", "in_range"):
                continue
            if not (finding["claims"] or finding["steps"]):
                continue
            ident = finding["advisory_id"]
            if ident not in notices or notices[ident]["database_specific"]["field"] != finding["field"]:
                raise ValueError("audit finding does not match the public advisory")
            selected.add(ident)

    entries = []
    for ident in sorted(selected):
        notice = notices[ident]
        row = notice["database_specific"]
        entries.append(
            {
                "advisory_id": notice["id"],
                "notice_sha256": digest(notice),
                "source": advisory.source(row["field"]),
                **{k: row[k] for k in ("keys", "scope", "field", "versions", "before", "after")},
                "question": f"请核对 {'、'.join(row['keys'])} 的 {row['field']} 在所列两个版本间的变化是否符合原始记录。",
                "independent_public_sources": [],
                "discrepancy": None,
                "proposed_correction": None,
            }
        )
    return {
        "format": "biomount.contribution-draft.v1",
        "status": "needs_review" if entries else "no_eligible_matches",
        "privacy_warning": "仅供本地复核。公开标识的组合也可能暴露研究兴趣。请勿直接转发。",
        "review": [
            "核对原始版本、记录身份、字段定义和比较范围。数据更新本身不能证明错误或支持临床判断。",
            "如有独立反证，请记录可复核的公开出处，并由研究者确认差异及披露许可。未确认时请勿提交。",
        ],
        "feed_id": feed_id,
        "feed_uri": f"{advisory_store.PREFIX}{feed['stream']}/{feed_id}.json",
        "observed": feed["observed"],
        "entries": entries,
    }
