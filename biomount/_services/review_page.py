"""Static, escaped HTML with an optional offline decision editor. No requests or remote assets."""

import json
import re
from base64 import b64encode
from hashlib import sha256
from html import escape
from importlib import resources

from . import report_extract, report_sources, review_edits


def _e(value):
    return escape(str(value))


def _words(name):
    return _e(name.replace("_", " "))


def _count(number, noun):
    return f"{number} {noun}" + ("" if number == 1 else "s")


def _value(value):
    if isinstance(value, list):
        return _e(json.dumps(value, ensure_ascii=False))
    return _e(value)


def _rule(rule):
    if not rule:
        return "No rule linked"
    op = rule["op"]
    comparison = _e(op) + " " + _value(rule["value"])
    if op == "labels":
        builtin = rule["column"] == "ClinicalSignificance" and rule["value"] == report_extract.PATHOGENIC_GROUP
        comparison = "P/LP · open labels" if builtin else "Custom labels · see predicate"
    return (
        f'<span class="source">{_e(rule["source"])}</span> {_e(rule["key"])} '
        f"<b>{_e(rule['row'])}</b> &nbsp;·&nbsp; {_e(rule['column'])} {comparison}"
    )


def _side(obs, side):
    if not obs:
        return ""
    state = obs["state"]
    label = _words(obs["issue"]) if obs["issue"] else _value(obs["value"])
    line = " · L" + str(obs["line"]) if "line" in obs else ""
    if "origin" in obs:
        cell = obs["origin"]
        label += " <small>" + _e(cell["declaration"]["unit"]) + "</small>"
        line = f" · {_e(cell['table'])} · row {cell['row']} · cell {cell['column']}"
        if "cell" in cell:
            line = f" · {_e(cell['table'])}!{_e(cell['cell'])}"
        title = " / ".join(_e(s) for s in cell["header"])
        label += f"<span><bdi>{title}</bdi></span>"
        context = {**cell["context"], **cell["where"]}
        if "direction" in cell:
            label += "<span>Direction · " + _words(cell["direction"]) + "</span>"
        if context:
            label += (
                "<span>" + " · ".join(f"{_e(k)} = <bdi>{_e(v)}</bdi>" for k, v in sorted(context.items())) + "</span>"
            )
    return (
        f'<div class="observation {state}"><small>{side}{line}</small><strong>{label}</strong>'
        f"<span>{state}</span></div>"
    )


def _details(row, sources):
    parts = []
    if "table" in row["span"]:
        table = row["span"]["table"]
        parts.append(f"<p>Table header · L{table['header_line']} · SHA-256 <code>{table['header_sha256']}</code></p>")
    if row["suggestion"] and not row["rule"]:
        parts.append(
            "<h4>Unconfirmed extraction</h4><pre>"
            + _e(json.dumps(row["suggestion"], ensure_ascii=False, indent=2, sort_keys=True))
            + "</pre>"
        )
    for side in ("baseline", "current"):
        obs = row[side]
        if obs:
            desc = sources[row["rule"]["source"]][side]
            parts.append(
                f"<h4>{side.title()} · {_e(desc['name'])}</h4><pre>"
                + _e(json.dumps(obs, ensure_ascii=False, indent=2, sort_keys=True))
                + "</pre>"
            )
    if row["rule"]:
        parts.append(
            "<h4>Predicate</h4><pre>"
            + _e(json.dumps(row["rule"], ensure_ascii=False, indent=2, sort_keys=True))
            + "</pre>"
        )
    if "inspection" in row:
        parts.append(
            "<p>Read this row manually. No comparison or citation has been verified.</p><pre>"
            + _e(json.dumps(row["inspection"], ensure_ascii=False, indent=2, sort_keys=True))
            + "</pre>"
        )
    if row["candidates"]:
        parts.append("<p>Source matches · " + _e(", ".join(row["candidates"])) + "</p>")
    if row["decision_pin"]:
        parts.append(f"<p>Reviewed against <code>{_e(row['decision_pin'])}</code> · {_e(row['reason'])}</p>")
    parts.append("<p>Report excerpt SHA-256 <code>" + _e(row["span"]["sha256"]) + "</code></p>")
    return "<details><summary>Evidence &amp; rule</summary>" + "".join(parts) + "</details>"


def _guidance(row):
    issue = row["issue"]
    hints = {
        "identity_mismatch": "The stable identifiers disagree. Check the record before comparing values.",
        "invalid_identity": "Check the stable identifier fields in the original record.",
        "ambiguous_source": "Choose the intended study or cohort in Edit link or rule.",
        "ambiguous_row": "Several rows match this key. Supply a unique record or use a more specific identifier.",
        "ambiguous_value": "The record contains competing values. Resolve them in the source.",
        "assembly_required": "Specify the assembly in the text or with --assembly.",
        "assembly_mismatch": "Check the assembly and site coordinates before comparing releases.",
        "missing_column": "Choose the measured field in Edit link or rule, or supply the missing column.",
        "missing_row": "A matching record is absent in one edition. Check the study coverage.",
        "unspecified_condition": "Name the study condition in the manuscript, for example [condition=late].",
        "unspecified_contrast": "Specify both groups in the original comparison order.",
        "unspecified_method": "Specify the analysis method in the manuscript, for example [method=DESeq2].",
        "unspecified_timepoint": "Specify the time point in the manuscript, for example [timepoint=24h].",
        "incompatible_effect_unit": "Check the scale of log2FoldChange in the source. No conversion was applied.",
        "no_local_evidence": "Add local evidence files on the next update.",
        "check_context": "Read the original qualifier before defining a rule.",
        "malformed_table_row": "Check the number and order of the cells against the header.",
        "unclear_table_value": "Specify an exact value or an explicit comparison for this cell.",
        "ambiguous_table_header": "Choose a distinct column for each measurement.",
        "multiple_identifiers": "Choose the identifier and field that this check should track.",
    }
    if issue in hints:
        return hints[issue]
    if row["event"] == "not_refreshed":
        return "This source retains its last observation. No new comparison was made."
    if row["current"] and row["current"]["state"] == "undetermined" and not issue:
        return "This value falls outside the selected label policy."
    if row["value_changed"] and not row["changed"]:
        return "The value changed. The rule still gives the same result."
    return ""


def _highlight(text, statement):
    """Render disjoint spans, including any residual text. Never interpolate unescaped manuscript markup."""
    if statement is None:
        return _e(text)
    gaps = statement["unverified"]
    if statement["coverage"] == "unverified":
        return f'<mark class="gap">{_e(text)}</mark>'
    ranges = [(g["start"], g["end"], "gap", g["reason"]) for g in gaps]
    for p in statement["parts"]:
        if p["state"] in ("falsified", "conflicted"):
            ranges.append((p["start"], p["end"], "mismatch", p["issue"]))
    start, pieces = 0, []
    for a, b, style, reason in sorted(ranges):
        if a < start:
            continue
        pieces.append(_e(text[start:a]))
        pieces.append(f'<mark class="{style}" title="{_words(reason)}">{_e(text[a:b])}</mark>')
        start = b
    return "".join(pieces) + _e(text[start:])


def _expression(node):
    if isinstance(node, str):
        return _e(node)
    op, children = next(iter(node.items()))
    if op == "not":
        return "NOT " + _expression(children[0])
    parts = [_expression(child) for child in children]
    if len(parts) == 1:
        return parts[0]
    return "(" + (" AND " if op == "all" else " OR ").join(parts) + ")"


def _statement(statement, match, row):
    if not statement:
        return ""
    state, coverage = statement["state"], statement["coverage"]
    gate = "Eligible under local rules" if statement["admissible"] else "Withhold from citation"
    why = " · ".join(_words(issue) for issue in statement["issues"])
    description = "unverified" if coverage == "unverified" else coverage + " coverage"
    title = f"{statement['id']} · {state} · {description} · {gate}"
    if statement.get("next_action"):
        title += " · " + _words(statement["next_action"])
    if statement["changed"]:
        title += " · " + ("" if statement["monitored"] else "Preview · ") + _words(statement["event"])
    fields = []
    for piece in statement["parts"]:
        badges = [_e(piece["role"]), _e(piece["state"])]
        if "precision" in piece:
            badges.append("rounded half up" if piece["precision"] == "reported" else "absolute tolerance")
        if "observed" in piece and piece["observed"] is not None:
            if "field" in piece:
                badges.append(f"{_e(piece['field'])} {_e(piece['op'])} {_e(piece['threshold'])}")
            badges.append("observed " + _e(piece["observed"]))
        badges.extend(piece["check_ids"])
        fields.append(f"<li><bdi>{_e(piece['text'])}</bdi> · {' · '.join(badges)}</li>")
    for gap in statement["unverified"]:
        fields.append(f"<li>Unchecked · <bdi>{_e(gap['text'])}</bdi> · {_words(gap['reason'])}</li>")
    revision = ""
    if match:
        label = _words(match["status"])
        if "previous_id" in match:
            label += f" · previously {_e(match['previous_id'])} at L{_e(match['previous_line'])}"
            if match["previous_source"]:
                label += f" · {_e(match['previous_source'])}"
        if match["status"] == "ambiguous":
            label += " · candidates " + ", ".join(map(_e, match["candidates"]))
        if row.get("requires_review"):
            label += " · Review individually"
        revision = f'<p class="origin">Revision · {label}</p>'
    return (
        f'<details class="statement {state}"><summary>{title}</summary>'
        f"<div>Field logic · <code>{_expression(statement['logic'])}</code></div>"
        f"<ul>{''.join(fields)}</ul></details>" + (f'<div class="why">{why}</div>' if why else "") + revision
    )


def _overview(result):
    if "statements" not in result:
        return ""
    summary = result["summary"]["semantic"]
    states = summary["states"]
    markup = (
        '<section class="reading" aria-label="Statement review"><strong>Statement review</strong>'
        f"<span><b>{summary['admissible']} / {summary['statements']}</b> eligible under local rules</span>"
        f"<span><b>{summary['changed']}</b> monitored statement change{'s' if summary['changed'] != 1 else ''}</span>"
        f"<span><b>{states.get('falsified', 0)}</b> contradicted</span>"
        f"<span><b>{summary['unverified_fragments']}</b> unchecked fragments</span>"
        '<div>Expand a statement to inspect its logic. <mark class="gap">Unchecked text</mark> needs evidence. '
        '<mark class="mismatch">Contradicted parts</mark> may include alternatives or negated terms. '
        "A field result alone cannot establish a sentence.</div></section>"
    )
    revision = result.get("revision")
    if revision:
        counts = " · ".join(f"{n} {_words(k)}" for k, n in sorted(revision["summary"].items()) if n)
        removed = "".join(
            f"<li>{_e(r['id'])} · L{_e(r['line'])} · {_e(r['status'])} · <code>{_e(r['span_sha256'])}</code></li>"
            for r in revision["removed"]
        )
        markup += (
            f'<details class="catalog"><summary>Manuscript revision · {counts}</summary>'
            f"<p>Earlier review · <code>{_e(revision['parent_sha256'])}</code></p>"
            "<p>Only unique unchanged checks in the same context keep their decisions. "
            "Review changed or ambiguous links individually.</p>"
            + (f"<h4>Earlier checks without a unique successor</h4><ul>{removed}</ul>" if removed else "")
            + "</details>"
        )
    return markup + review_edits.summary(result)


def _layout(page, result):
    # Preserve the original template byte-for-byte for the first receipt format.
    if "statements" not in result:
        return page
    tabs = [
        ("unchecked", "Unchecked text"),
        ("contradicted", "Contradictions"),
        ("semantic-change", "Statement changes"),
    ]
    if "revision" in result:
        tabs.append(("revised", "Revision review"))
        tabs.extend(review_edits.filters(result["summary"].get("recheck", {})))
    if result.get("markers"):
        tabs.append(("marked", "Gene markers"))
    proposals = result["summary"].get("proposals", 0)
    if proposals:
        tabs.append(("edits", "Suggested edits"))
        page = review_edits.layout(page, proposals)
    controls = "".join(f'<button data-filter="{key}" aria-pressed="false">{label}</button>' for key, label in tabs)
    style = """
.reading{display:flex;gap:6px 22px;flex-wrap:wrap;font-size:14px;padding:16px 0;border-bottom:1px solid var(--line)}
.reading div{width:100%;font-size:13px;color:var(--dim)}
mark.gap{background:#fff0bd;color:#70430a;text-decoration:underline dotted;text-underline-offset:3px}
mark.mismatch{background:#ffddd2;color:#7b2919;text-decoration:underline;text-underline-offset:3px}
.statement{font-size:13px;border-radius:6px;padding:2px 10px;margin:12px 0 4px;background-color:#eff4f2}
.statement.falsified,.statement.conflicted{background:#fff1eb}.statement.supported{background:#ecf7f2}
.statement summary{color:inherit}.statement ul{margin:4px 0 9px;padding-left:20px}
.why,.origin{font-size:13px;margin:4px 0;color:#803a24}.origin{color:#385957;font-weight:600}
"""
    page = page.replace("Monitored changes</small>", "Field state changes</small>")
    return (
        page.replace("</style>", style + "</style>")
        .replace("@@queue@@", "@@semantic_overview@@\n@@queue@@")
        .replace("</nav>", controls + "</nav>")
    )


def _card(row, sources, statement=None, match=None, index=None):
    name, status, span = row["id"], row["status"], row["span"]
    table = span.get("table", {})
    cell = f" · {_e(table['heading'])} · table column {table['column']}" if "column" in table else ""
    tags = [status, "all"]
    if row["changed"]:
        tags.append("changed")
    elif row["value_changed"]:
        tags.append("value-only")
    if row["attention"]:
        tags.append("attention")
    if row["reopened"]:
        tags.append("reopened")
    if statement:
        if statement.get("recheck"):
            tags.append("recheck-" + statement["recheck"]["outcome"])
        if "linked_span_sha256" in statement:
            tags.append("marked")
        if statement.get("proposal") and row["id"] == statement["check_ids"][0]:
            tags.append("edits")
        if (
            statement["monitored"]
            and row["semantic_attention"]
            and row["disposition"] != "acknowledge"
            and "attention" not in tags
        ):
            tags.append("attention")
        if statement["unverified"]:
            tags.append("unchecked")
        if statement["state"] in ("falsified", "conflicted") or statement.get("verification") == "conflicted":
            tags.append("contradicted")
        if statement["changed"]:
            tags.append("semantic-change")
        if row.get("requires_review"):
            tags.append("revised")
    event = row["event"] or row["issue"] or status
    if row["issue"] and row["event"]:
        event += " · " + row["issue"]
    if statement:
        event = "Field · " + event
    old, new = row["baseline"], row["current"]
    hint = _guidance(row)
    guidance = f'<p class="hint">{_e(hint)}</p>' if hint else ""
    arrow = '<span class="arrow" aria-hidden="true">→</span>' if old else ""
    links = []
    for field, label in (("site_leads", "Site lead"), ("line_leads", "Lead on this line")):
        links.extend(f'<a href="#lead{n}">{label} {n}</a>' for n in row[field])
    advisory = f'<div class="hint">{" · ".join(links)}</div>' if links else ""
    options = ""
    if status == "accepted":
        options = '<option value="acknowledge">Reviewed · keep tracking</option>'
    elif row["confirmable"]:
        options = '<option value="accept">Accept rule</option>'
    edit = '<button class="edit" type="button">Edit link or rule</button>' if sources else ""
    review = (
        f'{edit}<label class="choose">Decision <select aria-label="Decision for {name}">'
        f'<option value="skip">No change</option>{options}<option value="defer">Defer</option>'
        f'<option value="reject">Reject rule</option></select></label><input aria-label="Reason for {name}" '
        'class="reason" placeholder="Review reason" type="text" maxlength="500" hidden>'
    )
    if status == "rejected":
        review = ""
    note = row["followup"]
    disposition = ""
    if note:
        state = {"defer": "Deferred", "acknowledge": "Reviewed", "open": "Open"}[note["choice"]]
        state = "Reopened" if row["reopened"] else state
        disposition = f'<p class="note"><b>{state}</b> · {_e(note["reason"])}</p>'
    return f"""<article id="{name}" data-tags="{" ".join(tags)}">
    <div class="left"><div class="meta"><a href="#{name}">{name}</a> <span>¶ {span["paragraph"]} · L{span["line"]} · col {span["column"]}{cell}</span>
    <span class="badge {status}">{status}</span></div>
    <blockquote dir="auto">{_highlight(span["text"], statement)}</blockquote>{_statement(statement, match, row)}{review_edits.detail(statement, row, index)}
    <div class="rule">{_rule(row["rule"])}</div>{disposition}{advisory}<div class="pending" hidden></div></div>
    <div class="right"><div class="event">{_words(event)}</div>
    <div class="values">{_side(old, "Earlier")}{arrow}{_side(new, "Current")}</div>{guidance}</div>
    <div class="bottom">{_details(row, sources)}<div class="decision">{review}</div></div></article>"""


def _advisories(scan):
    leads = "".join(
        f'<div class="lead" id="lead{i}"><b>{i} · {_e(r["source_slot"])} L{r["line"]} · '
        f"{_e(r['matched'])}</b> &nbsp; {_words(r['kind'])}<p>{_e(r['action'])}</p></div>"
        for i, r in enumerate(scan["findings"], 1)
    )
    count = len(scan["findings"]) + scan["omitted"]
    return (
        f'<details class="catalog"><summary>Radar · {count} separate lead{"s" if count != 1 else ""}</summary>'
        f"<p>Bundled public catalog · {_e(scan['release']['observed'])}. {_e(scan['scope'])}</p>"
        + leads
        + (f"<p>{scan['omitted']} additional leads omitted.</p>" if scan["omitted"] else "")
        + "</details>"
    )


def _coverage(result):
    coverage = result["coverage"]
    text = [
        (
            f"<p>Prose lines scanned · {coverage['prose_lines']} of {coverage['lines']} total. "
            f"Nonblank lines excluded as markup, headings or code · {coverage['excluded_nonblank_lines']}.</p>"
        )
    ]
    if coverage.get("excluded_ranges"):
        lines = ", ".join(f"L{a}" if a == b else f"L{a}–{b}" for a, b in coverage["excluded_ranges"][:40])
        extra = " · Full list in review.json" if len(coverage["excluded_ranges"]) > 40 else ""
        text.append(f"<p>Outside statement checks · {lines}{extra}</p>")
    if coverage["unlinked_reasons"]:
        text.append(
            "<p>Unlinked · "
            + " · ".join(f"{_words(k)} ({v})" for k, v in sorted(coverage["unlinked_reasons"].items()))
            + "</p>"
        )
    for key in sorted(coverage["sources"], key=lambda s: int(s[1:])):
        for side, m in sorted(coverage["sources"][key].items()):
            name = result["sources"][key][side]["name"]
            status = "retained without refresh" if key in result["carried"] else side
            if "unreadable_keys" in m:
                skipped = m["unreadable_keys"]
                text.append(
                    f"<p>{_e(key)} · {status} · Excluded {skipped['count']} unreadable keys in column "
                    f"{skipped['column']} · rows (up to 100) {_e(skipped['rows'])}</p>"
                )
            text.append(
                f'<div class="lead"><b>{_e(key)} · {status} · {_e(name)}</b><p>'
                f"Records in scope {m['in_scope']}/{m['records']} · Source lines {m['lines']} · "
                f"Fields measured {m['measured']}/{m['linked_checks']}</p></div>"
            )
    section = '<details class="catalog"><summary>Coverage &amp; gaps</summary>' + "".join(text) + "</details>"
    if not coverage["references"]:
        return section
    mentions = []
    for ref in coverage["references"]:
        links = " ".join(f'<a href="#lead{i}">Lead {i}</a>' for i in ref["leads"])
        mentions.append(
            f'<div class="lead">L{ref["line"]} · {_e(ref["identifier"])} · '
            + (links or "No displayed notice")
            + "</div>"
        )
    return (
        section + '<details class="catalog"><summary>References · '
        f"{_count(len(mentions), 'mention')} · {_count(coverage['distinct_references'], 'distinct identifier')}</summary>"
        "<p>A catalog miss cannot establish the status of an article. Check the cited source.</p>"
        + "".join(mentions)
        + "</details>"
    )


def _queue(result):
    links = []
    anchors = {s["id"]: s["check_ids"][0] for s in result.get("statements", [])}
    for p in result["paragraphs"]:
        if not p["attention"] and not p.get("statement_attention"):
            continue
        refs = " ".join(f'<a href="#{name}">{name}</a>' for name in p["attention"])
        refs += "".join(f' <a href="#{anchors[name]}">{name}</a>' for name in p.get("statement_attention", []))
        links.append(f'<div class="lead"><b>¶ {p["paragraph"]} · L{p["line"]}</b> · {refs}</div>')
    if not links:
        return ""
    reopened = sum(len(p["reopened"]) for p in result["paragraphs"])
    return (
        '<details class="catalog"><summary>Editorial queue · '
        f"{_count(len(links), 'paragraph')} · {_count(reopened, 'reopened check')}</summary>"
        + "".join(links)
        + "</details>"
    )


def _cards(rows, sources, statements, matches):
    from .evidence_session import MAX_OBJECT

    pieces, size = [], 0
    index = {r["id"]: r for r in rows}
    for row in rows:
        card = _card(row, sources, statements.get(row.get("statement_id")), matches.get(row["id"]), index)
        size += len(card.encode())
        if size > MAX_OBJECT:
            raise ValueError("review product exceeds 64 MiB. Split the report")
        pieces.append(card)
    return "".join(pieces)


def render(result, pin, template):
    s = result["summary"]
    ordered = sorted(
        result["checks"], key=lambda r: (not r["changed"], r["status"] != "accepted", not r["attention"], r["id"])
    )
    if "imports" in result:
        priority = {
            s["id"]: {"review_contradiction": 0, "resolve_conflict": 1}.get(s["next_action"], 2)
            for s in result["statements"]
        }
        ordered.sort(key=lambda r: priority[r["statement_id"]])
    sources = result["sources"]
    source_list = "".join(
        f"<p><b>{_e(key)}</b> · {side} · {_e(desc['name'])}<br><code>{desc['sha256']}</code></p>"
        for key in sorted(sources, key=lambda x: int(x[1:]))
        for side, desc in sorted(sources[key].items())
    )
    if "imports" in result:
        source_list += "<p>Table preview · <code>" + _e(result["preview_sha256"]) + "</code></p>"
        for slot, contract in sorted(result["imports"].items()):
            spec = contract["mapping"]
            mode = "confirmed" if spec["confirmed"] else "automatic"
            shared = result.get("shared_inputs", {}).get(slot)
            note = f"<p>Refresh this input with {_e(shared)}.</p>" if shared else ""
            if slot in result.get("baseline_tables", {}):
                note += f"<p>Earlier table · {_e(result['baseline_tables'][slot])}</p>"
            source_list += (
                f"<details><summary>{_e(slot)} · {_e(spec['table'])} · {mode} mapping</summary>{note}"
                f"<pre>{_e(json.dumps(spec, sort_keys=True, ensure_ascii=False, indent=2))}</pre></details>"
            )
    page = (resources.files("biomount") / "data" / "review.html").read_text(encoding="utf-8")
    page = _layout(page, result)
    statements = {s["id"]: s for s in result.get("statements", [])}
    matches = {m["id"]: m for m in result.get("revision", {}).get("matches", [])}
    script = re.search(r"<script>(.*?)</script>", page, re.DOTALL)[1].encode()
    source_options = "".join(
        f'<option value="{_e(k)}">{_e(k)} · {_e(sources[k]["current"]["name"])}</option>'
        for k in sorted(sources, key=lambda x: int(x[1:]))
    )
    keys = "".join(f"<option>{key}</option>" for key in report_sources.KEYS)
    suggestions = {r["id"]: r["suggestion"] for r in result["checks"] if not r["rule"]}
    payload = dict(template, suggestions=suggestions, group=report_extract.PATHOGENIC_GROUP)
    data = json.dumps(payload, ensure_ascii=True, sort_keys=True, separators=(",", ":")).replace("<", "\\u003c")
    substitutions = {
        "script_hash": b64encode(sha256(script).digest()).decode(),
        "data": data,
        "name": _e(result["report"]["name"]),
        "edition": str(result["generation"]),
        "pin": pin,
        "report_sha": result["report"]["sha256"],
        "sources": source_list,
        "assembly": _e(result["assembly"] or "as supplied"),
        "parent": result["parent_sha256"] or "First edition",
        "count": _count(s["checks"], "check"),
        "coverage": f"{s['linked_spans']} / {s['spans']}",
        "proposed": str(s["proposed"]),
        "unlinked": _count(s["unlinked"], "unlinked check"),
        "accepted": str(s["accepted"]),
        "pending": _count(s["preview"]["changed"], "possible change"),
        "changed": str(s["monitored"]["changed"]),
        "alerts": _count(s["monitored"]["attention"], "check") + " pending review",
        "advisories": _advisories(result["advisories"]),
        "source_options": source_options,
        "keys": keys,
        "queue": _queue(result),
        "coverage_details": _coverage(result),
        "semantic_overview": _overview(result),
        "rows": _cards(ordered, sources, statements, matches),
    }
    return re.sub(r"@@([a-z_]+)@@", lambda m: substitutions[m[1]], page).encode()
