"""Render verified spans as local source links. Never interpret user markup or fetch content."""

import hashlib
from html import escape
import json
import os

from .grounded import _SPAN, _catalog_digest
from .recheck import _private_output


def write(path, text):
    _private_output(path)
    with os.fdopen(os.open(path, os.O_EXCL | os.O_CREAT | os.O_WRONLY, 0o600), "wb") as stream:
        stream.write(text if isinstance(text, bytes) else text.encode())


def pdf(html):
    """Use the optional local print engine on the escaped document only."""
    from .report import Refusal
    try:
        from weasyprint import HTML
    except (ImportError, OSError) as exc:
        raise Refusal("pdf_requires_weasyprint") from exc

    def offline(*args, **kwargs):
        raise ValueError("external assets are disabled")
    return HTML(string=html, url_fetcher=offline).write_pdf()


def render(draft, text, verdict):
    if (not verdict["verified"] or draft["report_id"] != verdict["report_id"]
            or verdict["citations_sha256"] != _catalog_digest(draft["citations"])
            or verdict["text_sha256"] != hashlib.sha256(text.encode()).hexdigest()):
        raise ValueError("expected verified report")
    refs = {}
    cards = []
    # Follow the writer's ordering, including reordered table rows.
    order = {token[0]: n for n, token in enumerate(_SPAN.finditer(text))}
    ordered = sorted(draft["citations"], key=lambda r: order[r["slots"]["id"]])
    for n, item in enumerate(ordered, 1):
        for token in item["slots"].values():
            refs[token] = n
        detail = json.dumps({k: item[k] for k in ("rule", "sources") if k in item},
                            ensure_ascii=False, indent=2)
        summary = ""
        if "rule" in item:
            rule = item["rule"]
            check = escape(rule["op"] + " " + json.dumps(rule["value"], ensure_ascii=False))
            where = []
            for obs in item["sources"]["current"]["observations"]:
                label = " / ".join(map(str, obs["path"]))
                source = f'line {obs["line"]}' if obs.get("line") else obs.get("tool", "missing row")
                where.append(escape(f'{obs["handle"]} · {source} · {label}'))
            summary = "<p>" + "<br>".join(where) + f"<br>Test <b>{check}</b></p>"
        cards.append(f'<section id="e{n}"><a href="#report">↑ Report</a><h3>{n} · {escape(item["id"])} '
                     f'· {escape(item["status"])}</h3>{summary}<pre>{escape(detail)}</pre></section>')

    def link(match):
        token = match[0]
        n = refs[token]
        return f'<a href="#e{n}">{escape(token.partition("│")[2][:-1])}<sup>{n}</sup></a>'

    def line(raw):
        if raw.startswith("⟦hyp:untested|"):
            return '<aside><b>Untested hypothesis</b> · ' + escape(raw[14:-1]) + '</aside>'
        parts, cursor = [], 0
        for match in _SPAN.finditer(raw):
            parts.extend((escape(raw[cursor:match.start()]), link(match)))
            cursor = match.end()
        return "".join(parts) + escape(raw[cursor:])

    body, hypotheses = [], []
    table = False
    for row in text.splitlines():
        cells = row.strip()
        if cells.startswith("|") and cells.endswith("|") and not cells.startswith("⟦"):
            if not table:
                body.append("<table>")
                table = True
            if cells.strip("|-: "):
                body.append("<tr>" + "".join("<td>" + line(c.strip()) + "</td>"
                                              for c in cells[1:-1].split("|")) + "</tr>")
            continue
        if table:
            body.append("</table>")
            table = False
        if row.startswith("⟦hyp:untested|"):
            hypotheses.append(line(row))
        elif row.startswith(("# ", "## ")):
            body.append("<h2>" + line(row.lstrip("# ")) + "</h2>")
        elif row.strip():
            body.append("<p>" + line(row) + "</p>")
    if table:
        body.append("</table>")
    return """<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none';style-src 'unsafe-inline';base-uri 'none'">
<title>Biomount · Evidence review</title>
<style>
body{max-width:55rem;margin:3rem auto;padding:0 1rem;color:#1d3237;background:#faf9f5;font:17px/1.65 system-ui}
h1,h2{font-family:Georgia,serif;line-height:1.2}h1{font-size:2.6rem}
a{color:#00675f;text-underline-offset:4px}sup{padding:0 .3rem}article{overflow-wrap:anywhere}
aside{border-left:4px solid #b27612;background:#fff5de;padding:1rem}
pre{font-size:.84rem;white-space:pre-wrap;overflow-wrap:anywhere}
section{background:white;padding:1rem;margin:1.2rem 0;border:1px solid #ccd4ce}section:target{border:2px solid #00887a}
table{border-collapse:collapse}td{padding:.6rem;border:1px solid #ccd4ce}small{overflow-wrap:anywhere}
@page{size:A4;margin:18mm 16mm 20mm;@bottom-right{content:counter(page);font-size:9pt}}
@media print{body{margin:0;background:white;font:10pt/1.45 sans-serif}h1{font-size:20pt}h2{font-size:15pt}
section{break-before:page;padding:6pt;margin:0}section p,section h3{margin:6pt 0}
pre{font:8pt/1.29 monospace;overflow-wrap:anywhere}
td{overflow-wrap:anywhere;padding:4pt}a{color:#00675f}aside{break-inside:avoid}}
</style><article id="report"><b>BIOMOUNT · EVIDENCE REVIEW</b>
<h1>Trace the reported findings</h1><p>Only linked spans are authenticated. Review the interpretation separately.</p>""" + (
        "".join(body) + ("<h2>Hypotheses for review</h2>" + "".join(hypotheses) if hypotheses else "")
        + "</article><h2>Field receipts</h2><small>Report SHA-256 · " + verdict["text_sha256"]
        + "</small>" + "".join(cards) + "</html>")
