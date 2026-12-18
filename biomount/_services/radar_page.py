"""Offline public session review. Display host policy separately from graph state."""

from datetime import datetime, timezone
from html import escape
import json

from . import evidence_bus

EVENTS = {
    "now_supported": "New support", "conflicted": "New conflict",
    "now_false": "No longer holds", "now_falsified": "New refutation",
    "lost_evidence": "Evidence lost", "unchanged": "Unchanged",
}
REASONS = {
    "status_mismatch": "requires support", "incomplete_evidence": "evidence gap",
    "conflicting_evidence": "conflicting evidence", "unchecked_retraction": "retraction check missing",
    "retracted": "retracted", "unknown_age": "date missing", "future_evidence": "future date",
    "stale_evidence": "older than 30 days",
}


def _value(value):
    return escape(str(value)) if value is not None else '<i>Missing</i>'


def _facts(review, row):
    for key in review.leaves(row["id"]):
        pair = review.facts[key]
        rule = review.config["nodes"][key]
        for a, b in zip(pair["baseline"]["observations"], pair["current"]["observations"]):
            label = b.get("column") or ".".join(map(str, b["path"]))
            subject = b["path"][0] if "key" in b else b["tool"]
            yield (f'<div class="fact"><div><b>{escape(label)}</b><br><small>{b["handle"]} · '
                   f'{escape(subject)}</small></div><div>{_value(a["actual"])}</div>'
                   f'<div>→</div><div>{_value(b["actual"])}</div></div>')
        data = json.dumps({"rule": rule, **pair}, ensure_ascii=False, indent=2)
        yield f'<details><summary>Rule and field receipts</summary><pre>{escape(data)}</pre></details>'


def render(review):
    review.public()
    today = datetime.now(timezone.utc).date()
    rows = sorted(review.rows.values(), key=lambda row: list(EVENTS).index(row["event"]))
    changes = len(review.radar["events"])
    cards, eligible, size = [], 0, 0
    for row in rows:
        name = row["id"]
        reasons = evidence_bus._reasons(evidence_bus._evidence(review, name), today)
        eligible += not reasons
        policy = "Blocked · " + ", ".join(REASONS[key] for key in reasons) if reasons else "Eligible for handoff"
        event, state = row["event"], row["current"]
        facts = "".join(_facts(review, row))
        card = f"""<section class="{state} event-{event}{' unresolved' if row["gaps"] or row["conflicts"] else ''}">
<header><b>{EVENTS[event]}</b><span>{row["baseline"]} → {state}</span></header>
<h2>{escape(name)}</h2>{facts}<footer>{policy}</footer></section>"""
        size += len(card.encode())
        if size > 16 << 20:
            raise ValueError("HTML exceeds 16 MiB, use the JSON trace")
        cards.append(card)
    return _HEADER + f"""
<div class="brand"><b>BIOMOUNT / DISCOVERY</b><span>{escape(review.config["name"])} · {today} UTC</span></div>
<h1>What changed?</h1>
<p><strong>{changes} of {len(rows)} claims changed.</strong> {eligible} of {len(rows)} meet the default handoff policy.
Compare earlier readings on the left with current readings on the right.</p>
<input type="radio" name="filter" id="all" checked><label for="all">All {len(rows)}</label>
<input type="radio" name="filter" id="changes"><label for="changes">Changed {changes}</label>
<input type="radio" name="filter" id="gaps"><label for="gaps">Conflicts and gaps</label>
<article>{"".join(cards)}</article>
<p>Handoff requires support, complete evidence, no conflicts, a clear retraction check and observations within
30 days. This preview uses the recorded dates and declarations. The receiver checks its own policy and clock.
Use the lock and archived objects for independent replay.</p>
<small>Study SHA-256 · {review.pin}<br>Radar SHA-256 · {review.radar["radar_sha256"]}</small>
</main></html>"""


_HEADER = """<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none';style-src 'unsafe-inline';base-uri 'none'">
<title>Biomount · Discovery radar</title>
<style>
*{box-sizing:border-box}body{background:#f4f5ef;color:#143839;font:16px/1.55 system-ui;margin:0}
main{max-width:850px;margin:6vh auto;padding:0 1rem;overflow-wrap:anywhere}
.brand,header{display:flex;justify-content:space-between;flex-wrap:wrap;gap:.4rem;color:#176059}
.brand{border-bottom:1px solid #b2c9c0;padding-bottom:1rem;font-size:.9rem;letter-spacing:.05em}
h1{font:normal clamp(2.5rem,6vw,4.2rem)/1.1 Georgia,serif;margin:2rem 0 .7rem}p{margin:0 0 1.5rem;max-width:74ch}
input{accent-color:#11564a}label{padding:.45rem .75rem .45rem .3rem;cursor:pointer;display:inline-block}
input:checked+label{font-weight:700}input:focus-visible+label,summary:focus-visible{outline:3px solid #ac7217}
section{--tone:#116955;margin:1rem 0;background:white;border:1px solid #ccd7ce;border-left:5px solid var(--tone);padding:1.2rem;border-radius:.55rem}
.conflicted{--tone:#945609}.falsified{--tone:#ab4234}.undetermined{--tone:#586878}
header{color:var(--tone)}h2{margin:.5rem 0 1rem;font-size:1.3rem}small,footer,summary{color:#475f60}
.fact{padding:.8rem 0;border-top:1px solid #dae4dd;display:grid;grid-template-columns:1.1fr 1fr auto 1fr;align-items:center;gap:.8rem}
details{padding:.3rem 0 .7rem}summary{cursor:pointer;font-size:.9rem}pre{white-space:pre-wrap;background:#f6f7f2;padding:1rem}
footer{padding-top:.8rem;border-top:1px solid #dae4dd;font-size:.95rem}
#changes:checked~article .event-unchanged,#gaps:checked~article section:not(.unresolved){display:none}
@media(max-width:580px){.fact{grid-template-columns:1fr auto 1fr}.fact div:first-child{grid-column:1/-1}}
@media print{section{break-inside:avoid}input,label{display:none}article section{display:block!important}}
</style><main>"""
