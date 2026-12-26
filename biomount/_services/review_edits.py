"""Private offline edit previews. The selection only builds a command using fixed IDs and the review pin."""

from html import escape

_STYLE = """
.edit-summary{margin:16px 0;padding:16px 18px;border:1px solid #b4d6ce;border-radius:10px;background:#f3f9f6;scroll-margin-top:125px}
.edit-summary h3{margin:0;font-size:16px}.edit-summary p,.change-set p{margin:6px 0}
.edit-summary pre{background:#fff;overflow-wrap:anywhere;border:1px solid var(--line);margin:8px 0 0}
.change-set{margin:14px 0;padding:12px 14px;background:#f2f8f5;border-left:3px solid var(--teal);border-radius:4px}
.change-set .new-text{font:18px/1.45 Georgia,serif;white-space:pre-wrap}
.change-set ins{color:#065946;background:#ceeddb;text-decoration:none;border-bottom:1px solid #509579}
.change-set small,.change-set label{display:block;color:#345854;font-size:13px}
.change-set small+small,.change-set .readings{text-transform:none;letter-spacing:normal;font:13px/1.6 ui-monospace,monospace}
.change-set input{accent-color:var(--teal);width:16px;height:16px;margin:0 6px 0 0;vertical-align:middle}
.change-set label{cursor:pointer;font-weight:600;margin-top:10px}
.edit-why{margin:8px 0 0;color:#385957;font-size:13px}
"""
_SCRIPT = """
const editList = Array.from(document.querySelectorAll('input[data-proposal]'));
function reflectEdits(){
  const picked = editList.filter(x => x.checked).map(x => x.dataset.proposal).sort();
  const block = byId("apply-command");
  block.hidden = !picked.length;
  block.textContent = picked.length ? "bm review --update REVIEW_DIR --expect " + choices.review_sha256
    + picked.map(id => " --apply " + id).join("") + " --out NEW_DIR" : "";
  byId("edit-count").textContent = picked.length + " selected";
  byId("clear-edits").disabled = !picked.length;
  document.querySelectorAll(".edit-jump").forEach(x => x.hidden = !picked.length);
}
editList.forEach(item => item.addEventListener("change",reflectEdits));
byId("clear-edits").addEventListener("click", () => {
  editList.forEach(item => item.checked = false);
  reflectEdits();
});
reflectEdits();
"""


def layout(page, total):
    if not total:
        return page
    page = page.replace("</style>", _STYLE + "</style>")
    return page.replace("\n</script>\n</body>", _SCRIPT + "</script>\n</body>")


def filters(recheck):
    labels = {
        "introduced": "New contradictions",
        "remaining": "Still contradicted",
        "resolved": "Resolved contradictions",
        "lost_coverage": "Lost coverage",
    }
    return [("recheck-" + key, label) for key, label in labels.items() if recheck.get(key)]


def summary(result):
    counts = result["summary"]
    if "verification" not in counts:
        return ""
    title = ""
    if "recheck" in counts:
        changes = " · ".join(
            f"{value} {escape(key.replace('_', ' '))}" for key, value in sorted(counts["recheck"].items())
        )
        title = f'<p class="hint">Compared with the previous manuscript · {changes}</p>'
    if "symbol_links" in counts:
        markers = counts["symbol_links"]
        title += (
            f'<p class="hint">Exact gene markers · {markers["marked"]} statements in linked.md · '
            f"{markers['pending']} field checks need individual confirmation. Addresses refer to report.md.</p>"
        )
    n = counts["proposals"]
    if not n:
        return title
    return title + (
        '<section class="edit-summary" id="edit-selection" aria-label="Rechecked edits">'
        f'<h3>{n} rechecked edit{"s" if n != 1 else ""} · <span id="edit-count" aria-live="polite">0 selected</span></h3>'
        '<p class="hint">Inspect the highlighted replacements below. Select the ones to recheck in a new manuscript. '
        "This selection is separate from saved rule decisions. Edited claims need fresh author review.</p>"
        '<button type="button" id="clear-edits">Clear edit selection</button>'
        '<p class="hint">Use your original review directory and a fresh output directory in the command.</p>'
        '<pre id="apply-command" hidden></pre></section>'
    )


def detail(claim, row, index):
    if not claim or "verification" not in claim:
        return ""
    status = claim["verification"].replace("_", " ")
    recheck = claim.get("recheck")
    if recheck:
        change = {
            "introduced": "new contradiction",
            "remaining": "still contradicted",
            "resolved": "contradiction resolved",
        }.get(recheck["outcome"], recheck["outcome"].replace("_", " "))
        status += " · " + change
    proposed = claim["proposal"]
    note = ""
    if claim["trace_sha256"]:
        note = f'<details class="edit-why"><summary>Review trace · SHA-256</summary><code>{claim["trace_sha256"]}</code></details>'
    else:
        note = f'<p class="edit-why">No complete trace · {escape(status)}</p>'
    if recheck and claim["trace_sha256"]:
        note += f'<div class="edit-why">{escape(status)}</div>'
    if "linked_span_sha256" in claim:
        note += (
            '<details class="edit-why"><summary>Leading gene marker · inspect the original name</summary>'
            f"Original statement · <code>{claim['span_sha256']}</code><br>"
            f"Marked statement · <code>{claim['linked_span_sha256']}</code></details>"
        )
    if not proposed or row["id"] != claim["check_ids"][0]:
        return note
    original = row["span"]["text"]
    text = []
    last = 0
    for edit in proposed["edits"]:
        text.append(escape(original[last : edit["start"]]))
        text.append(f"<ins>{escape(edit['after'])}</ins>")
        last = edit["end"]
    text.append(escape(original[last:]))
    observations = []
    for key in claim["check_ids"]:
        obs = index[key]["current"]
        observations.append(f"{escape(obs['field'])} {escape(obs['raw'])}")
    lead = row["current"]
    address = f"{escape(row['rule']['source'])} · L{lead['line']}"
    return (
        '<section class="change-set"><small>Suggested edit · rechecked against the same row</small>'
        f'<p class="new-text" dir="auto">{"".join(text)}</p>'
        f'<small class="readings">{address} · {" · ".join(observations)}</small>'
        f'<label><input type="checkbox" data-proposal="{claim["id"]}">Select {claim["id"]} for a new review</label>'
        '<a class="edit-jump" hidden href="#edit-selection">Show revision command ↑</a>'
        "</section>" + note
    )
