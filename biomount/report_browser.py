"""Build an offline, portable evidence review from one report or watch audit."""

import argparse
from base64 import b64encode
from collections import Counter
from hashlib import sha256
from html import escape
from html.parser import HTMLParser
import json
import os
from pathlib import Path
import re
import stat
import sys

from . import claim_signing, claim_v3, claims, execution, policy, readset, report, report_memo
from .projects import json_bytes
from .recheck import _private_output
from .workspace import SIDES, Workspace

LIMIT = 128 << 20
MAX_ITEMS = 100_000
INLINE = 200
GRAPH = set(claims.GRAPH_FILES)
CORE = {*claims.FILES, "template.txt", "report.txt", "report.html"}
PAPERS = {s + ".papers.json" for s in SIDES}


def _require(ok):
    if not ok:
        raise ValueError("invalid or inconsistent evidence package")


def _read(path, limit):
    _require(0 < limit <= LIMIT and stat.S_ISREG(path.lstat().st_mode))
    fd = os.open(path, os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0))
    with os.fdopen(fd, "rb") as src:
        _require(stat.S_ISREG(os.fstat(fd).st_mode))
        data = src.read(limit + 1)
        _require(len(data) <= limit)
        return data


def _json(data):
    obj = json.loads(data)
    # Bound expansion before pretty-printing an untrusted, deeply nested tree.
    def check(value, depth=0):
        _require(depth <= 64)
        if isinstance(value, (dict, list)):
            for child in value.values() if isinstance(value, dict) else value:
                check(child, depth + 1)

    check(obj)
    _require(isinstance(obj, dict) and json_bytes(obj) == data)
    return obj


def _hex(value):
    return bool(isinstance(value, str) and re.fullmatch("[a-f0-9]{64}", value))


def _id(obj, key):
    unsigned = {k: v for k, v in obj.items() if k != key}
    _require(execution.digest(unsigned) == obj[key])
    return json.dumps(unsigned, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def _load(folder):
    _require(not folder.is_symlink() and folder.is_dir())
    with os.scandir(folder) as entries:
        names = set()
        for entry in entries:
            names.add(entry.name)
            _require(len(names) <= 16)
    if "audit.json" in names:
        _require(not names.intersection({"proof.json", "proof.sig", "claims.json", "claims.sig"}))
        names &= {"audit.json", "audit.sig"}
    elif "proof.json" not in names:
        _require(GRAPH <= names <= GRAPH | {"claims.sig"})
    else:
        core = CORE if "dependencies.json" not in names else (CORE - {"review.tsv"}) | GRAPH
        _require(core | {"proof.json"} <= names <= core | PAPERS | {"proof.json", "proof.sig", "narrative.txt"})
    files, left = {}, LIMIT
    for name in sorted(names):
        files[name] = _read(folder / name, min(left, 65536) if name.endswith(".sig") or name == "narrative.txt" else left)
        left -= len(files[name])
    return files


def _audit(doc):
    from .advisory_audit import clinvar_summary
    _require(doc["format"] == "biomount.advisory-audit.v1" and _hex(doc["feed_id"]) and _hex(doc["baseline"]))
    rows, stats = doc["findings"], doc["summary"]
    _require(isinstance(rows, list) and len(rows) <= MAX_ITEMS)
    groups = doc.get("clinvar_changes", {})
    _require(isinstance(groups, dict) and all(type(v) is int for v in groups.values()) and clinvar_summary(rows) == groups)
    counts = Counter(r["state"] for r in rows)
    _require(counts.keys() <= {"match", "review"} and counts["match"] == stats["matches"]
             and counts["review"] == stats["review"])
    for key in ("uncovered", "unassessed_records", "unresolved_dependencies", "matches", "review"):
        _require(type(stats[key]) is int and stats[key] >= 0)
    norm = doc.get("normalization", {})
    _require(isinstance(norm, dict))
    if "partial_records" in norm:
        partial, records = norm["partial_records"], norm["records"]
        _require(type(partial) is type(records) is int and 0 <= partial <= records)
    for row in rows:
        _require((row["state"] == "match") == (row["reason"] in ("matched", "in_range")))
    return rows


def _check_claims(proof, files, doc):
    _require(doc["format"] == "biomount.claim-evaluation.v1" and doc["redacted"] is False
             and doc["contains_sample_data"] is False and doc["evaluation_id"] == proof["evaluation_id"]
             and doc["snapshots"] == proof["snapshots"] and doc["review_sha256"] == proof["files"]["review.tsv"])
    receipts = {}
    for side in SIDES:
        name = side + ".reads.json"
        batch = receipts[side] = _json(files[name])
        _require(doc["read_sets_sha256"][side] == proof["files"][name] and _hex(doc["snapshots"][side])
                 and batch["snapshot_id"] == doc["snapshots"][side] and batch["format"] == readset.FORMAT
                 and batch["contains_sample_data"] is False)
        for key, item in batch["reads"].items():
            _require(sha256(json_bytes(item["selection"])).hexdigest() == key)
    rows = doc["claims"]
    _require(isinstance(rows, list) and 0 < len(rows) <= MAX_ITEMS and
             sum(len(r["premises"]) for r in rows) <= MAX_ITEMS)
    by_name = {r["id"]: r for r in rows}
    _require(len(by_name) == len(rows))
    for i, row in enumerate(rows):
        _require(bool(row["premises"]))
        children = []
        for j, term in enumerate(row["premises"]):
            _require(not term.get("reason"))
            for side in SIDES:
                obs = term[side]
                _require(claims.OPS[term["op"]](obs["actual"], term["value"]) is obs["pass"])
                selection = receipts[side]["reads"][obs["receipt"]]["selection"]
                raw = json_bytes(obs["actual"])
                _require(selection["payload_sha256"] == sha256(raw).hexdigest()
                         and selection["byte_range"] == [0, len(raw)] and selection["selection_size"] == len(raw))
                for key in claims.receipt_keys(obs):
                    item = receipts[side]["reads"][key]
                    _require(key in receipts[side]["citations"][row["id"]] and 0 < item["delivered"] <= item["fetched"])
            children.append({"ref": f"/claims/{i}/premises/{j}",
                             "result": "baseline_false" if not term["baseline"]["pass"] else
                             "satisfied" if term["current"]["pass"] else "counterexample"})
        _require(row["proof_tree"] == {"operator": "all", "children": children})
        for side in SIDES:
            _require(row[side] is all(t[side]["pass"] for t in row["premises"]))
        _require(row["status"] == ("baseline_false" if not row["baseline"] else
                                   "still_holds" if row["current"] else "now_false"))
    counts = Counter(r["status"] for r in rows)
    _require(doc["summary"] == {k: counts[k] for k in claims.STATUSES})
    bindings = proof["bindings"]
    _require(0 < len(bindings) <= 8192 and {b["claim"] for b in bindings if "claim" in b} == set(by_name))
    return receipts


def _bundle(args, files, proof):
    v2 = proof["format"] == "biomount.report.v2"
    note = files["narrative.txt"].decode() if "narrative.txt" in files else None
    if note is not None:
        _require(v2 and proof["profile"] == report_memo.PROFILE and proof["scope"] == report_memo.SCOPE
                 and proof["machine_grounded"] is False and proof["narrative_verified"] is False)
    else:
        _require("profile" not in proof and ((v2 and proof["scope"] == "machine_grounded_fields"
                                             and proof["machine_grounded"] is True) or
                 (proof["format"] == "biomount.report.v1" and proof["scope"] == "machine_grounded_slots_only")))
    _require(not v2 or proof["human_endorsed"] is False)
    _require(proof["files"] == {k: sha256(v).hexdigest() for k, v in files.items()
                                if k not in ("proof.json", "proof.sig")})
    _require(("proof.sig" in files) == (proof["signer"] is not None))
    if args.allowed_signers:
        _require(args.identity == proof["signer"] and args.directory.resolve() not in args.allowed_signers.resolve().parents)
        _read(args.allowed_signers, 1 << 20)
        claim_signing.verify("report", files["proof.json"], args.identity, args.allowed_signers, files["proof.sig"])
    if args.rules:
        _read(args.rules, 4 << 20)
        compiler = report.ReportCompiler(args.rules, baseline=args.baseline, current=args.current, citations=args.citations,
                                         workspace=Workspace(args.workspace) if args.workspace else None)
        text = (compiler.anchored_table() if v2 else compiler.table()) if args.table else (_read(args.template, report.LIMIT)
                                                   if args.template else files["template.txt"]).decode()
        _, regenerated = compiler.render(text, signer=proof["signer"], anchored=v2, narrative=note)
        _require(regenerated == {k: v for k, v in files.items() if k != "proof.sig"})
    doc = _json(files["claims.json"])
    _id(doc, "evaluation_id")
    _require(doc["evaluation_id"] == proof["evaluation_id"] and doc["snapshots"] == proof["snapshots"])
    if "dependencies.json" in files:
        _require(v2)
        batches = claim_v3.verify(doc, {k: files[k] for k in GRAPH})
        rows = claim_v3.presentation(doc)
    else:
        batches = _check_claims(proof, files, doc)
        rows = doc["claims"]
    strict = None
    if v2:
        strict = _strict(proof, files, doc, rows, batches)
    else:
        _require(0 < len(proof["bindings"]) <= 512)
    return doc, batches, strict


def _strict(proof, files, doc, items, batches):
    # Reconstruct selectors from evaluated facts, never from template bindings.
    rows = {r["id"]: r for r in items}
    rules = {name: {"id": name, "all": [{k: v for k, v in t.items() if k not in (*SIDES, "drift_item", "node")}
              for t in row["premises"]]} for name, row in rows.items()}
    if "dependencies.json" not in files:
        spec = {"format": claims.FORMAT, "claims": list(rules.values())}
        _require(execution.digest(spec) == doc["rules_sha256"])
    _require(proof["rules_sha256"] == doc["rules_sha256"] and proof["coverage"] == report._coverage(rules, rows))
    text, bindings = files["template.txt"].decode(), proof["bindings"]
    _require(len(files["template.txt"]) <= report.LIMIT)
    assembly = bindings[0]["assembly"]
    tokens, prose = report._anchored_slots(text, rules, assembly)
    _require(len(tokens) == len(bindings))
    papers = {s: _json(files[s + ".papers.json"]) for s in SIDES if s + ".papers.json" in files}
    for t, b in zip(tokens, bindings):
        name, i = t["claim"], int(t["index"])
        pred = rules[name]["all"][i-1]
        premise = rows[name]["premises"][i-1]
        _require(b["slot"] == t[0] and b["offset"] == t.start() and b["claim_id"] == b["claim"] == name
                 and b["premise"] == i and b["field"] == pred["field"] and b["predicate"] == pred
                 and b["predicate_sha256"] == execution.digest(pred) and b["assembly"] == assembly
                 and b["status"] == rows[name]["status"] != "undetermined")
        for side in SIDES:
            keys = sorted(claim_v3._receipts(premise[side]))
            _require(keys == b["receipts"][side] and b["evidence"][side] == report._evidence(
                batches[side], name, keys, doc["snapshots"][side], t.start()))
            _require(all(d.get("assembly", assembly) == assembly for d in b["evidence"][side]))
        if t["pmid"]:
            _require(b["paper"] == t["pmid"] and b["rendered"] == "PMID:" + t["pmid"])
            for side in SIDES:
                link = b["association"][side]
                _require(link.get("pmid", link.get("paper")) == b["paper"])
                receipt = b["paper_receipts"][side]
                _require(sha256(json_bytes(papers[side]["reads"][receipt]["selection"])).hexdigest() == receipt)
                _require(report._evidence(papers[side], name, [receipt], doc["snapshots"][side],
                                          t.start()) == b["paper_evidence"][side])
        else:
            _require(b["rendered"] == report._value(premise, t["kind"] or t["part"], t["fmt"], t.start()))
            if t["kind"]:
                _require(b["kind"] == t["kind"] and b["values"] == {s: premise[s]["actual"] for s in SIDES})
            else:
                value = premise[t["part"]]
                _require(b["side"] == t["part"] and b["passed"] is value["pass"] and
                         b["actual"] == value["actual"] and b["format"] == (t["fmt"] or "raw"))
    rendered = report._render_text(text, bindings, prose)
    # Recompute both digests and the conflict guard even without snapshot
    # replay. Never trust pre-rendered memo HTML or its self-declared profile.
    evidence = {k: v for k, v in files.items() if k not in ("proof.json", "proof.sig", "report.html", "narrative.txt")}
    _require(rendered.encode() == evidence["report.txt"])
    note = files["narrative.txt"].decode() if "narrative.txt" in files else None
    _, expected = report._package_strict(dict(evidence), rendered, bindings, rows, doc, proof["coverage"],
                                         proof["signer"], note, proof.get("guarded_symbols"))
    _require(expected == {k: v for k, v in files.items() if k != "proof.sig"})
    if note is not None:
        # Retain the exact canonical bytes. Re-serializing floating point
        # predicates in JavaScript would change some otherwise valid IDs.
        ledger, strict = report._package_strict(evidence, rendered, bindings, rows, doc, proof["coverage"], None)
        _require(ledger["report_id"] == proof["verified_evidence_sha256"])
        return {"preimage": _b64(_id(ledger, "report_id")), "html": _b64(strict["report.html"])}


def _graph(args, files, doc):
    _require(not (args.table or args.template or args.citations))
    if args.rules:
        spec = claim_v3.parse(_read(args.rules, claim_v3.MAX_BYTES))
        if args.workspace:
            workspace = Workspace(args.workspace)
            comparison = workspace.verify(replay=True)
            snaps = workspace.snapshots
        else:
            snaps = {s: report.Snapshot(getattr(args, s)) for s in SIDES}
            comparison = report.drift.compare(**snaps)
        _, reproduced = claim_v3.evaluate(snaps, comparison, spec)
        _require(files == reproduced)

    return claim_v3.verify(doc, files)


class _Fragments(list):
    """Stop amplification from many references to the same large receipt."""
    size = 0

    def append(self, fragment):
        self.size += len(fragment)
        _require(self.size <= LIMIT)
        super().append(fragment)


def _graph_row(row, nodes, batches):
    from . import claim_v3

    stack, seen = [row["root"]], set()
    sections = _Fragments()
    sections.append('<details><summary>Decision branches and unresolved evidence</summary>' +
                    _fields(row) + '</details>')
    while stack:
        key = stack.pop()
        if key in seen:
            continue
        seen.add(key)
        node = nodes[key]
        if node["operator"] != "predicate":
            stack.extend(reversed(node["children"]))
            sections.append('<details><summary>Operator · ' + _text(node["operator"]) + '</summary>' +
                            _fields({"Node": key, **node}) + '</details>')
            continue
        sections.append('<section><h3>' + _text(node["selector"]["field"]) + '</h3>' +
                        _pair(*((node[s] or {}).get("actual") for s in SIDES), ("Baseline", "Current")) +
                        '<details><summary>Field proof · ' + _text(node.get("reason") or "observed") +
                        '</summary>' + _fields({"Node": key, **node}))
        for side in SIDES:
            for ref in sorted(claim_v3._receipts(node[side] or {})):
                sections.append('<h4>' + side.title() + '</h4>' +
                                _fields({"Receipt": ref, **batches[side]["reads"][ref]["selection"]}))
        sections.append('</details></section>')
    return row["id"], row["status"], ''.join(sections)


def _text(value):
    if value is None:
        return "Unavailable"
    text = value if isinstance(value, str) else json.dumps(value, ensure_ascii=False, sort_keys=True)
    return escape(re.sub("[\\x00-\\x08\\x0b-\\x1f\\x7f\\u202a-\\u202e\\u2066-\\u2069]", "�", text))


def _fields(data):
    return '<dl>' + ''.join(f'<dt>{_text(k)}</dt><dd>{_text(v)}</dd>' for k, v in data.items()) + '</dl>'


def _pair(a, b, labels):
    return '<div class="pair">' + ''.join(f'<div><small>{label}</small><strong>{_text(value)}</strong></div>'
                                          for label, value in zip(labels, (a, b))) + '</div>'


def _claim(row, receipts):
    parts = _Fragments()
    for term, node in zip(row["premises"], row["proof_tree"]["children"]):
        parts.append(f'<section><h3>{_text(term["field"])} {_text(term["op"])} {_text(term["value"])}</h3>')
        parts.append(_pair(*(term[s]["actual"] for s in SIDES), ("Baseline", "Current")))
        parts.append('<details><summary>Field proof · ' + _text(node["result"]) + '</summary>' +
                     _fields({"Reference": node["ref"], "Predicate": {k: v for k, v in term.items() if k not in SIDES}}))
        for side in SIDES:
            obs = term[side]
            parts.append('<h4>' + side.title() + (' · Passed' if obs["pass"] else ' · Failed') + '</h4>')
            for key in sorted(claims.receipt_keys(obs)):
                sel = receipts[side]["reads"][key]["selection"]
                parts.append(_fields({"Receipt": key, **sel}))
        parts.append('</details></section>')
    return row["id"], row["status"], "".join(parts)


def _finding(row):
    pair = _pair(row.get("before"), row.get("after"), ("Advisory · Old", "Advisory · New"))
    if row.get("clinvar_changes"):
        pair = "<p>ClinVar projected differences · " + _text(", ".join(row["clinvar_changes"])) + "</p>" + pair
    other = {k: v for k, v in row.items() if k not in ("before", "after", "field", "state")}
    return row["field"], row["state"], (pair + '<details><summary>Finding · ' +
                                         _text(row["reason"]) + '</summary>' + _fields(other) + '</details>')


def _view(info, doc, result, files, receipts):
    watch = result["source"] == "watch"
    stats = doc["summary"]
    if watch:
        metrics = [("Matches", stats["matches"]), ("Review", stats["review"]), ("Uncovered fields", stats["uncovered"]),
                   ("Unassessed records", stats["unassessed_records"])]
        scope = ("The audit digest and finding counts were checked. Advisory values describe the feed. "
                 "Input records, feed signatures and coverage were not replayed. An uncovered field remains unknown.")
        if "demo" in doc:
            scope = "Historical exercise · No publisher signature. " + scope
        elif doc["input_kind"] in ("manuscript", "vcf"):
            scope = "Identifier leads require manual review. " + scope
        norm = doc.get("normalization", {})
        if "version_only" in doc.get("clinvar_changes", {}):
            scope = ("Only the revision differs in the projected fields flagged version_only. "
                     "Inspect the original record for other differences. " + scope)
        if norm.get("partial_records"):
            scope = (f"Partially assessed records · {norm['partial_records']} of {norm['records']}. "
                     "These rows contain at least one unresolved allele. " + scope)
        if stats["unresolved_dependencies"]:
            scope = f"Unresolved dependencies · {stats['unresolved_dependencies']}. " + scope
        refs = {k: v for k, v in doc.items() if k not in ("findings", "audit_id")}
        rows = (_finding(r) for r in doc["findings"])
    elif result["source"] == "claim-v3":
        metrics = [("Still hold", stats["still_holds"]), ("Now false", stats["now_false"]),
                   ("Undetermined", stats["undetermined"]), ("False at baseline", stats["baseline_false"])]
        scope = ("The builder replayed the frozen inputs. " if result["replayed"] else
                 "The source snapshots and BH families were not replayed. ")
        scope += ("Graph decisions and witness branches were recomputed. An unresolved branch keeps the "
                  "claim undetermined even if a logical result is available. Human review is separate.")
        refs = {**info["snapshots"], "Rules": info["rules_sha256"], **info["files_sha256"]}
        rows = (_graph_row(r, doc["proof_tree"], receipts) for r in doc["claims"])
    else:
        metrics = [("Rules", len(doc["claims"])), ("Still hold", stats["still_holds"]),
                   ("Now false", stats["now_false"]), ("False at baseline", stats["baseline_false"])]
        scope = ("The builder replayed all supplied evidence and reproduced the files. " if result["replayed"] else
                 "Source snapshots and BH families were not replayed. ")
        scope += ("The builder checked file hashes, comparisons, rule outcomes and selection links. "
                  "Review any interpretation separately.")
        refs = {**info["snapshots"], "Evaluation": doc["evaluation_id"], "Rules": doc["rules_sha256"],
                "Scope": info["scope"], "Signer": info["signer"], **info["files"]}
        rows = ((_graph_row(r, doc["proof_tree"], receipts) if "proof_tree" in doc else _claim(r, receipts))
                for r in doc["claims"])
        if "coverage" in info:
            refs["Complete declared scope"] = len(info["coverage"])
        elif "omitted_rules" in info:
            scope += f' Legacy template. Omitted rules: {info["omitted_rules"]}.'
        if PAPERS & files.keys() and not result["replayed"]:
            scope += " Paper links require source replay."
    headline = {"watch": "Advisory review", "claim-v3": "Claim graph", "report": "Evidence review"}[result["source"]]
    items, states, budget = [], Counter(), 0
    paged = result["items"] > INLINE
    if paged:
        states.update(r["state"] if watch else r["status"] for r in doc["findings" if watch else "claims"])
        rows = ()
    for i, (title, status, body) in enumerate(rows, 1):
        budget += len(body)
        _require(budget <= LIMIT)
        states[status] += 1
        warn = "warn" if status not in ("match", "still_holds") else "ok"
        items.append(f'<article data-status="{_text(status)}"><header><small>{i:02}</small>'
                     f'<h2>{_text(title)}</h2><b class="{warn}">{_text(status.replace("_", " "))}</b></header>'
                     f'{body}</article>')
    figures = ''.join(f'<div><strong>{num}</strong>{label}</div>' for label, num in metrics)
    options = ''.join(f'<option value="{k}">{k.replace("_", " ").title()} ({n})</option>' for k, n in states.items())
    # HTML5 strips an LF immediately after <pre>. Wrap the text first so
    # the DOM and the visible-text hash preserve every leading line break.
    text = '' if result["source"] != "report" else ('<details><summary>Rendered text and slot bindings</summary><pre><code>' +
                              _text(files["report.txt"].decode().replace("\r\n", "\n").replace("\r", "\n")) + '</code></pre>' +
                              ''.join(_fields(b) for b in info["bindings"]) + '</details>')
    pin = "External ID matched" if result["pinned"] else "No external ID supplied"
    signature = {"verified": "OpenSSH verified at build", "unchecked": "Signature supplied · unchecked",
                 "created": "Signed locally · check the public key", "unsigned": "No artifact signature"}[result["signature"]]
    pager = ('<div id="pager"><button type="button" id="prev">Previous</button> '
             '<button type="button" id="next">Next</button> '
             '<small>Printing includes the displayed page only</small></div>') if paged else ''
    intro = ""
    if "narrative.txt" in files:
        lines = files["report.txt"].decode().replace("\r\n", "\n")
        intro = ('<h1>Research memo</h1><h2>Evidence ledger</h2>'
                 '<p>Field checks cover this ledger only. Review the author’s notes separately.</p>'
                 '<pre class="ledger"><code id="memo-ledger">' + _text(lines) + '</code></pre>'
                 '<small>Strict evidence ID</small> <code id="evidence-id">' + info["verified_evidence_sha256"] +
                 '</code>' + report_memo.section(files["narrative.txt"].decode(), info["narrative_sha256"]))
        scope = "Checks apply only to the evidence ledger and field proofs. " + scope
    heading = f"<h2>{headline}</h2>" if intro else f"<h1>{headline}</h1>"
    return f'''{intro}{heading}<div class="metrics">{figures}</div>
<p>{scope}</p><details><summary>Provenance · {pin} · {signature}</summary>
{_fields({"Source ID": result["id"], **refs})}</details>{text}
<nav><input id="query" type="search" aria-label="Search evidence" placeholder="Search fields, values or receipts">
<select id="status" aria-label="Result filter"><option value="">All results</option>{options}</select>
<button id="expand" type="button">Expand proofs</button></nav>
<div id="matches" role="status"></div>{pager}<div id="cards">{''.join(items)}</div>'''


CSS = """
*{box-sizing:border-box}
body{margin:0;background:#f6f7f2;color:#193738;font:16px/1.55 system-ui,sans-serif;overflow-wrap:anywhere}
main,aside,footer{width:min(94%,60rem);margin:auto}
aside{padding:1.45rem 0;border-bottom:1px solid #bdcfca;display:flex;gap:1rem;align-items:center;flex-wrap:wrap}
aside strong{margin-right:auto;letter-spacing:.12em;color:#105c54}
aside strong:before{content:"";display:inline-block;width:1em;height:1em;margin-right:.6em;
background:linear-gradient(132deg,#006c62 46%,transparent 47% 58%,#dd804a 59%);border-radius:35% 0}
h1{font:normal clamp(2.3rem,6vw,4rem)/1.08 Georgia,serif;margin:.58em 0 .45em;letter-spacing:-.04em}
h2,h3,h4{font-size:1rem;margin:0}h2{font-size:1.12rem;flex:1}h4{margin-top:1rem}
small{font:600 .77rem/1.5 system-ui;letter-spacing:.09em;text-transform:uppercase;color:#506b69}
.metrics,.pair{display:grid;grid-template-columns:repeat(4,1fr);gap:2px}
.metrics{background:#16554f;color:#deefea;border-radius:12px;overflow:hidden}
.metrics div{padding:.9rem 1.3rem;font-size:.88rem;border-left:1px solid #ffffff30}
.metrics strong{display:block;font:2.25rem/1.2 Georgia,serif;color:white}
p,footer{color:#40605d}details{padding:.5rem 0}summary{cursor:pointer;color:#105f58;font-weight:600}
summary:hover{text-decoration:underline}
dl,pre{font: .85rem/1.6 monospace;background:#eff3f0;padding:1rem;white-space:pre-wrap;margin:.5rem 0}
dl{display:grid;grid-template-columns:26% auto;gap:.4rem 1rem}dt{font-weight:bold}dd{margin:0}
nav,header,.trust{display:flex;align-items:center;gap:.85rem;flex-wrap:wrap}
nav{margin:1.8rem 0 .5rem}input,select,button{min-width:0;max-width:100%;font:inherit;padding:.57rem .8rem;
background:white;border:1px solid #a4beb8;border-radius:7px;color:inherit}
input{flex:1 1 14rem}button{background:#174f4a;color:white;cursor:pointer}button:disabled{opacity:.5;cursor:default}#pager{margin-top:.6rem}
article{background:#fff;border:1px solid #d4dfda;border-radius:12px;margin:1rem 0;padding:1.25rem}
header{padding-bottom:.85rem;border-bottom:1px solid #dce6df}section{margin-top:1rem}
.pair{grid-template-columns:1fr 1fr;gap:1rem;margin:.75rem 0}
.pair div{padding:.8rem 1rem;border-left:3px solid #9dafa9;background:#f3f5f4}
.pair div+div{background:#e9f4ef;border-color:#338373}
.pair strong{display:block;font-size:1.12rem}
b,#check{font-size:.85rem;padding:.2rem .65rem;border-radius:5px}
.ok{color:#11574e;background:#def1e8}.warn{color:#8f3815;background:#fce6d7}
.practice{padding:1rem 1.25rem;border:1px solid #c7d6cf;border-radius:12px;background:white}
.practice p{margin:.35rem 0 .85rem}#outcome{display:block;margin-top:.6rem}#outcome:empty{display:none}
.prose strong,.prose p{break-after:avoid}.prose{box-decoration-break:clone}
#matches,footer{font-size:.9rem}footer{padding:1rem 0 3rem}.trust{margin-top:1rem}
@media(max-width:600px){.metrics{grid-template-columns:1fr 1fr}.pair,dl{grid-template-columns:1fr}.pair{gap:.4rem}
article{padding:.85rem}nav input{flex-basis:100%}nav button,select{font-size:.9rem}}
@media print{nav,.trust,button{display:none}body,article,.metrics,.metrics strong{background:white;color:black}
header,summary,h3{break-after:avoid}.pair{break-inside:avoid}article{border-radius:0}main,aside,footer{width:100%}}
""" + report_memo.CSS

JS = r"""
'use strict';
const $ = id => document.getElementById(id);
const encode = s => new TextEncoder().encode(s);
const decode = b => new TextDecoder('utf-8',{fatal:true}).decode(b);
function unpack(s){
  if(Uint8Array.fromBase64)return Uint8Array.fromBase64(s);
  const raw=atob(s), out=new Uint8Array(raw.length);
  for(let i=0;i<raw.length;i++)out[i]=raw.charCodeAt(i);
  return out;
}
const hash = async b => Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),
                                   x=>x.toString(16).padStart(2,'0')).join('');
function check(ok){if(!ok)throw Error('invalid evidence')}
const cards = [...document.querySelectorAll('article')];
const texts = cards.map(x=>x.textContent.toLowerCase());
// Large lists are constructed from verified source data, in bounded windows.
// No raw evidence is interpreted as markup.
function el(kind,text,style){
  const x=document.createElement(kind);
  if(text!==undefined)x.textContent=text;
  if(style)x.className=style;
  return x;
}
function pages(sourceDoc){
  const watch=!!sourceDoc.findings, report=!!sourceDoc.report_id || !!sourceDoc.bindings;
  const doc=report?JSON.parse(decode(file('claims.json'))):sourceDoc;
  const data=watch?doc.findings:doc.claims, batch={}, size=50;
  if(!watch)for(const s of ['baseline','current'])batch[s]=JSON.parse(decode(file(s+'.reads.json'))).reads;
  const states=data.map(r=>r.state || r.status), labels=data.map(r=>JSON.stringify(r).toLowerCase());
  const details=(p,label,data)=>{
    const d=el('details');
    d.append(el('summary',label),el('pre',JSON.stringify(data,null,2)));
    p.append(d);
  };
  function render(i){
    const row=data[i], a=el('article'), h=el('header'), state=states[i];
    h.append(el('small',i+1),el('h2',row.field || row.id),
             el('b',state.replaceAll('_',' '),['still_holds','match'].includes(state)?'ok':'warn'));
    a.append(h);
    if(watch){
      if(row.clinvar_changes)a.append(el('p','ClinVar projected differences · '+row.clinvar_changes.join(', ')));
      const pair=el('div',undefined,'pair');
      for(const [field,label] of [['before','Old'],['after','New']]){
        const side=el('div'),v=row[field];
        side.append(el('small',label),el('strong',v==null?'Unavailable':typeof v==='string'?v:JSON.stringify(v)));
        pair.append(side);
      }
      a.append(pair);
      details(a,'Finding · '+row.reason,row);
    }else{
      details(a,'Claim and witnesses',row);
      const seen=new Set(), stack=row.root?[row.root]:[], terms=row.premises?[...row.premises]:[];
      while(stack.length){
        const id=stack.pop();
        if(seen.has(id))continue;
        seen.add(id);
        const node=doc.proof_tree[id];
        stack.push(...node.children);
        terms.push({id,...node});
      }
      for(const term of terms){
        const receipts={};
        for(const s of ['baseline','current']){
          receipts[s]=Object.fromEntries(Object.entries(term[s]||{}).filter(([k])=>k==='receipt'||k.endsWith('_receipt'))
            .map(([,ref])=>[ref,batch[s][ref].selection]));
        }
        details(a,term.field||term.selector?.field||term.operator,{term,receipts});
      }
    }
    return a;
  }
  let matches=[],page=0;
  function show(){
    const start=page*size,end=Math.min(start+size,matches.length);
    $('cards').replaceChildren(...matches.slice(start,end).map(render));
    $('expand').textContent='Expand proofs';
    $('matches').textContent=(end?start+1:0)+'–'+end+' of '+matches.length+' matching · '+data.length+' total';
    $('prev').disabled=!start;
    $('next').disabled=end===matches.length;
  }
  function find(){
    const term=$('query').value.trim().toLowerCase(), status=$('status').value;
    matches=[];
    for(let i=0;i<data.length;i++)if((!status||states[i]===status)&&labels[i].includes(term))matches.push(i);
    page=0;
    show();
  }
  $('query').oninput=$('status').onchange=find;
  $('prev').onclick=()=>{if(page){page--;show()}};
  $('next').onclick=()=>{if((page+1)*size<matches.length){page++;show()}};
  find();
}
function filter(){
  const term=$('query').value.trim().toLowerCase(), status=$('status').value;
  let n=0;
  cards.forEach((el,i)=>{
    el.hidden=!!((status && status!==el.dataset.status)||!texts[i].includes(term));
    if(!el.hidden)n++;
  });
  $('matches').textContent=n+' of '+cards.length+' shown';
}
$('query').oninput=$('status').onchange=filter;
$('expand').onclick=()=>{
  const open=$('expand').textContent==='Expand proofs';
  for(const d of document.querySelectorAll('article details'))d.open=open;
  $('expand').textContent=open?'Collapse proofs':'Expand proofs';
};
let closed=[];
window.addEventListener('beforeprint',()=>{
  closed=[...document.querySelectorAll('details:not([open])')];
  closed.forEach(d=>d.open=true);
});
window.addEventListener('afterprint',()=>closed.forEach(d=>d.open=false));
// Verification only applies to the view we checked. Revoke it if the
// archive, ledger or visible text changes while WebCrypto is running.
let invalid=false;
function failClosed(){
  invalid=true;
  $('review').hidden=true;
  $('check').textContent='Integrity check failed or unavailable. Verify the original files offline.';
  $('check').className='warn';
  if($('outcome'))$('outcome').textContent='';
  for(const id of ['verify','practice'])if($(id))$(id).disabled=true;
}
const observed=new MutationObserver(records=>{
  for(const {target} of records){
    if(target===$('matches')||target===$('expand')||($('pager')&&target===$('cards')))continue;
    failClosed();
    return;
  }
});
for(const id of ['review','archive']){
  observed.observe($(id),{subtree:true,characterData:true,childList:true,attributeFilter:['class','style','id']});
}
for(const section of document.querySelectorAll('.prose,.ledger')){
  observed.observe(section,{subtree:true,characterData:true,childList:true,attributes:true});
}
let source;
const file=name=>unpack(source.files[name]);
async function integrity(){
  source=JSON.parse($('archive').textContent);
  check(await hash(encode($('review').textContent))===source.view);
  const raw=unpack(source.preimage);
  check(await hash(raw)===source.id);
  const meta=JSON.parse(decode(raw));
  const watch=Object.hasOwn(source.files,'audit.json');
  const graph=!watch&&!Object.hasOwn(source.files,'proof.json');
  const signed=JSON.parse(decode(file(watch?'audit.json':graph?'claims.json':'proof.json')));
  const id=watch?'audit_id':graph?'evaluation_id':'report_id';
  check(signed[id]===source.id);
  delete signed[id];
  check(JSON.stringify(signed)===JSON.stringify(meta));
  if(!watch){
    for(const [name,expected] of Object.entries(graph?signed.files_sha256:signed.files))check(await hash(file(name))===expected);
  }
  if(!watch&&!graph&&signed.profile==='annotated_memo'){
    check(signed.narrative_verified===false && signed.machine_grounded===false &&
          signed.scope==='verified_evidence_only' && signed.narrative_sha256===signed.files['narrative.txt']);
    const rawLedger=unpack(source.strict.preimage);
    check(await hash(rawLedger)===signed.verified_evidence_sha256 &&
          $('evidence-id').textContent===signed.verified_evidence_sha256);
    const ledger=JSON.parse(JSON.stringify(signed));
    for(const k of ['profile','verified_evidence_sha256','narrative_sha256','narrative_verified','guarded_symbols'])delete ledger[k];
    ledger.scope='machine_grounded_fields';
    ledger.machine_grounded=true;
    ledger.signer=null;
    delete ledger.files['narrative.txt'];
    ledger.files['report.html']=await hash(unpack(source.strict.html));
    check(JSON.stringify(ledger)===JSON.stringify(JSON.parse(decode(rawLedger))));
    const text=name=>new TextDecoder('utf-8',{fatal:true,ignoreBOM:true}).decode(file(name)).replace(/\r\n?/g,'\n');
    check($('memo-ledger').textContent===text('report.txt') && $('narrative').textContent===text('narrative.txt'));
    check($('memo-ledger').closest('.ledger') && $('narrative').closest('.prose'));
    check(!document.querySelector('.prose[hidden],.prose [hidden],.ledger[hidden],.ledger [hidden]'));
    check(document.querySelector('.prose strong').textContent==='UNVERIFIED PROSE');
    check(document.querySelector('.prose code').textContent==='Narrative SHA-256 · '+signed.narrative_sha256);
  }else check(!$('narrative')&&!$('memo-ledger')&&!source.strict&&!source.files['narrative.txt']);
  check(!invalid);
  return signed;
}
const verified=integrity();
verified.then(signed=>{
  if($('pager'))pages(signed);else filter();
  $('check').textContent=$('narrative')?'Hashes match · prose unverified':'Embedded hashes match';
  $('check').className=$('narrative')||$('practice')?'warn':'ok';
}).catch(failClosed);
"""

# SSHSIG v1. Verify the exact signed proof bytes against an external public key.
SIGN_JS = r"""
function reader(bytes){
  let i=0;
  const take=n=>{check(n>=0 && n<=bytes.length-i);i+=n;return bytes.slice(i-n,i)};
  const number=()=>new DataView(take(4).buffer).getUint32(0);
  return {take,number,field:()=>take(number()),done:()=>check(i===bytes.length)};
}
function field(bytes){
  const prefix=new Uint8Array(4);
  new DataView(prefix.buffer).setUint32(0,bytes.length);
  return [prefix,bytes];
}
const practice=$('practice'), output=$('outcome');
let attempt=0;
(practice||$('verify')).onclick=async()=>{
  const current=++attempt;
  output.className='';
  output.textContent='Checking…';
  try{
    const meta=await verified;
    check(!invalid && current===attempt);
    const watch=Object.hasOwn(source.files,'audit.json'), report=Object.hasOwn(source.files,'proof.json');
    const purpose=watch?'watch':report?'report':'claim-v3', stem=watch?'audit':report?'proof':'claims';
    const name='biomount-claim-'+purpose+'-v1';
    const identity=practice?'biomount-practice':$('principal').value.trim();
    check((!report || identity===meta.signer) && /^[A-Za-z0-9][A-Za-z0-9@._+-]{0,253}$/.test(identity));
    const [algorithm,encoded]=(practice?source.practice_key:$('key').value).trim().split(/\s+/);
    check(algorithm==='ssh-ed25519');
    const text=decode(file(stem+'.sig'));
    const block=/^-----BEGIN SSH SIGNATURE-----\n([A-Za-z0-9+/=\n]+)-----END SSH SIGNATURE-----\n$/.exec(text);
    const r=reader(unpack(block[1]));
    check(decode(r.take(6))==='SSHSIG' && r.number()===1);
    const blob=r.field(), pub=reader(blob);
    check(btoa(String.fromCharCode(...blob))===encoded && decode(pub.field())===algorithm);
    const raw=pub.field(); pub.done(); check(raw.length===32);
    const ns=r.field(),empty=r.field(),hashName=r.field(),algo=decode(hashName);
    check(decode(ns)===name && !empty.length && ['sha256','sha512'].includes(algo));
    const sig=reader(r.field());r.done();
    check(decode(sig.field())===algorithm);
    const signature=sig.field();sig.done();check(signature.length===64);
    const subject=JSON.stringify({identity,namespace:name,sha256:await hash(file(stem+'.json'))},null,2)+'\n';
    const digest=await crypto.subtle.digest(algo==='sha512'?'SHA-512':'SHA-256',encode(subject));
    const payload=await new Blob([encode('SSHSIG'),...field(ns),...field(empty),...field(hashName),...field(new Uint8Array(digest))]).arrayBuffer();
    const key=await crypto.subtle.importKey('raw',raw,'Ed25519',false,['verify']);
    check(await crypto.subtle.verify('Ed25519',key,signature,payload));
    if(invalid||current!==attempt)return;
    if(practice){
      check(watch && meta.demo);
      output.textContent='Signature matches the included practice key. Publisher identity is unverified.';
      output.className='warn';
      return;
    }
    output.textContent='Source signature matches the supplied public key and identity. Verify the HTML file separately.';
    if($('narrative'))output.textContent+=' The prose remains unverified.';
    output.className=$('narrative')?'warn':'ok';
  }catch{
    if(invalid||current!==attempt)return;
    output.textContent='Signature failed or Ed25519 unavailable. Check with OpenSSH.';
    output.className='warn';
  }
};
if(!practice)$('key').oninput=$('principal').oninput=()=>{attempt++;output.textContent=''};
"""


class _Visible(HTMLParser):
    def __init__(self):
        super().__init__()
        self.data = []

    def handle_data(self, data):
        self.data.append(data)


def _b64(raw):
    return b64encode(raw).decode("ascii")


def _page(view, files, preimage, ident, *, strict=None, practice_key=None):
    visible = _Visible()
    visible.feed(view)
    visible.close()
    archive = {"id": ident, "preimage": _b64(preimage), "files": {k: _b64(v) for k, v in files.items()},
               "view": sha256("".join(visible.data).encode()).hexdigest()}
    if strict is not None:
        archive["strict"] = strict
    js, trust = JS, ""
    if any(k.endswith(".sig") for k in files):
        js += SIGN_JS
        trust = """<details><summary>Check the Ed25519 signature locally</summary>
<p>Supply the expected signer and their public key from a trusted source. Never paste a private key.</p>
<div class="trust"><input id="principal" aria-label="Expected signer" placeholder="Expected signer" maxlength="254">
<input id="key" aria-label="Public key" placeholder="ssh-ed25519 AAAA…" maxlength="4096" autocomplete="off">
<button id="verify" type="button">Verify signature</button></div><span role="status" id="outcome"></span></details>"""
        if practice_key is not None:
            _require("audit.sig" in files and "demo" in _json(files["audit.json"]))
            archive["practice_key"] = practice_key
            trust = """<section class="practice"><strong>Practice signature</strong>
<p>Check this historical audit using the included example key. Anyone can create a practice key.
This exercise cannot identify a publisher.</p>
<button id="practice" type="button">Verify practice signature</button>
<span role="status" id="outcome"></span></section>"""
    csp = ("default-src 'none'; base-uri 'none'; form-action 'none'; connect-src 'none'; "
           f"style-src 'sha256-{_b64(sha256(CSS.encode()).digest())}'; "
           f"script-src 'sha256-{_b64(sha256(js.encode()).digest())}'")
    return f'''<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta http-equiv="Content-Security-Policy" content="{csp}">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Biomount · Offline evidence review</title><style>{CSS}</style></head><body>
<aside><strong>BIOMOUNT</strong><small>Offline review</small><span id="check" role="status">Browser check pending</span></aside>
<main>{trust}<div id="review">{view}</div></main>
<footer>Research use only. Keep this file private. Verify its SHA-256 independently before opening.
The browser checks embedded hashes. Authorship requires a separate signature check.</footer>
<div hidden id="archive">{json.dumps(archive, separators=(",", ":"))}</div><script>{js}</script></body></html>'''.encode()


def _build(args):
    _require(bool(args.identity) == bool(args.allowed_signers or args.key)
             and bool(args.rules) == bool(args.workspace or args.baseline)
             and bool(args.baseline) == bool(args.current)
             and (args.rules or not (args.table or args.template or args.citations)))
    files = _load(args.directory)
    watch = "audit.json" in files
    graph = not watch and "proof.json" not in files
    purpose, stem = ("watch", "audit") if watch else ("claim-v3", "claims") if graph else ("report", "proof")
    body, sig = stem + ".json", stem + ".sig"
    info = _json(files[body])
    key = "audit_id" if watch else "evaluation_id" if graph else "report_id"
    preimage = _id(info, key)
    strict = None
    _require(args.expect is None or args.expect == info[key])
    if watch:
        _require(not args.rules)
        doc, receipts, rows = info, {}, _audit(info)
    elif graph:
        doc, receipts, rows = info, _graph(args, {k: files[k] for k in GRAPH}, info), info["claims"]
    else:
        _require(not args.key)
        doc, receipts, strict = _bundle(args, files, info)
        rows = doc["claims"]
    if (watch or graph) and args.allowed_signers:
        _require(args.directory.resolve() not in args.allowed_signers.resolve().parents)
        _read(args.allowed_signers, 1 << 20)
        claim_signing.verify(purpose, files[body], args.identity, args.allowed_signers, files[sig])
    if args.key:
        _require(sig not in files and args.directory.resolve() not in args.key.resolve().parents)
        files[sig] = claim_signing.sign(purpose, files[body], args.identity, args.key)
    result = {"format": "biomount.report-browser.v1", "source": purpose,
              "id": info[key], "items": len(rows), "pinned": args.expect is not None, "replayed": bool(args.rules),
              "signature": "verified" if args.allowed_signers else "created" if args.key else
                           "unchecked" if sig in files else "unsigned"}
    if "narrative.txt" in files:
        result.update(profile=report_memo.PROFILE, narrative_verified=False,
                      verified_evidence_sha256=info["verified_evidence_sha256"], narrative_sha256=info["narrative_sha256"])
    data = _page(_view(info, doc, result, files, receipts), files, preimage, info[key], strict=strict)
    _require(len(data) <= 384 << 20)
    out = args.out
    _require(out.suffix.lower() == ".html" and args.directory.resolve() not in out.resolve().parents)
    _private_output(out)
    out.parent.mkdir(parents=True, mode=0o700, exist_ok=True)
    with os.fdopen(os.open(out, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600), "wb") as dst:
        dst.write(data)
    return {**result, "sha256": sha256(data).hexdigest()}


def _parser():
    parser = argparse.ArgumentParser(prog="bm report", allow_abbrev=False, description=__doc__)
    parser.add_argument("action", choices=["build"])
    parser.add_argument("directory", type=Path)
    parser.add_argument("--out", required=True, type=Path, help="new private .html file")
    parser.add_argument("--expect", help="independently pinned report, evaluation or audit ID")
    parser.add_argument("--identity", help="expected OpenSSH signer")
    signing = parser.add_mutually_exclusive_group()
    signing.add_argument("--allowed-signers", type=Path, help="trusted file outside the report")
    signing.add_argument("--key", type=Path, help="embed a signature for a watch audit or standalone graph")
    parser.add_argument("--citations", type=Path, help="trusted versioned VCV archives for replay")
    parser.add_argument("--rules", type=Path, help="replay using trusted rules and frozen evidence")
    src = parser.add_mutually_exclusive_group()
    src.add_argument("--workspace", type=Path)
    src.add_argument("--baseline", type=Path)
    parser.add_argument("--current", type=Path)
    layout = parser.add_mutually_exclusive_group()
    layout.add_argument("--template", type=Path)
    layout.add_argument("--table", action="store_true")
    return parser


def watch_page(directory, output, expected):
    """Use the same bounded reader and integrity checks as a separate report build."""
    return _build(_parser().parse_args(["build", str(directory), "--out", str(output), "--expect", expected]))


def command(argv):
    args = _parser().parse_args(argv)
    try:
        with policy.mount("offline"):
            result = _build(args)
    except (ValueError, OSError, KeyError, TypeError, OverflowError, RecursionError, IndexError, AttributeError):
        print('{"error":"invalid_report_browser_input_or_output"}', file=sys.stderr)
        return 2
    print(json.dumps(result))
    return 0
