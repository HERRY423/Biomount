"""Authenticate controlled sentences or typed prose spans against fresh public evidence."""

import argparse
from functools import wraps
import hashlib
import hmac
import inspect
import json
from pathlib import Path
import re
import sys
import unicodedata

from .report import ANCHORED_NOTICE, LIMIT, Refusal, ReportCompiler, _field_label
from .workspace import Workspace

# These patterns only localize failures. A missed word cannot turn a failure
# into a pass. Acceptance requires exact authenticated sentences for every term.
_TOKEN = re.compile(r"⟦bm:[0-9a-f]{64}⟧")
_ENTITY = re.compile(
    r"(?P<variant>(?:[VRS]CV|rs)\d+(?:\.\d+)?|ga4gh:VA\.[\w-]+|[cgmpnr]\.\w+[>\w]*)"
    r"|(?P<identifier>HGNC:\d+|[A-Z][A-Z\d-]{1,62}\b)"
    r"|(?P<significance>(?i:\b[pq](?:[ -]?value)?\s*[<=>≤≥]+\s*)[+-]?(?:\d+\.?\d*|\.\d+)(?:[Ee][+-]?\d+)?)"
    r"|(?P<number>[+-]?(?:\d+\.?\d*|\.\d+)(?:[Ee][+-]?\d+)?%?)"
    r"|(?P<classification>(?i:\b(?:likely[ -])?(?:pathogenic|benign|uncertain significance|vus)\b|致病|良性))"
)


def _token(key, report_id, binding):
    # The proof digest commits both snapshots, all premises, both sets of
    # receipts, renderings and the rule graph. The slot disambiguates roles.
    payload = ("biomount-grounded-write\0" + report_id + "\0" + binding["slot"]).encode()
    return "⟦bm:" + hmac.digest(key, payload, "sha256").hex() + "⟧"


def _compile(compiler, key):
    if type(key) is not bytes or len(key) != 32:
        raise Refusal("expected_32_byte_key")
    parts = []
    for claim, rule in compiler.rules.items():
        for index, term in enumerate(rule["all"], 1):
            slot = "{{bio:" + claim + "#" + str(index) + ":"
            parts.append(slot + "entity}} " + _field_label(term) + " " + slot + term["field"] + ":current}}.\n")
    info, _ = compiler.render("".join(parts), anchored=True)
    rows = []
    bindings = iter(info["bindings"])
    for subject, value in zip(bindings, bindings):
        label = _field_label(value["predicate"])
        if any(not part.isprintable() or "⟦" in part or "⟧" in part or not part.strip()
               for part in (subject["rendered"], label, value["rendered"])):
            raise Refusal("invalid_receipt_display")
        entity = subject["rendered"] + _token(key, info["report_id"], subject)
        actual = value["rendered"] + _token(key, info["report_id"], value)
        rows.append({"text": f"{entity} {label} {actual}.", "id": value["claim_id"],
                     "premise": value["premise"], "field": value["field"], "status": value["status"],
                     "sources": value["evidence"]["current"]})
    if not rows or len(rows) * 2 != len(info["bindings"]):
        raise Refusal("incomplete_citation")
    if sum(len(row["text"].encode()) + 1 for row in rows) > LIMIT:
        raise Refusal("invalid_template_size")
    return info, rows


# Compatibility verifier for explicitly requested legacy authenticated spans.
# Declarative reports use living_report.Template without these lexical restrictions.
_SPAN = re.compile(r"⟦[^⟦⟧\r\n]*⟧")
_SIGNAL = re.compile(
    r"(?i:(?<![a-z])(?:af|or|hr|rr|log2?fc|fdr|[npq](?:[ -]?value)?)\s*[<>=≤≥:]+"
    r"\s*(?:[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?%?)?"
    r"|(?<![a-z])(?:now_supported|now_false|now_falsified|lost_evidence|still_holds|baseline_false|undetermined|conflicting|retracted|"
    r"conflicted|falsified|supported|"
    r"pathogenic|benign|vus|uncertain significance|statistically significant)(?![a-z])"
    r"|致病|良性|意义未明|已撤稿|显著[上下]调|已获支持|已失效|证据冲突|\b(?:no|not|never|without)\b(?=\s*$))"
    r"|(?P<symbol>(?<![a-zA-Z])[A-Z][A-Z0-9-]+(?![a-zA-Z]))"
    r"|(?:\d+\.?\d*|\.\d+)(?:[Ee][+-]?\d+)?%?|[⟦⟧]|&(?:#|[a-zA-Z]+;)|<[/!a-zA-Z]|[\u200b-\u200f\u202a-\u202e\u2060-\u206f]"
)
_ACRONYMS = {"RNA", "DNA", "MCP", "VCF", "TSV", "CSV", "QC", "ID", "BCR", "AI", "PCR"}


def _span(key, report, ref, role, value):
    if any(c in value for c in "⟦⟧|<>\r\n") or not value.isprintable():
        raise Refusal("invalid_receipt_display")
    data = "\0".join(("biomount-prose", report, ref, role, value))
    tag = hmac.digest(key, data.encode(), "sha256").hex()
    return f"⟦{role}:{ref}:{tag}│{value}⟧"


def _spans(key, report, ref, subject, value, decision):
    return [_span(key, report, ref, role, display) for role, display in
            (("id", subject), ("val", value), ("claim", decision))]


def _slots(key, report, ref, spans, before, after):
    return {**dict(zip(("id", "val", "claim"), spans)),
            "before": _span(key, report, ref, "before", "baseline · " + before),
            "after": _span(key, report, ref, "after", "current · " + after)}


def _prose_rows(info, rows, key):
    for row, subject in zip(rows, info["bindings"][::2]):
        ref = f'{row["id"]}#{row["premise"]}'
        before, after = (subject["values"][side] for side in ("baseline", "current"))
        label = _field_label(subject["predicate"])
        tokens = _spans(key, info["report_id"], ref, subject["rendered"],
                        f"{label} (baseline → current) {before} → {after}", row["id"] + " = " + row["status"])
        slots = _slots(key, info["report_id"], ref, tokens, f"{label} {before}", f"{label} {after}")
        row.update(ref=ref, spans=tokens, slots=slots, text=" ".join(tokens) + ".")


def session_cite(review, key, name=None):
    """Issue one group per leaf. A signed gap describes unavailable data, never a measurement."""
    from . import execution, session_review
    if type(key) is not bytes or len(key) != 32:
        raise Refusal("expected_32_byte_key")
    review = session_review.load(review.path, review.pin)
    review.public()
    pin = review.statement()
    report = execution.digest([pin, review.pin, name])
    if name is not None and (not isinstance(name, str) or name not in review.rows):
        raise Refusal("unknown_claim")
    rows = []
    size = 0
    for ident in ([name] if name is not None else review.rows):
        decision = review.rows[ident]
        for i, k in enumerate(review.leaves(ident), 1):
            item = review.facts[k]
            ref = f"{ident}#{i}"
            parts, ids, before, after = [], [], [], []
            for a, b in zip(item["baseline"]["observations"], item["current"]["observations"]):
                ids.append(b["handle"] + " " + (b["path"][0] if "key" in b else b["tool"]))
                field = b.get("column") or ".".join(map(str, b["path"]))
                old, new = ("missing" if obs["actual"] is None else str(obs["actual"]) for obs in (a, b))
                parts.append(f"{field} {old} → {new}")
                before.append(f"{field} {old}")
                after.append(f"{field} {new}")
            if "posterior" in item["current"]:
                parts.append(f'posterior {item["current"]["posterior"]}')
            if "effect" in item["current"]:
                current = item["current"]
                parts.append(f'pooled effect {current["effect"]}, I² {current["i2_percent"]}%')
            label = f'{ident} = {decision["current"]} ({decision["event"]})'
            tokens = _spans(key, report, ref, ", ".join(ids), ", ".join(parts), label)
            for side, values in (("baseline", before), ("current", after)):
                for stat in ("effect", "i2_percent", "posterior"):
                    if stat in item[side]:
                        values.append(f"{stat} {item[side][stat]}")
            slots = _slots(key, report, ref, tokens, ", ".join(before), ", ".join(after))
            text = " ".join(tokens) + "."
            size += len(text.encode()) + 1
            if size > LIMIT:
                raise Refusal("invalid_template_size")
            rows.append(dict(id=ident, premise=i, ref=ref, spans=tokens, slots=slots, text=text, sources=item,
                             rule=review.config["nodes"][k], status=decision["current"]))
    return {"text": "".join(row["text"] + "\n" for row in rows), "citations": rows, "report_id": report,
            "statement_sha256": pin, "lock_sha256": review.pin, "radar_sha256": review.radar["radar_sha256"]}


def session_verify(review, key, text, name=None):
    if not isinstance(text, str) or len(text.encode()) > LIMIT:
        raise Refusal("invalid_template_size")
    draft = session_cite(review, key, name)
    rows = draft.pop("citations")
    draft.pop("text")
    result = _check_prose(text, rows)
    rate = result["grounded_entities"] / result["total_entities"]
    return {**result, **draft, "grounding_coverage": rate, "text_sha256": hashlib.sha256(text.encode()).hexdigest()}


def repair(citations, text):
    """Expand only exact host-issued locators, then verify the entire document."""
    if not isinstance(text, str) or len(text.encode()) > LIMIT:
        raise Refusal("invalid_template_size")
    by_ref = {f'{r["id"]}#{r["premise"]}': r for r in citations["citations"]}
    size = len(text.encode())
    def expand(match):
        nonlocal size
        row = by_ref.get(match[2])
        value = (row["text"] if match[1] == "cite" else row["slots"].get(match[1])) if row else None
        if not value:
            raise Refusal("unknown_premise", match.start())
        size += len(value.encode()) - len(match[0].encode())
        if size > LIMIT:
            raise Refusal("invalid_template_size")
        return value
    return re.sub(r"\{\{(cite|id|val|before|after|claim):([^{}\n]{1,115})\}\}", expand, text)


_EXTRA = re.compile(
    r"(?i:(?<![a-z])(?:log(?:2)?foldchange|padj|odds ratio|hazard ratio|p[- ]?adj)\b"
    r"|(?<![a-z])(?:pathogenicity|withdrawn|unsupported|contradicted|significant|non[- ]?significant|"
    r"confirmed|refuted|validated|unverified|unresolved|likely pathogenic|not supported)(?![a-z])"
    r"|(?<![a-z])(?:no|not|never|without|isn't|wasn't|cannot|can't|unlikely)(?![a-z])"
    r"|(?:未获支持|不支持|无冲突|未解决|已证实|已证伪|已验证|有显著|无显著|存在冲突|"
    r"已撤回|不确定意义|撤稿|证据不足|不成立|不是|并非|不再|否认|否定|未能|没有|并未|"
    r"统计显著|统计学意义|上调|下调|阳性|阴性|支持|冲突|证伪|未决|不确定性变异)"
    r"|(?:样本量|比值比|风险比|等位基因频率|[pq]值)\s*[=:<>≥≤为]|[一二三四五六七八九十百千万零〇两]{1,12}(?:例|倍|星|名供体|个百分点)"
    r"|⟦|⟧|\{\{|\}\}|%(?:[a-f0-9]{2})|\[[^\]]*\]\()"
)
_WORD = re.compile(r"(?<![a-zA-Z])[a-zA-Z][a-zA-Z0-9-]{1,62}(?![a-zA-Z])")
_ROLE_ORDER = (("id", "val", "claim"), ("id", "before", "after", "claim"))


def _known_names(rows):
    """Also recognize case variants of symbols explicitly present on the cited records."""
    names = set()
    for row in rows:
        ref = row["spans"][0].partition("│")[2][:-1]
        names.update(re.findall(r"(?<![a-zA-Z])[A-Z][A-Z0-9-]{1,62}(?![a-zA-Z])", ref))
        obs = row.get("sources", {}).get("current", {}) if isinstance(row.get("sources"), dict) else {}
        if isinstance(obs, dict):
            for item in obs.get("observations", []):
                fields = [*item.get("identity", {}).values()]
                if item.get("column", "").lower() in ("symbol", "gene", "gene_symbol", "hgnc_symbol"):
                    fields.append(item.get("actual"))
                names.update(v.upper() for v in fields if isinstance(v, str) and _WORD.fullmatch(v))
    return names - _ACRONYMS


def _signals(raw, known):
    # Keep a map to original Unicode code points even for expanded ligatures
    # and compatibility digits. Scan a second time after Markdown decorations.
    folded, positions = [], []
    for i, char in enumerate(raw):
        mapped = unicodedata.normalize("NFKC", char)
        folded.extend(mapped)
        positions.extend([i] * len(mapped))
    text = "".join(folded)
    marks = set()
    for attempt in range(2):
        for m in _SIGNAL.finditer(text):
            if m["symbol"] not in _ACRONYMS:
                marks.add(positions[m.start()])
        marks.update(positions[m.start()] for m in _EXTRA.finditer(text))
        if known:
            marks.update(positions[m.start()] for m in _WORD.finditer(text) if m[0].upper() in known)
        if attempt or not any(c in text for c in "*_`~\\"):
            break
        keep = [i for i, c in enumerate(text) if c not in "*_`~\\"]
        positions = [positions[i] for i in keep]
        text = "".join(text[i] for i in keep)
    return sorted(marks)


def _catalog_digest(rows):
    # A renderer needs exactly the source cards checked with these slots.
    return hashlib.sha256(json.dumps(rows, sort_keys=True, ensure_ascii=False,
                                     allow_nan=False, separators=(",", ":")).encode()).hexdigest()


def _check_prose(text, rows):
    # Slots may be separated by prose or table separators. A group is confined
    # to one premise, one line, and one of two complete orders.
    issued = {token: (i, role) for i, row in enumerate(rows) for role, token in row["slots"].items()}
    known = _known_names(rows)
    seen, failures, rejected = set(), [], set()
    hypotheses = authenticated = errors = 0
    for number, line in enumerate(text.replace("\r\n", "\n").split("\n"), 1):
        def reject(column, kind, repair):
            nonlocal errors
            errors += 1
            rejected.add(number)
            if len(failures) < 32:
                failures.append(dict(line=number, column=column, kind=kind, repair=repair))

        hidden = next((i for i, c in enumerate(line) if c != "\t" and
                       (unicodedata.category(c) in ("Cf", "Cc", "Zl", "Zp", "Cs") or c in "\u034f\ufe0f")), None)
        if hidden is not None:
            reject(hidden + 1, "control", "remove_hidden_characters")
            continue
        hyp = re.fullmatch(r"⟦hyp:untested\|([^⟦⟧<>]+)⟧", line)
        if hyp and hyp[1].strip() and "{{" not in hyp[1] and "}}" not in hyp[1]:
            hypotheses += 1
            continue
        cursor, group, roles = 0, None, ()
        for token in [*_SPAN.finditer(line), None]:
            end = token.start() if token else len(line)
            literal = line[cursor:end]
            if token is not None and (re.search(r"[\w-]$", unicodedata.normalize("NFKC", literal), re.ASCII)
                                      or re.match(r"[a-zA-Z0-9_]", unicodedata.normalize("NFKC", line[token.end():token.end()+1]))):
                reject(end + 1, "boundary", "separate_span_from_identifier")
            for start in _signals(literal, known):
                reject(cursor + start + 1, "unbound", "cite_or_isolate_hypothesis")
            if token is None:
                break
            cursor = token.end()
            i, role = issued.get(token[0], (None, None))
            step = roles + (role,)
            if (i is None or i in seen or group is not None and i != group
                    or not any(order[:len(step)] == step for order in _ROLE_ORDER)):
                reject(end + 1, "wrong_slot", "restore_slots_from_same_premise_in_order")
                continue
            roles, group = step, i
            if roles in _ROLE_ORDER:
                authenticated += len(roles)
                seen.add(group)
                roles, group = (), None
        if roles:
            reject(len(line) + 1, "incomplete", "keep_premise_together")
    missing = len(rows) - len(seen)
    if missing and len(failures) < 32:
        failures.append(dict(kind="missing", repair="restore_missing_premises", count=missing,
                             placeholders=["{{cite:" + row["ref"] + "}}" for i, row in enumerate(rows)
                                           if i not in seen][:8]))
    return {"verified": not missing and errors == 0, "narrative_verified": False,
            "grounded_entities": authenticated,
            "citations_sha256": _catalog_digest(rows),
            "total_entities": authenticated + 3 * missing + errors, "issues": failures,
            "missing_premises": missing, "rejected_lines": len(rejected), "issue_count": errors + int(bool(missing)),
            "hypotheses": hypotheses, "scope": "authenticated_spans",
            "notice": "Only authenticated spans are checked. Interpretations and hypotheses require human review."}


def cite(compiler, key, *, prose=False):
    """Return all current measurements and authenticated subject/value pairs."""
    info, rows = _compile(compiler, key)
    if prose:
        _prose_rows(info, rows, key)
        if sum(len(row["text"].encode()) + 1 for row in rows) > LIMIT:
            raise Refusal("invalid_template_size")
    return {"text": "".join(row["text"] + "\n" for row in rows), "citations": rows,
            "rules_sha256": info["rules_sha256"], "report_id": info["report_id"],
            "evaluation_id": info["evaluation_id"]}


def _issues(line, number):
    masked = _TOKEN.sub(" ", unicodedata.normalize("NFKC", line))
    matches = list(_ENTITY.finditer(masked))
    # Return locations and kinds only. Never echo untrusted prose in a CI log.
    return {"line": number, "entities": len(matches), "kinds": sorted({match.lastgroup for match in matches})}


def verify_report(compiler, key, text, *, prose=False):
    """Require full lines by default. The prose profile authenticates groups of typed spans."""
    if type(text) is not str or len(text.encode()) > LIMIT:
        raise Refusal("invalid_template_size")
    info, rows = _compile(compiler, key)
    if prose:
        _prose_rows(info, rows, key)
        result = _check_prose(text, rows)
        return {**result, "grounding_coverage": result["grounded_entities"] / result["total_entities"],
                "text_sha256": hashlib.sha256(text.encode()).hexdigest(),
                **{k: info[k] for k in ("report_id", "evaluation_id", "coverage")}}
    remaining = {row["text"]: row for row in rows}
    failures = []
    for n, line in enumerate(text.replace("\r\n", "\n").split("\n"), 1):
        if line and remaining.pop(line, None) is None:
            failures.append(_issues(line, n))
    grounded = 2 * (len(rows) - len(remaining))
    # Each missing premise owes both subject and value. Additional unbound
    # entities and unsupported prose are also charged against the gate.
    missing = max(2 * len(remaining), sum(max(1, issue["entities"]) for issue in failures))
    total = grounded + missing
    return {"verified": missing == 0, "grounded_entities": grounded, "total_entities": total,
            "grounding_coverage": grounded / total, "missing_premises": len(remaining),
            "rejected_lines": len(failures), "issues": failures[:32], "report_id": info["report_id"],
            "evaluation_id": info["evaluation_id"], "coverage": info["coverage"],
            "text_sha256": hashlib.sha256(text.encode()).hexdigest(), "scope": info["scope"], "notice": ANCHORED_NOTICE}


def grounded(compiler, key, *, prose=False):
    """Wrap sync or async text producers. The trusted host supplies the verifier."""
    def check(text):
        verdict = verify_report(compiler, key, text, prose=prose)
        if not verdict["verified"]:
            raise Refusal("unbound_report", grounding_coverage=verdict["grounding_coverage"])
        return text

    def decorate(fn):
        if inspect.iscoroutinefunction(fn):
            @wraps(fn)
            async def check_async(*args, **kwargs):
                return check(await fn(*args, **kwargs))
            return check_async

        @wraps(fn)
        def check_sync(*args, **kwargs):
            return check(fn(*args, **kwargs))
        return check_sync
    return decorate


def _read(path, limit):
    if not path.is_file():
        raise Refusal("expected_regular_file")
    with path.open("rb") as src:
        return src.read(limit + 1)


def main(argv, *, compiler=None):
    mode, *rest = argv
    issuing = mode == "cite"
    parser = argparse.ArgumentParser(prog="bm cite" if issuing else "bm verify --grounded", allow_abbrev=False)
    parser.add_argument("--rules", type=Path, required=compiler is None)
    parser.add_argument("--claim", help="choose one named session claim")
    parser.add_argument("--prose", action="store_true", help="Authenticate typed spans inside Markdown")
    parser.add_argument("--workspace", type=Path)
    parser.add_argument("--baseline", type=Path)
    parser.add_argument("--current", type=Path)
    parser.add_argument("--key", type=Path, required=True, help="Private file with 32 random bytes or 64 hex digits")
    if issuing:
        parser.add_argument("--json", action="store_true", help="Include field locators and proof identifiers")
    else:
        parser.add_argument("--html", type=Path, help="new linked HTML review, only after successful verification")
        parser.add_argument("--pdf", type=Path, help="new linked PDF via optional local WeasyPrint")
        parser.add_argument("--repair", type=Path, help="expand explicit cite placeholders into a new verified draft")
        parser.add_argument("report", help="UTF-8 text produced by bm cite, or - for stdin")
    args = parser.parse_args(rest)
    try:
        if compiler is not None and any((args.rules, args.baseline, args.current, args.workspace)):
            raise Refusal("locked_inputs_cannot_be_overridden")
        key = _read(args.key, 66)
        if re.fullmatch(rb"[0-9a-fA-F]{64}(?:\r?\n)?", key):
            key = bytes.fromhex(key.decode("ascii"))
        compiler = compiler or ReportCompiler(args.rules, workspace=Workspace(args.workspace) if args.workspace else None,
                                  baseline=args.baseline, current=args.current)
        from .session_review import Review
        session = isinstance(compiler, Review)
        if session and not args.prose or args.claim is not None and not session:
            raise Refusal("named_session_requires_prose")
        def issue():
            if session:
                return session_cite(compiler, key, args.claim)
            return cite(compiler, key, prose=args.prose)
        if issuing:
            result = issue()
            if args.json:
                print(json.dumps(result))
            else:
                sys.stdout.buffer.write(result["text"].encode())
            return 0
        raw = sys.stdin.buffer.read(LIMIT + 1) if args.report == "-" else _read(Path(args.report), LIMIT)
        text = raw.decode("utf-8")
        if (args.repair or args.html or args.pdf) and not args.prose:
            raise Refusal("prose_required")
        if args.repair:
            text = repair(issue(), text)
        verdict = (session_verify(compiler, key, text, args.claim) if session else
                   verify_report(compiler, key, text, prose=args.prose))
        if verdict["verified"] and (args.repair or args.html or args.pdf):
            from . import prose_page
            paths = [path for path in (args.repair, args.html, args.pdf) if path]
            if (len({p.resolve() for p in paths}) != len(paths) or
                    any(p.exists() or p.is_symlink() or not p.parent.is_dir() for p in paths)):
                raise Refusal("choose_new_output_paths")
            for path in paths:
                prose_page._private_output(path)
            html = prose_page.render(issue(), text, verdict) if args.html or args.pdf else None
            pdf = prose_page.pdf(html) if args.pdf else None
            for path, content in ((args.repair, text), (args.html, html), (args.pdf, pdf)):
                if path:
                    prose_page.write(path, content)
        print(json.dumps(verdict))
        return 0 if verdict["verified"] else 1
    except (ValueError, KeyError, TypeError, OSError, OverflowError) as exc:
        issue = exc.issue if isinstance(exc, Refusal) else {"code": "evidence_unavailable"}
        print(json.dumps(issue), file=sys.stderr)
        return 2


# Upper bounds for model-facing JSON. The host keeps the complete tool response.
TOKEN_BUDGETS = {
    **dict.fromkeys(("gene_lookup", "gene_search", "protein_lookup", "gnomad_constraint", "structure_search",
                     "compound_lookup", "literature_path", "spatial_autocorrelation", "draft_claim", "watch_check"), 1536),
    **dict.fromkeys(("protein_sequence", "region_sequence", "variant_normalize", "variant_annotate", "clinvar_search",
                     "gnomad_variant", "pathways", "pubmed_search", "literature_network", "literature_paper",
                     "literature_export", "spatial_qc", "spatial_spots", "spatial_neighbors", "spatial_expression",
                     "rna_qc", "rna_expression", "scrna_cells", "scrna_composition", "rna_differential",
                     "pathway_enrichment"), 3072),
    **dict.fromkeys(("list_claims", "evaluate_claims", "report_template", "verify_report"), 4096),
}


def agent_view(name, response, *, pointer=None, expect=None):
    """Compact full structuredContent locally. Resolve drill-downs only against the pinned response."""
    from . import execution, tool_views
    from .discovery import at

    if name not in TOKEN_BUDGETS or not isinstance(response, dict) or response.get("isError"):
        raise Refusal("expected_tool_success")
    data = response.get("structuredContent")
    if not isinstance(data, dict):
        raise Refusal("expected_structured_content")
    pin = execution.digest([name, data])
    if (pointer is not None or expect is not None) and expect != pin:
        raise Refusal("expected_response_digest")
    budget = TOKEN_BUDGETS[name]
    result = {"response_sha256": pin, "token_budget": budget}
    if data.get("contains_sample_data"):
        result["contains_sample_data"] = True
    if pointer is not None:
        result.update(pointer=pointer, value=at(data, pointer))
    else:
        # Only advertise locators that exist on the retained original object.
        pointers = ["/" + k.replace("~", "~0").replace("/", "~1") for k in data]
        if name in tool_views.SUMMARY_FIELDS and data.get("view") != "compact" and "mime_type" not in data:
            summary = tool_views.compact(name, data, data["provenance"], None)["summary"]
        else:
            summary = {k: v for k, v in data.items() if type(v) in (str, int, float, bool) and len(str(v)) <= 96}
        result.update(pointers=pointers, summary=summary)

    def encode():
        return json.dumps(result, ensure_ascii=False, allow_nan=False, separators=(",", ":"))

    # UTF-8 bytes conservatively upper-bound tokens for byte-level BPEs.
    if pointer is None and len(encode().encode()) > budget:
        result.update(summary={}, omitted=True)
    raw = encode()
    if len(raw.encode()) > budget:
        raise Refusal("context_budget_exceeded", token_budget=budget)
    return raw
