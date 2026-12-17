"""Authenticate controlled sentences against freshly compiled public evidence."""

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


def cite(compiler, key):
    """Return all current measurements and authenticated subject/value pairs."""
    info, rows = _compile(compiler, key)
    return {"text": "".join(row["text"] + "\n" for row in rows), "citations": rows,
            "rules_sha256": info["rules_sha256"], "report_id": info["report_id"],
            "evaluation_id": info["evaluation_id"]}


def _issues(line, number):
    masked = _TOKEN.sub(" ", unicodedata.normalize("NFKC", line))
    matches = list(_ENTITY.finditer(masked))
    # Return locations and kinds only. Never echo untrusted prose in a CI log.
    return {"line": number, "entities": len(matches), "kinds": sorted({match.lastgroup for match in matches})}


def verify_report(compiler, key, text):
    """Check full lines so a true number cannot be moved to a different subject."""
    if type(text) is not str or len(text.encode()) > LIMIT:
        raise Refusal("invalid_template_size")
    info, rows = _compile(compiler, key)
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


def grounded(compiler, key):
    """Wrap sync or async text producers. The trusted host supplies the verifier."""
    def check(text):
        verdict = verify_report(compiler, key, text)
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


def main(argv):
    mode, *rest = argv
    issuing = mode == "cite"
    parser = argparse.ArgumentParser(prog="bm cite" if issuing else "bm verify --grounded", allow_abbrev=False)
    parser.add_argument("--rules", type=Path, required=True)
    parser.add_argument("--workspace", type=Path)
    parser.add_argument("--baseline", type=Path)
    parser.add_argument("--current", type=Path)
    parser.add_argument("--key", type=Path, required=True, help="Private file with 32 random bytes or 64 hex digits")
    if issuing:
        parser.add_argument("--json", action="store_true", help="Include field locators and proof identifiers")
    else:
        parser.add_argument("report", help="UTF-8 text produced by bm cite, or - for stdin")
    args = parser.parse_args(rest)
    try:
        key = _read(args.key, 66)
        if re.fullmatch(rb"[0-9a-fA-F]{64}(?:\r?\n)?", key):
            key = bytes.fromhex(key.decode("ascii"))
        compiler = ReportCompiler(args.rules, workspace=Workspace(args.workspace) if args.workspace else None,
                                  baseline=args.baseline, current=args.current)
        if issuing:
            result = cite(compiler, key)
            if args.json:
                print(json.dumps(result))
            else:
                sys.stdout.buffer.write(result["text"].encode())
            return 0
        raw = sys.stdin.buffer.read(LIMIT + 1) if args.report == "-" else _read(Path(args.report), LIMIT)
        verdict = verify_report(compiler, key, raw.decode("utf-8"))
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
