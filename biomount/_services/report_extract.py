"""Conservative suggestions from prose. A span is an address, never an endorsement."""

import re
from functools import lru_cache

from . import predicate_core
from .snapshots import digest

# This is an explicit, open-world policy. Other labels (including VUS) remain unknown.
PATHOGENIC_GROUP = [
    ["Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"],
    ["Benign", "Likely benign", "Benign/Likely benign"],
    [
        "Conflicting classifications of pathogenicity",
        "Conflicting interpretations of pathogenicity",
        "Conflicting classifications of pathogenicity; other",
        "Conflicting classifications of pathogenicity; risk factor",
        "Conflicting interpretations of pathogenicity, other",
        "Conflicting interpretations of pathogenicity, risk factor",
    ],
]
LABELS = {x.lower(): x for group in PATHOGENIC_GROUP for x in group}
LABELS.update(
    {
        "uncertain significance": "Uncertain significance",
        "vus": "Uncertain significance",
        "致病": "Pathogenic",
        "可能致病": "Likely pathogenic",
        "良性": "Benign",
        "可能良性": "Likely benign",
        "意义不明确": "Uncertain significance",
    }
)
FIELDS = {
    "padj": "padj",
    "adjusted p-value": "padj",
    "adjusted p": "padj",
    "pvalue": "pvalue",
    "p-value": "pvalue",
    "fdr": "FDR",
    "q_value": "q_value",
    "log2fc": "log2FoldChange",
    "log2foldchange": "log2FoldChange",
    "log2 fold change": "log2FoldChange",
    "af": "AF",
    "info.af": "AF",
    "allele frequency": "AF",
    "stars": "stars",
    "review stars": "stars",
    "reviewstars": "stars",
    "星级": "stars",
    "submitters": "submitters",
    "donors": "donors",
    "an": "AN",
    "basemean": "baseMean",
}
_PROB = {"padj", "pvalue", "FDR", "AF", "q_value"}
_OPS = {
    "=": "==",
    "≠": "!=",
    "≤": "<=",
    "≥": ">=",
    "at least": ">=",
    "at most": "<=",
    "below": "<",
    "above": ">",
    "less than": "<",
    "fewer than": "<",
    "greater than": ">",
    "more than": ">",
    "小于等于": "<=",
    "大于等于": ">=",
    "至少": ">=",
    "至多": "<=",
    "不低于": ">=",
    "不高于": "<=",
    "低于": "<",
    "高于": ">",
    "小于": "<",
    "大于": ">",
    "等于": "==",
}
_NUMBER = r"[-+]?(?:[0-9]{1,32}(?:\.[0-9]{1,32})?|\.[0-9]{1,32})(?:[eE][-+]?[0-9]{1,3})?"
_LEFT, _END = r"(?<![a-zA-Z0-9_.-])", r"(?![a-zA-Z0-9_/-]|\.[a-zA-Z0-9])"
_OP = r"(==|!=|<=|>=|<|>|" + "|".join(_OPS) + ")"

_MEASURES = {
    **FIELDS,
    "p": "pvalue",
    "p value": "pvalue",
    "adjusted p value": "padj",
    "log2 fold-change": "log2FoldChange",
    "log₂fc": "log2FoldChange",
    "log2(fc)": "log2FoldChange",
    "q-value": "q_value",
}
_COMPARISONS = {
    **_OPS,
    "不小于": ">=",
    "不大于": "<=",
    "不等于": "!=",
    "not greater than": "<=",
    "not less than": ">=",
    "not above": "<=",
    "not below": ">=",
    "not <": ">=",
    "not >": "<=",
    "not >=": "<",
    "not <=": ">",
    "≈": "==",
    "~": "==",
    "约为": "==",
}


def _numeric(fields, op):
    return re.compile(
        _LEFT
        + "("
        + "|".join(map(re.escape, fields))
        + r")\s*(?:is\s+)?"
        + op
        + r"(?:为)?\s*("
        + _NUMBER
        + r")(?:[ \t]*([%％]))?(?![ \t]*[%％/]|,[0-9])"
        + _END,
        re.IGNORECASE,
    )


_NUMERIC = _numeric(FIELDS, _OP)
_COMPARISON = r"(==|!=|<=|>=|<|>|" + "|".join(map(re.escape, _COMPARISONS)) + ")"
_MEASURE = _numeric(_MEASURES, _COMPARISON)


@lru_cache(maxsize=32)
def vocabulary(custom=()):
    """Restrict additional predicates to names declared by this review's source mappings."""
    if not custom:
        return _MEASURE, _MEASURES
    fields = dict(_MEASURES, **{name: name for name, _, _ in custom})
    return _numeric(fields, _COMPARISON), fields


_COUNT = r"([0-4]|zero|one|two|three|four|[零一二两三四])"
_STARS = re.compile(_LEFT + _OP + r"(?:为)?\s*" + _COUNT + r"\s*(?:(?:review )?stars?|颗?星)" + _END, re.IGNORECASE)
_RATING = re.compile(
    _LEFT + r"(?:has|had|rated)\s+(?:a\s+)?" + _COUNT + r"(?:\s+(?:review )?stars?|-star (?:review )?rating)" + _END,
    re.IGNORECASE,
)
_SET = re.compile(_LEFT + r"(?:ClinicalSignificance|CLNSIG|ClinVar)\s+(?:in|∈)\s*\{([^{}]{1,512})\}", re.IGNORECASE)
_GROUP = ("P/LP", "pathogenic or likely pathogenic", "致病或可能致病")
_ATTRIBUTION = (
    r"(?:classifies|classified|reports|reported|lists|listed)\s+"
    r"(?:VCV[0-9]{9,12}(?:\.[0-9]+)?|(?:AlleleID|VariationID)\s*[:=#]?\s*[1-9][0-9]*|rs[1-9][0-9]*)\s+as\b"
)
_LABEL = re.compile(
    r"(?:[:：]\s*|(?:为|属于)\s*|"
    + _LEFT
    + r"(?:(?:ClinicalSignificance|CLNSIG|ClinVar|classification|classified as|分类|"
    + _ATTRIBUTION
    + ")"
    r"\s*(==|!=|=|:|：|is\b|为)?\s*|(?:is|was)\s+))[\"'“]?"
    r"(" + "|".join(map(re.escape, sorted([*LABELS, *_GROUP], key=len, reverse=True))) + r")[\"'”]?" + _END,
    re.IGNORECASE,
)
_UNSAFE = re.compile(
    r"\b(?:not|no|neither|never|if|unless|either|or|versus|vs|except|possibly|may|might|could|without|"
    r"whether|cannot|failed to|hypothetical|suppose|assuming|unlikely)\b|n['’]t\b|~~|<del\b"
    r"|[?？]|并非|不是|不再|如果|或者|可能是|不能|尚未|没有|未能|假设|若|不满足|未达到|不支持"
    r"|\band (?:likely )?(?:pathogenic|benign)\b",
    re.IGNORECASE,
)
_ID = re.compile(
    _LEFT + r"(?:(AlleleID|VariationID)\s*[:=#]?\s*([1-9][0-9]{0,15})|"
    r"(VCV[0-9]{9,12}(?:\.[0-9]+)?)|(rs[1-9][0-9]*)|"
    r"((?:ENS[A-Z]*G)[0-9]{6,}(?:\.[0-9]+)?)|"
    r"(gene(?:_id)?|symbol|id|基因)\s*[:：=]\s*([a-zA-Z0-9_-]+(?:\.[a-zA-Z0-9_-]+)*))" + _END,
    re.IGNORECASE,
)
_SITE = re.compile(
    _LEFT + r"(?:(GRCh3[78])[: ])?(?:chr)?([1-9]|1[0-9]|2[0-2]|X|Y|MT)[:-]([1-9][0-9]{0,8})"
    r"[-: ]([ACGT]{1,200})[->]([ACGT]{1,200})" + _END
)
_SYMBOL = re.compile(_LEFT + r"[A-Z][A-Z0-9_-]{1,31}" + _END)
_BREAK = re.compile(r"[。！？；]|[?!;](?=\s|$)|(?<!\s)\.(?=\s|$)")
_MARKUP = re.compile(r"`|\*\*|__")
# An underscore is part of an identifier. Delimiters within a token cannot be removed safely.
_SCOPED_MARKDOWN = re.compile(r"(?<![a-zA-Z0-9_.-])(?:`|\*\*)|(?:`|\*\*)(?![a-zA-Z0-9_.-])|(?<=\])\([^()\s]+\)")
MAX_REPORT, MAX_ITEMS = 1 << 20, 8192


_TABLE_KEYS = {
    "alleleid": "AlleleID",
    "allele id": "AlleleID",
    "variationid": "VariationID",
    "variation id": "VariationID",
    "vcv": "VCV",
    "rsid": "rsID",
    "variant": "variant",
    "位点": "variant",
    "gene": "gene",
    "symbol": "gene",
    "gene symbol": "gene",
    "genesymbol": "gene",
    "基因": "gene",
    "gene id": "gene_id",
    "gene_id": "gene_id",
    "id": "id",
}
_TABLE_LABELS = {"clnsig", "clinicalsignificance", "clinical significance", "classification", "分类"}


def _cells(line):
    return [part.strip() for part in line.strip().removeprefix("|").removesuffix("|").split("|")]


_DIRECTION_HEADINGS = {"direction", "regulation", "方向", "调控方向"}


def _header(line, separator, n, *, legacy=False, scoped=False, custom=()):
    """Recognize a narrow subset of pipe tables, with a real Markdown delimiter row."""
    if "|" not in separator or len(line) > 4096 or len(separator) > 4096:
        return None
    headings, bars = _cells(line), _cells(separator)
    if len(headings) != len(bars) or not all(re.fullmatch(r":?-{3,}:?", bar) for bar in bars):
        return None
    fields = [plain(cell, scoped=scoped).lower().lstrip("#") for cell in headings]
    keys = [i for i, field in enumerate(fields) if field in _TABLE_KEYS]
    measures = FIELDS if legacy else vocabulary(custom)[1]
    columns = [i for i, field in enumerate(fields) if field in measures or field in _TABLE_LABELS]
    if not keys or not columns and (legacy or not _DIRECTION_HEADINGS.intersection(fields)):
        return None
    return {
        "header_line": n,
        "header_sha256": digest(line.encode()),
        "headings": headings,
        "fields": fields,
        "keys": keys,
        "columns": columns,
    }


def _stops(line, legacy):
    depth, offset = 0, 0
    for m in _BREAK.finditer(line):
        if not legacy:
            part = line[offset : m.start()]
            depth += part.count("(") + part.count("（") - part.count(")") - part.count("）")
            offset = m.end()
            if m[0] in ";；" and depth > 0:
                continue
            if m[0] == "." and line[max(0, m.start() - 2) : m.end()].lower() == "vs.":
                continue
        yield m.end()
        depth = 0
    yield len(line)


def spans(raw, *, legacy=False, scoped=False, custom=()):
    """Keep exact source slices and one-based line/column addresses (Unicode code points)."""
    if not raw or len(raw) > MAX_REPORT or b"\0" in raw:
        raise ValueError("expected a nonempty UTF-8 report of at most 1 MiB")
    lines = raw.decode("utf-8-sig").splitlines()
    front, fence, comment = lines[0].strip() == "---" if lines else False, "", False
    paragraph, blank, table = 0, True, None
    for n, line in enumerate(lines, 1):
        stripped = line.strip()
        if "|" not in stripped or stripped.startswith(("<!--", "~~~", "```", "#")) or line.startswith(("    ", "\t")):
            table = None
        if stripped and blank:
            paragraph += 1
        blank = not stripped
        if front:
            front = n == 1 or stripped not in ("---", "...")
            continue
        if fence:
            if stripped.startswith(fence) and not stripped.strip(fence[0]):
                fence = ""
            continue
        if comment or "<!--" in line:
            table = None
            comment = line.rfind("-->") < line.rfind("<!--") if "<!--" in line else "-->" not in line
            continue
        marker = re.match(r"`{3,}|~{3,}", stripped)
        if marker:
            fence = marker[0]
            continue
        if (
            not stripped
            or re.match(r"^#{1,6}\s|^[-|: \t=]+$|^\[[^]]+\]:\s", stripped)
            or line.startswith(("    ", "\t"))
        ):
            continue
        if table:
            if n == table["header_line"] + 1:
                continue
            if len(stripped) > 4096:
                raise ValueError(f"report row exceeds 4096 characters at line {n}")
            yield {
                "paragraph": paragraph,
                "line": n,
                "column": len(line) - len(line.lstrip()) + 1,
                "text": stripped,
                "sha256": digest(stripped.encode()),
                "table": table,
            }
            continue
        if "|" in stripped and n < len(lines):
            table = _header(line, lines[n], n, legacy=legacy, scoped=scoped, custom=custom)
            if table:
                continue
        start = 0
        for stop in _stops(line, legacy):
            fragment = line[start:stop]
            column = start + len(fragment) - len(fragment.lstrip()) + 1
            text, start = fragment.strip(), stop
            if not text:
                continue
            if len(text) > 4096:
                raise ValueError(f"report span exceeds 4096 characters at line {n}")
            yield {"paragraph": paragraph, "line": n, "column": column, "text": text, "sha256": digest(text.encode())}


def selectors(text, symbols, assembly):
    found = []
    for m in _ID.finditer(text):
        if m[1]:
            found.append(("AlleleID" if m[1].lower() == "alleleid" else "VariationID", m[2]))
        elif m[3]:
            found.append(("VCV", m[3].upper()))
        elif m[4]:
            found.append(("rsID", m[4].lower()))
        elif m[5]:
            found.append(("gene_id", m[5]))
        else:
            key = {"id": "id", "gene_id": "gene_id"}.get(m[6].lower(), "gene")
            found.append((key, m[7]))
    for m in _SITE.finditer(text):
        ref = m[1] or assembly
        if not ref:
            return [], "assembly_required"
        if assembly and ref != assembly:
            return [], "assembly_mismatch"
        found.append(("variant", ref + ":" + "-".join(m.groups()[1:])))
    if not found:
        found = [
            ("gene", m[0])
            for m in _SYMBOL.finditer(text)
            if (symbols is None or m[0] in symbols) and m[0].lower() not in FIELDS
        ]
    unique = list(dict.fromkeys(found))
    return unique, "multiple_identifiers" if len(unique) > 1 else None if unique else "no_identifier"


def _count(value):
    if value.isdigit():
        return int(value)
    if len(value) == 1:
        return "零一二三四".index(value.replace("两", "二"))
    return ["zero", "one", "two", "three", "four"].index(value.lower())


def _tests(text, *, locate=False, custom=()):
    def pos(match):
        return match.span() if locate else match.start()

    numeric_ops = set()
    pattern, fields, ops = (*vocabulary(custom), _COMPARISONS) if locate else (_NUMERIC, FIELDS, _OPS)
    for m in pattern.finditer(text):
        numeric_ops.add(m.start(2))
        field, op, number, pct = m.groups()
        # Unicode case-insensitive matching accepts lookalikes outside our vocabulary.
        if field.lower() not in fields or op.lower() not in ops and op not in ("==", "!=", "<=", ">=", "<", ">"):
            yield pos(m), None, "unrecognized_comparison"
            continue
        field = fields[field.lower()]
        try:
            number = predicate_core.parse_float(number)
            probability = field in _PROB or any(field == name and kind == "probability" for name, kind, _ in custom)
            if pct:
                if not probability or number and not number / 100:
                    raise ValueError
                number /= 100
            if (
                abs(number) >= 2**53
                or probability
                and not 0 <= number <= 1
                or field == "stars"
                and not (number.is_integer() and 0 <= number <= 4)
            ):
                raise ValueError
        except ValueError:
            yield pos(m), None, "invalid_threshold"
            continue
        yield pos(m), (field, ops.get(op.lower(), op), number), None
    for m in _STARS.finditer(text):
        op = m[1].lower()
        if m.start(1) not in numeric_ops:
            yield pos(m), ("stars", _OPS.get(op, op), _count(m[2])), None
    for m in _RATING.finditer(text):
        yield pos(m), ("stars", "==", _count(m[1])), None
    for m in _SET.finditer(text):
        names = [LABELS.get(x.strip().strip("\"'").lower()) for x in m[1].split(",")]
        if not all(names) or len(names) != len(set(names)):
            yield pos(m), None, "unclear_label_policy"
        else:
            yield pos(m), ("ClinicalSignificance", "in", names), None
    for m in _LABEL.finditer(text):
        label = m[2].lower()
        if label in ("p/lp", *_GROUP[1:]):
            if m[1] in ("!=", "==", "="):
                yield pos(m), None, "unclear_label_policy"
            else:
                yield pos(m), ("ClinicalSignificance", "labels", PATHOGENIC_GROUP), None
        elif label in LABELS:
            yield pos(m), ("ClinicalSignificance", "!=" if m[1] == "!=" else "==", LABELS[label]), None
        else:
            yield pos(m), None, "unclear_label_policy"


def plain(text, *, scoped=False):
    """Ignore Markdown link destinations, keeping visible labels."""
    if scoped:
        return _SCOPED_MARKDOWN.sub("", text)
    return _MARKUP.sub("", re.sub(r"\]\([^()\s]+\)", "]", text))


def _table_key(span, assembly, *, scoped=False, custom=()):
    h = span["table"]
    cells = _cells(span["text"])
    if len(cells) != len(h["fields"]) or "\\|" in span["text"]:
        return [], "malformed_table_row"
    if len(h["keys"]) != 1:
        return [], "multiple_identifiers"
    columns = [vocabulary(custom)[1].get(h["fields"][i], "ClinicalSignificance") for i in h["columns"]]
    if len(columns) != len(set(columns)):
        return [], "ambiguous_table_header"
    (i,) = h["keys"]
    key, value = _TABLE_KEYS[h["fields"][i]], plain(cells[i], scoped=scoped)
    if key in ("AlleleID", "VariationID") and re.fullmatch("[1-9][0-9]{0,15}", value):
        return [(key, value)], None
    if key in ("id", "gene", "gene_id") and re.fullmatch(r"[a-zA-Z0-9_-]+(?:\.[a-zA-Z0-9_-]+)*", value):
        return [(key, value)], None
    if (key == "variant" and _SITE.fullmatch(value)) or (key in ("rsID", "VCV") and _ID.fullmatch(value)):
        found, issue = selectors(value, set(), assembly)
        if issue or found[0][0] == key:
            return found, issue
    return [], "no_identifier"


def _legacy_table_tests(span):
    h = span["table"]
    cells = _cells(span["text"])
    for i in h["columns"]:
        field, raw = h["fields"][i], plain(cells[i])
        if field in _TABLE_LABELS:
            match = _LABEL.fullmatch("ClinicalSignificance is " + raw)
        else:
            op = "==" if re.fullmatch(_NUMBER + r"(?:\s*[%％])?", raw) else ""
            match = _NUMERIC.fullmatch(field + " " + op + raw)
        if not match:
            yield i, None, "unclear_table_value"
            continue
        _, test, issue = next(_tests(match[0]))
        yield i, test, issue


def extract(
    raw, symbols, assembly, *, legacy=False, frames=None, scoped=False, markers=None, custom=(), track_direction=False
):
    from . import report_language, report_scope, report_symbols

    items = []
    marked = report_symbols.locations(markers)
    for span in spans(raw, legacy=legacy, scoped=scoped, custom=custom):
        marker = marked.get((span["line"], span["column"]))
        parsed = report_symbols.mark(span, marker)
        text = plain(parsed["text"], scoped=scoped)
        table = span.get("table")
        if table:
            ids, issue = _table_key(span, assembly, scoped=scoped, custom=custom)
            tests = [(None, None, issue)] if issue else []
            if legacy and not issue:
                tests = list(_legacy_table_tests(span))
        else:
            if scoped:
                text = report_scope.mask(text)
            ids, issue = selectors(text, symbols, assembly)
            tests = sorted(_tests(text, locate=not legacy, custom=custom), key=lambda x: x[0])
        if not legacy:
            tests, frame = report_language.parse(parsed, ids, tests, scoped=scoped, custom=custom)
            if marker:
                report_symbols.restore(frame, span["text"])
            if scoped:
                scope, problem = report_scope.coordinates(frame)
                issue = problem or issue
            if frames is not None:
                frames.append(frame)
        elif _UNSAFE.search(re.sub("pathogenic or likely pathogenic", "", text, flags=re.IGNORECASE)):
            tests = [(None, None, "check_context")]
        for index, (pos, test, reason) in enumerate(tests or [(None, None, "no_explicit_rule")]):
            address = span
            if table:
                receipt = {k: table[k] for k in ("header_line", "header_sha256")}
                if pos is not None:
                    receipt.update(column=pos + 1, heading=table["headings"][pos])
                address = dict(span, table=receipt)
            item = {
                "id": f"R{len(items) + 1:04}",
                "span": address,
                "selectors": ids,
                "issue": reason or issue,
                "test": test,
            }
            if scoped:
                item.update(scope=scope, scope_issue=problem)
            if track_direction and scoped and test and test[0] == "log2FoldChange":
                pieces = [part for part in frame["parts"] if part.get("index") == index]
                direction = next((part for part in pieces if part["role"] == "direction"), None)
                if direction:
                    item["direction"] = direction
                    item["implicit_direction"] = not any(p["role"] == "predicate" for p in pieces)
            if marker:
                item["marker"] = marker
            items.append(item)
            if len(items) > MAX_ITEMS:
                raise ValueError("too many report checks (limit 8192)")
    if not items:
        raise ValueError("no reviewable prose found in the report")
    return items
