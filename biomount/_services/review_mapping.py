"""Contracts for numeric evidence. A column number always addresses the original table."""

import re
from decimal import Decimal, InvalidOperation

from . import execution, predicate_core, report_extract, report_scope

OPS = ("==", "!=", "<", "<=", ">", ">=", "between")
KEYS = ("gene", "gene_id", "id")
SCOPE = frozenset(report_scope.TABLE.values())
MEASURES = {
    "log2FoldChange": ("number", "log2"),
    "baseMean": ("number", ""),
    "pvalue": ("probability", "1"),
    "padj": ("probability", "1"),
    "FDR": ("probability", "1"),
    "q_value": ("probability", "1"),
    "AF": ("probability", "1"),
    "donors": ("count", "donors"),
    "submitters": ("count", "submitters"),
    "AN": ("count", "alleles"),
}
_RESERVED = (
    set(report_extract._MEASURES)
    | set(report_extract._TABLE_KEYS)
    | set(report_scope.TABLE)
    | set(report_extract._TABLE_LABELS)
    | set(report_extract._DIRECTION_HEADINGS)
    | {
        "allele",
        "rsid",
        "vcv",
        "variant",
        "assembly",
        "chromosome",
        "symbol",
        "and",
        "or",
        "not",
        "group",
        "name",
        "key",
        "source",
        "line",
        "row",
        "value",
        "number",
        "nan",
        "inf",
    }
)
_UNIT = re.compile(r"[A-Za-z0-9µμ][A-Za-z0-9µμ._/+^-]{0,39}")
_UNIT_SUFFIX = re.compile(
    r"\s*\[([^\[\]]{1,40})\]\s*$|\s*\((mg/mL|ng/mL|mg/L|mg|mL|µg|μg|ng|nM|µM|μM|mM|TPM|RPKM|FPKM|CPM|counts?|genes|bp|kb|kbp|Mb|Mbp|reads|cells|nt|aa|%)\)\s*$"
)
_KEY_NAMES = {
    "gene": "gene",
    "genes": "gene",
    "symbol": "gene",
    "genesymbol": "gene",
    "genename": "gene",
    "name": "gene",
    "externalgenename": "gene",
    "geneid": "gene_id",
    "ensemblid": "gene_id",
    "ensemblgeneid": "gene_id",
    "id": "id",
    "identifier": "id",
    "ensembl": "gene_id",
    "unigeneid": "gene_id",
    "circrnaid": "gene_id",
    "mirna": "gene",
    "mirnas": "gene",
    "accid": "id",
    "upregulategene": "gene",
    "downregulategene": "gene",
}
_MEASURE_NAMES = {
    "log2foldchange": "log2FoldChange",
    "log2foldchangenormalized": "log2FoldChange",
    "log2fc": "log2FoldChange",
    "foldchangelog2fc": "log2FoldChange",
    "log₂fc": "log2FoldChange",
    "p": "pvalue",
    "pvalue": "pvalue",
    "pval": "pvalue",
    "adjpval": "padj",
    "adjustedpvalue": "padj",
    "pvalueadjusted": "padj",
    "adjustedp": "padj",
    "padj": "padj",
    "padjust": "padj",
    "padjusted": "padj",
    "fdrpvalue": "FDR",
    "qvalue": "q_value",
    "fdr": "FDR",
    "fdrfalsediscoveryrate": "FDR",
    "falsediscoveryrate": "FDR",
    "bhfdr": "FDR",
    "basemean": "baseMean",
    "donors": "donors",
    "submitters": "submitters",
}
_MISSING = {"", "na", "n/a", "nan", "null", "."}


def header(path):
    """Identify exact aliases only. A named comparison remains an assumption for the author."""
    raw = " ".join(path[-1].split())
    unit = _UNIT_SUFFIX.search(raw)
    label = raw[: unit.start()].rstrip() if unit else raw
    suffix = (unit[1] or unit[2]) if unit else ""
    scope = report_scope.header(label.replace(" ", "_").replace("-", "_"))
    flat = re.sub(r"[ _().-]", "", label.lstrip("#").lower())
    if flat == "stage":
        scope = "timepoint"
    group = tuple(" ".join(s.split()) for s in path[:-1])
    role = _KEY_NAMES.get(flat) or (scope if scope in SCOPE else None)
    if not role:
        role = _MEASURE_NAMES.get(flat)
        numbered = re.fullmatch(r"([a-z]+[0-9]?[a-z]+)([0-9]{1,3})", flat)
        if not role and numbered and numbered[1] in _MEASURE_NAMES:
            role = _MEASURE_NAMES[numbered[1]]
            group = (*group, numbered[2])
        if not role and re.fullmatch(r"q[- _]?value\s*\(Benjamini [^()]{1,100}\)", label, re.IGNORECASE):
            role = "q_value"
        if not role:
            match = re.fullmatch(r"(.+?)\s*\(([^()]+)\)", label)
            if match and (
                "/" in match[2] or "_vs_" in match[2].lower() or _PAIR.fullmatch(match[2]) or _TIME.fullmatch(match[2])
            ):
                role = _MEASURE_NAMES.get(re.sub(r"[ _().-]", "", match[1].lower()))
                if role:
                    group = (*group, match[2].replace("_vs_", " vs "))
    return role, suffix, group


def headings(table):
    """Split horizontally repeated key/effect/statistic blocks. Adjacent key aliases stay together."""
    info = [header(path) for path in table.headers]
    starts = [i for i, (role, _, _) in enumerate(info) if role in KEYS]
    ends = [*starts[1:], len(info)]
    if len(starts) > 1:
        sets = [{role for role, _, _ in info[a:b] if role in MEASURES} for a, b in zip(starts, ends)]
        if sets[0] and all(fields == sets[0] for fields in sets):
            for start, end in zip(starts, ends):
                for pos in range(start, end):
                    role, unit, block = info[pos]
                    if role in MEASURES or role in KEYS:
                        info[pos] = (role, unit, (f"Column {start + 1}", *block))
    return info


_TOKEN = r"[A-Za-z0-9][A-Za-z0-9_.+-]{0,49}"
_PAIR = re.compile(
    rf"({_TOKEN})(?:\s+(?:vs\.?|versus|relative to|compared (?:with|to))\s+|/)({_TOKEN})", re.IGNORECASE
)
# Time labels are opaque and case-sensitive when matched. No unit conversion or date inference.
_TIME = re.compile(
    r"(?:(?:year|month|week|day|hour|minute|timepoint|visit|time point) [0-9]{1,4}|[0-9]{1,4} ?(?:h|min|days?|hours?|weeks?)|T[0-9]{1,3})",
    re.IGNORECASE,
)
_METHODS = re.compile(r"(?<![\w-])(?:DESeq2|edgeR|limma(?:-voom)?|Cuffdiff|Wald test|t-test)(?![\w-])")


def direction_columns(table):
    """A printed direction is a cross-check, never a replacement for a measured fold change."""
    labels = {
        "direction",
        "regulation",
        "directionofchange",
        "regulationdirection",
        "expressiondirection",
        "expressionchange",
        "方向",
        "调控方向",
    }
    # Limit the match to whole headings. Longer labels can refer to a different entity.
    for left, right in (("up", "down"), ("down", "up")):
        for separator in ("/", "or"):
            pair = left + separator + right
            labels.add(pair)
            labels.add(f"regulation({pair})")
            for ending in ("regulated", "regulation"):
                labels.add(pair + ending)
                labels.add(left + ending + separator + right + ending)
    labels.update(("上调/下调", "下调/上调"))
    return [
        i
        for i, path in enumerate(table.headers, 1)
        if re.sub(r"[\s_-]", "", path[-1].casefold().replace("／", "/")) in labels
    ]


def sign_convention(label, value):
    """Classify the printed pair without assuming either sign convention is authoritative."""
    word = re.sub(r"[\s_-]", "", label.casefold())
    if word in ("up", "upregulated", "upregulation", "上调"):
        up = True
    elif word in ("down", "downregulated", "downregulation", "下调"):
        up = False
    else:
        return None
    if not value or value is False or len(value) > 500:
        return None
    raw = _normalize(value)
    if not predicate_core._DECIMAL(raw):
        return None
    try:
        number = Decimal(raw)
    except InvalidOperation:
        return None
    if not number:
        return None
    return "positive_is_up" if (number > 0) == up else "negative_is_up"


def check_direction(table):
    """Flag polarity language for review. Never infer a sign reversal from a keyword."""
    text = " ".join((table.caption + " " + table.notes).casefold().split())
    return bool(
        re.search(
            r"\b(?:negative|positive)\b.{0,120}(?:up[ -]?regulat|down[ -]?regulat|higher|lower|increas|decreas)"
            r"|(?:up[ -]?regulat|down[ -]?regulat).{0,120}\b(?:negative|positive)\b"
            r"|(?:负值|正值).{0,60}(?:上调|下调)",
            text,
        )
    )


def context_options(table, group):
    """Offer only literal, ordered coordinates. Require confirmation before binding them."""
    text = f"{table.caption} {table.notes}"
    choices = {}
    pairs = [match for part in group if (match := _PAIR.fullmatch(part))]
    if not pairs:
        # Parentheses bound the two names. Do not guess the boundaries of noun phrases in prose.
        pairs = [m for part in re.findall(r"\(([^()]{1,130})\)", table.caption) if (m := _PAIR.fullmatch(part))]
    if len(pairs) == 1 and pairs[0][1] != pairs[0][2]:
        choices["contrast"] = f"{pairs[0][1]} vs {pairs[0][2]}"
    if (
        len(group) == 1
        and not _PAIR.fullmatch(group[0])
        and not group[0].startswith("Column ")
        and not group[0].isdigit()
    ):
        choices["timepoint" if _TIME.fullmatch(group[0]) else "condition"] = group[0]
    methods = set(_METHODS.findall(text + " " + " ".join(group)))
    if len(methods) == 1:
        choices["method"] = next(iter(methods))
    return choices


def condition_labels(info):
    """Possible author-confirmed labels for one heading. Never normalize a claim at lookup time."""
    labels = {}
    for group in {g for _, _, g in info if len(g) == 1}:
        title = group[0]
        if not title or title.startswith("Column ") or _TIME.fullmatch(title):
            continue
        names = {title}
        pair = _PAIR.fullmatch(title)
        if pair:
            # No abbreviation of the group names and no reversal of a comparison.
            names.update((f"{pair[1]}vs{pair[2]}", f"{pair[1]}_vs_{pair[2]}", f"{pair[1]} vs {pair[2]}"))
        elif title.isdigit():
            names.add("comparison" + title)
        elif not re.search(r"\b(?:vs|versus|relative|compared)\b|/|_vs_", title, re.IGNORECASE):
            words = re.findall(r"[^\W_]+", title)
            if words and len(words[0]) >= 4:
                first = words[0].lower()
                names.add(first)
                if len(words) > 1:
                    names.add(first + words[-1])
        for name in names:
            if len(name) <= 100 and name.isprintable() and name.lower() not in _MISSING:
                labels.setdefault(name, set()).add(group)
    return {name: next(iter(groups)) for name, groups in labels.items() if len(groups) == 1}


def _column(value, width):
    if type(value) is not int or not 1 <= value <= width:
        raise ValueError("choose a one-based source column")
    return value


def _field(name, spec, transposed):
    keys = {"row", "label"} if transposed else {"column"}
    if not isinstance(spec, dict) or set(spec) - {"grouping"} != keys | {"type", "unit", "operators"}:
        raise ValueError("declare each measure's location, type, unit and operators")
    kind, unit, ops = (spec[k] for k in ("type", "unit", "operators"))
    if (
        kind not in ("count", "number", "probability")
        or not isinstance(unit, str)
        or not _UNIT.fullmatch(unit)
        or kind == "probability"
        and unit != "1"
        or not isinstance(ops, list)
        or not ops
        or any(op not in OPS for op in ops)
        or len(set(ops)) != len(ops)
        or "between" in ops
        and kind == "count"
    ):
        raise ValueError("invalid measure type, unit or operator list")
    if "grouping" in spec and (kind != "count" or spec["grouping"] not in (",", "space")):
        raise ValueError("choose comma or space groups of three for counts")
    if name in MEASURES:
        expected, fixed = MEASURES[name]
        if kind != expected or fixed and unit != fixed:
            raise ValueError("incompatible built-in type or unit")
    elif not isinstance(name, str) or not re.fullmatch("[a-z][a-z0-9_]{0,47}", name) or name in _RESERVED:
        raise ValueError("expected a new lower-case measure name which does not override a reserved term")


def _genes_as_count(spec, heading, role):
    """'Genes' can be a list of identifiers or a count. Require an explicit, typed declaration."""
    field = spec["fields"].get(role)
    return (
        spec["confirmed"]
        and heading.strip().lstrip("#").strip().casefold() == "genes"
        and field
        and field["type"] == "count"
        and field["unit"] == "genes"
        and (role == "gene_count" or role.endswith("_gene_count"))
    )


def validate(spec, table):
    if (
        not isinstance(spec, dict)
        or set(spec) - {"where", "decimal", "context", "direction", "skip_invalid_keys", "required_condition"}
        != {"table", "confirmed", "key", "scope", "fields"}
        or type(spec["confirmed"]) is not bool
        or spec["table"] != table.name
    ):
        raise ValueError("invalid table selection")
    key, scope, fields = spec["key"], spec["scope"], spec["fields"]
    if (
        not isinstance(key, dict)
        or key.get("role") not in KEYS
        or not isinstance(scope, dict)
        or set(scope) - SCOPE
        or not isinstance(fields, dict)
        or not 1 <= len(fields) <= 32
    ):
        raise ValueError("choose a unique key, known scope columns and 1–32 numeric measures")
    if "skip_invalid_keys" in spec and (
        spec["skip_invalid_keys"] is not True or not spec["confirmed"] or "labels" in key
    ):
        raise ValueError("explicitly confirm exclusion of unreadable keys")
    if table.header_rows and table.header_rows[0] != 1 and not spec["confirmed"]:
        raise ValueError("confirm the worksheet header row")
    if "direction" in spec:
        if (
            not spec["confirmed"]
            or "log2FoldChange" not in fields
            or spec["direction"] not in ("negative_is_up", "positive_is_up", "numeric_only")
        ):
            raise ValueError("confirm the sign convention for log2 fold change")
    elif "log2FoldChange" in fields and check_direction(table):
        raise ValueError("the table describes a sign convention. Confirm direction explicitly")
    width = len(table.headers)
    info = headings(table)
    if "decimal" in spec and (spec["decimal"] != "," or not spec["confirmed"]):
        raise ValueError("confirm decimal comma notation explicitly")
    where = spec.get("where", {})
    if (
        not isinstance(where, dict)
        or where.keys() - scope.keys()
        or where
        and not spec["confirmed"]
        or any(
            not isinstance(value, str)
            or len(value) > 256
            or value.lower() in _MISSING
            or not report_scope.expected(role, value)
            or role == "unit"
            for role, value in where.items()
        )
    ):
        raise ValueError("confirm exact values for selected study coordinates")
    transposed = "labels" in key
    for name, field in fields.items():
        _field(name, field, transposed)
        if "grouping" in field and (not spec["confirmed"] or field["grouping"] == spec.get("decimal")):
            raise ValueError("confirm digit grouping distinct from the decimal mark")
    if transposed:
        labels = key["labels"]
        if (
            table.merged
            or "context" in spec
            or "required_condition" in spec
            or not spec["confirmed"]
            or set(key) != {"role", "labels"}
            or scope
            or len(fields) != 1
            or not isinstance(labels, dict)
            or not labels
            or any(
                not isinstance(k, str) or not re.fullmatch("[1-9][0-9]{0,3}", k) or not 2 <= int(k) <= width
                for k in labels
            )
            or any(
                not isinstance(v, str) or not re.fullmatch(r"[A-Za-z0-9_-]+(?:\.[A-Za-z0-9_-]+)*", v) or len(v) > 256
                for v in labels.values()
            )
            or len(set(labels.values())) != len(labels)
        ):
            raise ValueError("confirm distinct labels for the columns of a single named measurement row")
        field = next(iter(fields.values()))
        if (
            type(field["row"]) is not int
            or not 1 <= field["row"] <= 1_000_001
            or not isinstance(field["label"], str)
            or not field["label"].strip()
            or len(field["label"]) > 512
        ):
            raise ValueError("declare the measurement row number and exact first-cell label")
        recognized, unit, _ = header([field["label"]])
        if recognized and recognized not in fields or unit and unit != field["unit"]:
            raise ValueError("measurement conflicts with the original row name or unit")
        return
    if "normalize" in key and (
        key["normalize"] != "ensembl_spacing" or key["role"] != "gene_id" or not spec["confirmed"]
    ):
        raise ValueError("confirm Ensembl spacing only on a gene_id key")
    if set(key) - {"normalize"} != {"role", "column"}:
        raise ValueError("expected key role and column")
    roles = [key["role"], *scope, *fields]
    coords = [key["column"], *scope.values(), *(f["column"] for f in fields.values())]
    locations = [_column(n, width) for n in coords]
    if len(set(locations)) != len(locations):
        raise ValueError("a physical column cannot supply two roles")
    assigned = dict(zip(locations, roles))
    if any(assigned.get(n) in (*KEYS, *fields) for n in table.merged):
        raise ValueError("merged body cells cannot supply a key or numeric measure")
    for n, (known, unit, _) in enumerate(info, 1):
        role = assigned.get(n)
        if known == "group" and role == "contrast" and spec["confirmed"]:
            continue
        if known in SCOPE and role != known:
            raise ValueError("retain every recognized scope column")
        if (
            role
            and known
            and known != role
            and not (known in KEYS and role in KEYS)
            and not (known == "gene" and _genes_as_count(spec, table.headers[n - 1][-1], role))
        ):
            raise ValueError("mapping conflicts with a recognized column role")
        if role in fields and unit and fields[role]["unit"] != unit:
            raise ValueError("declared unit conflicts with the original heading")
    groups = {info[f["column"] - 1][2] for f in fields.values()} - {()}
    key_group = info[key["column"] - 1][2]
    if key_group and key_group[0].startswith("Column ") and any(g[0] != key_group[0] for g in groups):
        raise ValueError("key and measurements refer to different comparison blocks")
    if len(groups) > 1:
        raise ValueError("choose measurements from a single comparison block")
    if groups and not spec["confirmed"]:
        raise ValueError("confirm the selected comparison block")
    choices = context_options(table, next(iter(groups), ()))
    context = spec.get("context", {})
    if (
        not isinstance(context, dict)
        or context
        and not spec["confirmed"]
        or context.keys() & scope.keys()
        or "contrast" in context
        and {"group", "reference", "condition"} & scope.keys()
        or any(k not in choices or choices[k] != v or not report_scope.expected(k, v) for k, v in context.items())
    ):
        raise ValueError("confirm only study labels present in the selected table and comparison")
    if "required_condition" in spec:
        condition = spec["required_condition"]
        group = next(iter(groups), ())
        if (
            not spec["confirmed"]
            or not isinstance(condition, str)
            or "condition" in scope
            or "condition" in context
            or condition_labels(info).get(condition) != group
            or any(info[f["column"] - 1][2] != group for f in fields.values())
            or _PAIR.fullmatch(group[0])
            and "contrast" not in context
        ):
            raise ValueError(
                "confirm a unique condition label for all selected headings and preserve comparison order"
            )


def custom(imports):
    """Build a bounded, per-plan grammar. The same word cannot change type or units across sources."""
    found = {}
    try:
        for item in imports.values():
            for name, field in item["mapping"]["fields"].items():
                if name in MEASURES:
                    continue
                _field(name, field, "row" in field)
                signature = (field["type"], field["unit"])
                if found.setdefault(name, signature) != signature:
                    raise ValueError("conflicting measure declarations across sources")
                if len(found) > 64:
                    raise ValueError("split reviews with over 64 custom measures")
    except (AttributeError, TypeError, KeyError) as exc:
        raise ValueError("invalid measure declarations") from exc
    return tuple((k, *found[k]) for k in sorted(found))


def invalid_key(raw):
    return raw.strip().lower() in _MISSING or not raw.strip().isprintable() or len(raw.strip()) > 256


def _identifier(raw, key):
    value = raw.strip()
    if key.get("normalize") == "ensembl_spacing" and len(value) <= 256:
        compact = "".join(value.split())
        if re.fullmatch(r"ENS[A-Z]*G[0-9]{11}(?:\.[0-9]+)?", compact):
            return compact
    return value


def _normalize(raw, decimal="."):
    raw = raw.strip().replace("−", "-")
    if decimal == ",":
        if raw == "," or "." in raw and raw != ".":
            return "invalid_decimal"
        raw = raw.replace(",", ".")
    raw = re.sub(r"(?<=[Ee^])\s*‐\s*(?=[0-9])", "-", raw)
    raw = re.sub(r"^([+-])[\s\u2009]+(?=[0-9.])", r"\1", raw)
    raw = re.sub(r"(?<=[0-9])[eE]\s*([+-])\s*(?=[0-9])", r"E\1", raw)
    return re.sub(r"^([+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+))\s*[×x]\s*10\^([+-]?[0-9]{1,3})$", r"\1E\2", raw)


_SEPARATORS = {",": ",", "space": "[ \u00a0\u2009\u202f]"}
_GROUPED = {k: re.compile(r"[1-9][0-9]{0,2}(?:" + sep + r"[0-9]{3})+") for k, sep in _SEPARATORS.items()}


def integer_style(raw):
    """Inspect all count cells before proposing any separator, without using the claimed number."""
    if raw is False or len(raw) > 500:
        return "invalid"
    literal = raw.strip()
    if literal.lower() in _MISSING:
        return "missing"
    if re.fullmatch("[0-9]+", literal):
        return "plain"
    return next((k for k, pattern in _GROUPED.items() if pattern.fullmatch(literal)), "invalid")


def number(raw, field, rule, decimal="."):
    """Validate declarations on every read including manual overrides and refreshed data."""
    if rule["op"] not in field["operators"]:
        return raw, "operator_not_allowed"
    kind = field["type"]
    targets = rule["value"] if rule["op"] == "between" else [rule["value"]]
    if (
        not all(predicate_core.is_number(x) and abs(x) < 2**53 for x in targets)
        or kind == "count"
        and any(x < 0 or int(x) != x for x in targets)
        or kind == "probability"
        and any(not 0 <= x <= 1 for x in targets)
    ):
        return raw, "invalid_threshold"
    if raw is False or len(raw) > 500:
        return "", "invalid_value"
    if "grouping" in field:
        separator = _SEPARATORS[field["grouping"]]
        literal = raw.strip()
        if re.search(separator, literal):
            # An integer declaration never licenses stripping punctuation from a decimal.
            if not _GROUPED[field["grouping"]].fullmatch(literal):
                return raw, "invalid_value"
            raw = re.sub(separator, "", literal)
    raw = _normalize(raw, decimal)
    if raw.lower() in _MISSING:
        return raw, "missing_value"
    try:
        if not predicate_core._DECIMAL(raw):
            raise ValueError
        exact = Decimal(raw)
        if (
            kind == "count"
            and (exact < 0 or exact != exact.to_integral_value())
            or kind == "probability"
            and not 0 <= exact <= 1
        ):
            raise ValueError
    except (ValueError, InvalidOperation):
        return raw, "invalid_value"
    return raw, None


def _display(path, name, column):
    # Distinct even with repeated labels, and usable in the existing citation protocol.
    prefix = f"{name}[{column}]"
    return (prefix + " " + " / ".join(" ".join(x.split()) for x in path))[:256].rstrip()


class Projection:
    """Translate for indexing, keeping the physical row, header path and raw cell for receipts."""

    def __init__(self, kind, content, item, *, baseline_table=None):
        from . import review_tables

        if not isinstance(item, dict) or set(item) != {"mapping", "schema_sha256"}:
            raise ValueError("invalid import contract")
        self.spec = spec = item["mapping"]
        self.kind = kind
        self.table = review_tables.select(kind, content, baseline_table or spec["table"])
        if baseline_table is not None and (
            not spec["confirmed"]
            or kind != "xml"
            or not self.table.article
            or not self.table.caption
            or not baseline_table
            or baseline_table == spec["table"]
        ):
            raise ValueError("confirm the earlier table of this JATS article")
        if self.table.schema_for(spec["table"]) != item["schema_sha256"]:
            raise ValueError("table schema changed. Preview and confirm the new mapping")
        validate(dict(spec, table=self.table.name), self.table)
        self.pin = execution.digest(item)
        self.where = spec.get("where", {})
        self.context = spec.get("context", {})
        self.direction = spec.get("direction", "positive_is_up")
        self.label_columns = direction_columns(self.table)
        self.fields = spec["fields"]
        self.key = spec["key"]
        self.skipped_count = 0
        self.skipped_rows = []
        self.units = {f["unit"] for f in self.fields.values()}

    def _record(self, row, key, columns):
        subs = dict(row.substitutions)
        data = {self.key["role"]: key, **self.context}
        # A required label is a row constraint. It must never supply an omitted report condition.
        if "required_condition" in self.spec:
            data["condition"] = self.spec["required_condition"]
        for role, n in self.spec["scope"].items():
            value = row.cells[n - 1]
            if n in subs:
                raise ValueError("unsupported inline markup in a scope column")
            data[role] = "" if value.strip().lower() in _MISSING else value.strip()
        for field, n in columns.items():
            data[field] = subs.get(n, row.cells[n - 1])
        if len(self.units) == 1:
            data.setdefault("unit", next(iter(self.units)))
        data["_mapping_sha256"] = self.pin
        if row.section:
            data["_section_sha256"] = execution.digest(row.section)
        data["_address"] = row, columns
        return (
            row.number,
            data,
            execution.digest([self.table.name, row.number, row.section, row.cells, row.substitutions, row.addresses]),
        )

    def records(self):
        heads = self.table.headers
        labels = self.key.get("labels")
        names = {name: _display(heads[n - 1], self.table.name, n) for name, n in self.spec["scope"].items()}
        if labels:
            name, field = next(iter(self.fields.items()))
            names.update({self.key["role"]: "column heading", name: field["label"]})
            yield names
            for row in self.table.rows:
                if row.number != field["row"]:
                    continue
                if row.cells[0] != field["label"] or 1 in dict(row.substitutions):
                    raise ValueError("mapped measurement label changed. Create a new preview")
                for column, key in labels.items():
                    yield self._record(row, key, {name: int(column)})
                return
            raise ValueError("mapped measurement row missing")
        k = self.key["column"]
        columns = {name: f["column"] for name, f in self.fields.items()}
        for role, n in {self.key["role"]: k, **columns}.items():
            names[role] = _display(heads[n - 1], self.table.name, n)
        yield names
        for row in self.table.rows:
            if k in dict(row.substitutions) or invalid_key(row.cells[k - 1]):
                if not self.spec.get("skip_invalid_keys"):
                    raise ValueError("unreadable cells in the key column. Check and explicitly exclude those rows")
                self.skipped_count += 1
                if len(self.skipped_rows) < 100:
                    self.skipped_rows.append(row.number)
                continue
            yield self._record(row, _identifier(row.cells[k - 1], self.key), columns)

    def inspection(self, row, source_sha256, line, pin):
        source, columns = row["_address"]
        cells = []
        for field, n in sorted(columns.items(), key=lambda entry: entry[1]):
            declaration = self.fields[field]
            text = source.cells[n - 1]
            cells.append(
                {
                    "name": field,
                    "column": source.address(n)[1],
                    "header_column": n,
                    "header": _display(self.table.headers[n - 1], self.table.name, n),
                    "unit": declaration["unit"],
                    "type": declaration["type"],
                    "raw": text[:200] if row[field] is not False else None,
                    "unreadable": row[field] is False,
                    "truncated": len(text) > 200,
                }
            )
        return {
            "purpose": "inspection_only",
            "source_sha256": source_sha256,
            "row_sha256": pin,
            "table": self.table.name,
            "mapping_sha256": self.pin,
            "line": line,
            **({"required_condition": self.spec["required_condition"]} if "required_condition" in self.spec else {}),
            "cells": cells,
        }

    def _direction_issue(self, origin, source, number_text, requested):
        if self.direction == "numeric_only":
            return "undeclared_polarity" if requested else None
        if not self.label_columns:
            return None
        if len(self.label_columns) > 1 or "labels" in self.key:
            return "ambiguous_direction" if requested else None
        column = self.label_columns[0]
        text = source.cells[column - 1]
        label_row, label_col = source.address(column)
        convention = None if column in dict(source.substitutions) else sign_convention(text, number_text)
        origin["direction_label"] = {
            "row": label_row,
            "column": label_col,
            "raw": text[:200],
            "consistent_with": convention,
        }
        if requested:
            if not convention:
                return "unreadable_direction_label"
            if convention != self.direction:
                return "direction_label_mismatch"
        return None

    def read(self, result, row, rule, scope, *, direction=False):
        field = rule["column"]
        if field not in self.fields:
            result.update(issue="missing_column", field=None)
            return
        declaration = self.fields[field]
        source, columns = row["_address"]
        n = columns[field]
        k = self.key.get("column")
        table = self.table
        path = table.headers[n - 1]
        _, actual = source.address(n)
        result["field"] = _display(path, table.name, n)
        result["origin"] = {
            "table": table.name,
            "article": table.article,
            "row": source.number,
            "column": actual,
            "header_column": n,
            "header": path,
            "coordinates": "tbody_tr_cell" if self.kind == "xml" else "record_end_line_column",
            "section": source.section,
            "raw": source.cells[n - 1][:500],
            "key_column": source.address(k)[1] if k else None,
            "key_header": table.headers[k - 1] if k else path,
            "key_raw": source.cells[k - 1][:500] if k else path[-1],
            "mapping_sha256": self.pin,
            "confirmed": self.spec["confirmed"],
            "declaration": declaration,
            "where": self.where,
            "context": self.context,
            "decimal": self.spec.get("decimal", "."),
            "key_normalization": self.key.get("normalize"),
            "scope": {
                role: {
                    "row": source.address(i)[0],
                    "column": source.address(i)[1],
                    "header": table.headers[i - 1],
                    "raw": source.cells[i - 1][:500],
                }
                for role, i in self.spec["scope"].items()
            },
        }
        if "required_condition" in self.spec:
            result["origin"]["required_condition"] = self.spec["required_condition"]
        if field == "log2FoldChange":
            result["origin"]["direction"] = self.direction
        if self.kind == "xlsx":
            from .review_workbook import letter

            result["origin"].update(
                coordinates="worksheet_cell",
                cell=f"{letter(n)}{source.number}",
                key_cell=f"{letter(k)}{source.number}" if k else None,
                header_rows=list(table.header_rows),
            )
        elif self.kind != "xml":
            result["origin"].update(record=source.record, start_line=source.start)
        if len(source.cells[n - 1]) > 500:
            result["origin"]["truncated"] = True
        raw, issue = number(row[field], declaration, rule, self.spec.get("decimal", "."))
        if field == "log2FoldChange" and not issue:
            issue = self._direction_issue(result["origin"], source, raw, direction)
        if "unit" in self.spec["scope"]:
            if not row["unit"] or row["unit"].lower() in _MISSING:
                issue = "unverified_unit"
            elif row["unit"] != declaration["unit"]:
                issue = "unit_mismatch"
        if "unit" in scope:
            if scope["unit"] != declaration["unit"]:
                issue = "unit_mismatch"
            else:
                result["identity"]["unit"] = declaration["unit"]
        result.update(raw=raw, issue=issue)
