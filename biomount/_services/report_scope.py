"""Match the statement's declared study coordinates before looking at any measured value."""

import re
from collections import defaultdict

from . import report_language as language

# Opaque study labels (including method names, conditions and time points) are case sensitive.
# Only known species, tissue and group names have bilingual synonyms.
EXTRA = ("group", "reference", "method", "adjustment", "effect_unit")
ALIASES = {
    "comparison_group": "group",
    "reference_group": "reference",
    "analysis_method": "method",
    "adjustment_method": "adjustment",
    "time_point": "timepoint",
}
TABLE = {
    **language._TABLE_SCOPE,
    **{key: key for key in EXTRA},
    **ALIASES,
    "组别": "group",
    "参考组": "reference",
    "方法": "method",
    "校正方法": "adjustment",
    "效应单位": "effect_unit",
    "时间点": "timepoint",
}
_KEYS = "|".join(map(re.escape, TABLE))
_LABEL = re.compile(r"\[(" + _KEYS + r")\s*[:=：]\s*([^\[\]\n]{1,100})\]", re.IGNORECASE | re.ASCII)
_LABEL_START = re.compile(r"\[\s*(?:" + _KEYS + r")\s*[:=：]", re.IGNORECASE | re.ASCII)
_GROUP_NAMES = ("cases", "controls", "treated", "untreated", "experimental")
_LOG2 = ("log2", "log2fc", "log2foldchange", "log2 fold change", "log2(fold change)")


def header(key):
    """Only match scope header names case-insensitively. Preserve the actual header in receipts."""
    return TABLE.get(key.lower() if key.isascii() else key, key)


def mask(text):
    """A token inside a study label is neither a gene identifier nor a measured predicate."""
    return _LABEL.sub(lambda m: " " * len(m[0]), text)


def labels(frame):
    for m in _LABEL.finditer(frame.remainder()):
        role = TABLE[m[1].lower()]
        value = m[2].strip()
        # Do not silently join a study label across hidden Markdown tokens.
        if frame.offsets[m.end() - 1] - frame.offsets[m.start()] + 1 != len(m[0]):
            value = ""
        frame.add(m, role, expected=expected(role, value))
    return not _LABEL_START.search(frame.remainder())


def member(value):
    """Keep study-specific labels distinct, including comparisons of A with a."""
    name = language.normalize(value)
    return name if name in _GROUP_NAMES else value.strip()


def _contrast(value):
    for pattern in (language._CONTRAST, language._ZH_CONTRAST, language._ZH_PAIR):
        match = pattern.fullmatch(value)
        if match:
            return [member(match[1]), member(match[2])]
    pair = language._VS.split(value)
    if len(pair) == 2 and all(part.strip() for part in pair):
        return [member(part) for part in pair]
    return None


def expected(role, value):
    if not value or not value.isprintable() or "\0" in value:
        return None
    if role == "contrast":
        return _contrast(value)
    if role in ("group", "reference"):
        return member(value)
    if role in language._SCOPE:
        name = language.normalize(value)
        return name if name in language._SCOPE[role] else value
    return value


def coordinates(frame):
    """A sentence refers to one context. Duplicated or incomplete constraints cannot pick a row."""
    scope = {}
    if any(g["reason"] == "empty_scope" for g in frame["gaps"]):
        return {}, "empty_scope"
    for part in frame["parts"]:
        if "expected" not in part:
            continue
        role, value = part["role"], part["expected"]
        if not value or role == "contrast" and value[0] == value[1]:
            return {}, "unverified_" + role
        if role in scope:
            return {}, "ambiguous_" + role
        scope[role] = value
    if "group" in scope or "reference" in scope:
        pair = scope.get("contrast", [None, None])
        group = scope.get("group", pair[0])
        if not group and scope.get("condition"):
            group = member(scope["condition"])
            scope["group"] = group
        ordered = [group, scope.get("reference", pair[1])]
        if not all(ordered) or ordered[0] == ordered[1] or "contrast" in scope and ordered != pair:
            return {}, "unverified_contrast"
    return scope, None


def _pair(identity):
    raw = identity.get("contrast")
    pair = _contrast(raw) if raw else None
    group, reference = identity.get("group"), identity.get("reference")
    if reference and not group and not raw:
        group = identity.get("condition")
    if not raw and group and reference:
        pair = [member(group), member(reference)]
    if pair and pair[0] != pair[1]:
        return pair
    return None


def conflict(identity):
    """Reject contradictory redundant coordinates, even if one spelling would have matched."""
    pair = _pair(identity)
    if (identity.get("group") or identity.get("reference")) and not pair:
        return "invalid_identity"
    for i, key in enumerate(("group", "reference")):
        if key in identity and "contrast" in identity and (not pair or member(identity[key]) != pair[i]):
            return "identity_mismatch"
    return None


def observed(identity, role):
    if role in ("contrast", "group", "reference"):
        pair = _pair(identity)
        if role == "contrast" or pair is None:
            return pair
        return pair[role == "reference"]
    value = identity.get(role)
    return expected(role, value) if value else None


def mismatch(identity, scope):
    for role, desired in sorted(scope.items()):
        value = observed(identity, role)
        if not value:
            return "unverified_" + role
        if value != desired:
            return role + "_mismatch"
    return None


def inapplicable(identity, scope, column=None):
    """A single imported condition can be the wrong block even if no duplicate rows remain."""
    paired_condition = "reference" in identity and "group" not in identity and "contrast" not in identity
    if (
        "condition" in identity
        and "condition" not in scope
        and not (paired_condition and ("contrast" in scope or "group" in scope))
    ):
        return "unspecified_condition"
    ordered = "contrast" in identity or "group" in identity or "reference" in identity
    if ordered and not ("contrast" in scope or "reference" in scope):
        return "unspecified_contrast"
    if "method" in identity and "method" not in scope:
        return "unspecified_method"
    if "timepoint" in identity and "timepoint" not in scope:
        return "unspecified_timepoint"
    if column == "log2FoldChange" and "effect_unit" in identity and identity["effect_unit"].lower() not in _LOG2:
        return "incompatible_effect_unit"
    return None


def _values(fields, scope):
    return tuple(tuple(scope[k]) if k == "contrast" else scope[k] for k in fields)


def requests(items, decisions):
    """Group by requested dimensions, so repeated conditions never require rescanning a table."""
    wanted = defaultdict(dict)
    for item in items:
        keys = item["selectors"]
        rule = decisions.get(item["id"], {}).get("rule")
        if rule:
            keys = [*keys, (rule["key"], rule["row"])]
        scope = item["scope"]
        fields = tuple(sorted(scope))
        for key in keys:
            shapes = wanted[key]
            if fields:
                shapes.setdefault(fields, set()).add(_values(fields, scope))
                if len(shapes) > 64:
                    raise ValueError("split reports with over 64 different sets of study dimensions per identifier")
    return wanted


class Index:
    """Retain at most two witnesses per requested joint key. Never break ties with effect values."""

    def __init__(self, wanted):
        self.wanted = wanted
        self.rows = defaultdict(list)

    def add(self, key, record, identity, units=()):
        for fields, requested in self.wanted[key].items():
            values = {k: observed(identity, k) for k in fields}
            # A mapped measure can have a per-field unit. Index once per distinct unit only
            # for scopes that ask for one. Edition.read checks the actual selected field.
            for unit in units if units and "unit" in fields else (None,):
                if unit is not None:
                    values["unit"] = unit
                if all(values.values()):
                    projection = _values(fields, values)
                    if projection in requested:
                        hits = self.rows[key, fields, projection]
                        if len(hits) < 2:
                            hits.append(record)

    def find(self, key, scope):
        fields = tuple(sorted(scope))
        return self.rows.get((key, fields, _values(fields, scope)), [])
