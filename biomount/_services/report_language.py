"""Bounded bilingual grammar. Track what the grammar consumed in original Unicode offsets."""

import math
import re
from decimal import Decimal, localcontext

from . import report_extract as ex

# These are named conventions for local result tables. No ontological or clinical inference.
_ALIASES = {
    "cases": ("case", "cases", "病例", "病例组", "患者", "患者组"),
    "controls": ("control", "controls", "对照", "对照组"),
    "treated": ("treated", "treatment", "处理组", "治疗组"),
    "untreated": ("untreated", "未处理组", "未治疗组"),
    "experimental": ("experimental", "实验组"),
    "human": ("human", "humans", "homo sapiens", "人类", "人源"),
    "mouse": ("mouse", "mice", "mus musculus", "小鼠"),
    "rat": ("rat", "rats", "rattus norvegicus", "大鼠"),
    "liver": ("liver", "肝脏", "肝组织"),
    "lung": ("lung", "肺脏", "肺组织"),
    "heart": ("heart", "心脏"),
    "brain": ("brain", "脑组织"),
    "blood": ("blood", "血液", "外周血"),
}
_CANONICAL = {name: key for key, names in _ALIASES.items() for name in names}
_SCOPE = {
    "species": ("human", "mouse", "rat"),
    "tissue": ("liver", "lung", "heart", "brain", "blood"),
}
_ZH = r"(?:未处理组|未治疗组|处理组|治疗组|实验组|对照组|病例组|患者组|[A-Za-z0-9_-]{1,32}组)"
_WORD = r"[A-Za-z0-9][A-Za-z0-9_-]{0,63}"
_CONTRAST = re.compile(
    ex._LEFT + rf"({_WORD})(?:\s+group)?\s+(?:vs\.?|versus|compared (?:with|to)|relative to|than (?:in|for))\s+"
    rf"({_WORD})(?:\s+group)?" + ex._END,
    re.IGNORECASE,
)
_ZH_CONTRAST = re.compile(rf"({_ZH})中?\s*(?:相对(?:于)?|比|对比|vs\.?)\s*({_ZH})", re.IGNORECASE)
_ZH_PAIR = re.compile(rf"({_ZH})\s*与\s*({_ZH})相比")
_ZH_REFERENCE = re.compile(rf"(?:与\s*({_ZH})\s*相比|相比(?:于)?\s*({_ZH}))[，, ]+\s*({_ZH})")
_ZH_SEPARATE = re.compile(rf"({_ZH})中?[，, ]+[\s\0]+(?:的)?(?:表达量?)?(?:相对(?:于)?|比)({_ZH})")
_EN_REFERENCE = re.compile(
    ex._LEFT + rf"compared (?:with|to)\s+({_WORD}),\s*(?:in\s+)?({_WORD})" + ex._END, re.IGNORECASE
)
_HUMAN = re.compile(r"人(?=肝组织|肺组织|肝脏|心脏|血液|脑组织)")
_VS = re.compile(r"\s+(?:vs\.?|versus|relative to|compared (?:with|to))\s+|_vs_|相对(?:于)?|对比", re.IGNORECASE)
_UP = r"(?:up[- ]?regulat(?:ed|ion)|increas(?:e|ed)|higher)"
_DOWN = r"(?:down[- ]?regulat(?:ed|ion)|decreas(?:e|ed)|lower)"
_DIRECTION = re.compile(
    ex._LEFT
    + rf"(?:(not)\s+)?(?:({_UP})|{_DOWN})"
    + ex._END
    + r"|(并未|并非|没有|未|不)?(?:(上调|升高|增加|上升|更高|↑)|下调|降低|下降|减少|更低|↓)",
    re.IGNORECASE,
)
_OTHER_QUANTITY = re.compile(
    r"\b(?:risk|survival|mortality|odds|response|sensitivity|incidence|specificity|prevalence)\b"
    r"|风险|生存率|死亡率|发病率|敏感性|特异性",
    re.IGNORECASE,
)
_SIG = re.compile(
    ex._LEFT
    + r"(?:(not)\s+)?(?:statistically\s+)?significant(?:ly)?"
    + ex._END
    + r"|(不|未|非)?显著(?:性)?|(无)统计学意义",
    re.IGNORECASE,
)
_SCOPE_LABEL = re.compile(
    r"\[(species|tissue|population|condition|unit|cohort|assay|timepoint|cell_type|contrast)"
    r"\s*[:=]\s*([^\[\]\n]{1,100})\]",
    re.IGNORECASE,
)
_UNIT = re.compile(r"\s*(TPM|FPKM|RPKM|CPM|counts?|mg/mL|ng/mL|mg/L|mg|mL|µg|μg|ng|nM|µM|μM|mM|fold|倍)" + ex._END)
_TOL = re.compile(r"\s*(?:±|\+/-)\s*(" + ex._NUMBER + r")\s*([%％]?)" + ex._END)
_TOL_MARK = re.compile(r"\s*(?:±|\+/-)")
_BOOL = re.compile(ex._LEFT + r"(and|or|not)" + ex._END + r"|或者|并且|以及|且|和|或|非|[()（）,，、]", re.IGNORECASE)
_ANY_NOT = re.compile(r"\b(?:not|or)\b|或|非", re.IGNORECASE)
_UNCLEAR = re.compile(
    r"\b(?:not\s+(?:statistically\s+)?significantly|no\s+(?:significant\s+)?(?:change|difference))\b"
    r"|(?:不|未|非)显著(?:上调|下调|升高|降低)|无显著|尚未|没有证据|是否|并不|可能(?:上|下|升|降)|[<>]=?\s*$"
    r"|(?:\b(?:and|or)\b|且|或者|并且|以及|和|或)[\s.。()（）]*$"
    r"|\b(?:and|or)\s+(?:and|or)\b|(?:且|或)\s*(?:且|或)",
    re.IGNORECASE,
)
# Keep this list short. Unrecognised content becomes a gap, including numbers and unfamiliar qualifiers.
_GLUE = re.compile(
    ex._LEFT
    + r"(?:the|a|is|was|were|are|in|of|has|had|with|and|expression|expressed|showed|shows|for|at|but)"
    + ex._END
    + r"|以及|并且|且|和|的|在|中|为|表达量?|呈|于|但|基因"
    + r"|[\s.,:;，。：、；()（）\[\]【】|*`\"'“”]+",
    re.IGNORECASE,
)
_MARKDOWN = re.compile(r"`|\*\*|__|(?<=\])\([^()\s]+\)")
_LOGICAL = {"and": "all", "or": "any", "not": "not", "或": "any", "或者": "any", "非": "not", "（": "(", "）": ")"}


def normalize(value):
    name = value.strip().casefold().removesuffix(" group")
    return _CANONICAL.get(name, name)


def contrast(value):
    pair = _VS.split(value.strip())
    if len(pair) == 2 and all(p.strip() for p in pair):
        return [normalize(p) for p in pair]
    return None


def _scope_pattern(keys):
    names = sorted((name for key in keys for name in _ALIASES[key]), key=len, reverse=True)
    words = "|".join(s for s in names if s.isascii())
    zh = "|".join(s for s in names if not s.isascii())
    return re.compile(ex._LEFT + "(?:" + words + ")" + ex._END + "|" + zh, re.IGNORECASE)


_NATURAL = {role: _scope_pattern(keys) for role, keys in _SCOPE.items()}


def _bounds(center, radius, printed, probability):
    """Encode decimal bounds as the closed interval representable by a session predicate."""
    low, high = center - radius, center + radius
    if probability:
        low, high = max(Decimal(0), low), min(Decimal(1), high)
    a, b = float(low), float(high)
    if not all(math.isfinite(x) and abs(x) < 2**53 for x in (a, b)):
        raise ValueError("invalid comparison interval")
    # Halfway cases round away from zero. Do not exclude clipped probability endpoints.
    if Decimal(str(a)) < low or (printed and center <= 0 and low < 0 and Decimal(str(a)) == low):
        a = math.nextafter(a, math.inf)
    if Decimal(str(b)) > high or (printed and center >= 0 and high == center + radius and Decimal(str(b)) == high):
        b = math.nextafter(b, -math.inf)
    if a > b or a == b and radius and printed:
        raise ValueError("precision exceeds the available numeric representation")
    return [a, b]


def _precision(text, trial, custom=()):
    (start, end), test, reason = trial
    m = ex.vocabulary(custom)[0].fullmatch(text[start:end])
    if not m or not test:
        return trial, {}
    field, op, _ = test
    counted = field in ("stars", "donors", "AN", "submitters") or any(
        field == key and kind == "count" for key, kind, _ in custom
    )
    tolerance = _TOL.match(text, end)
    approximate = m[2] in ("≈", "~", "约为")
    printed = (approximate or m[2] == "=" and "." in m[3]) and not counted
    if approximate and (not printed or "." not in m[3]):
        return ((start, end), None, "invalid_precision"), {}
    if not tolerance and not printed and not _TOL_MARK.match(text, end):
        # Making a percentage a ratio through a second binary64 rounding can change a strict threshold.
        with localcontext() as context:
            context.prec = 100
            exact = Decimal(m[3]) / (100 if m[4] else 1)
        if exact != Decimal(str(float(exact))):
            return ((start, end), None, "invalid_precision"), {}
        return ((start, end), (field, op, float(exact)), reason), {}
    try:
        if op != "==" or counted:
            raise ValueError
        with localcontext() as context:
            context.prec = 100
            number = Decimal(m[3])
            scale = 100 if m[4] else 1
            if tolerance:
                end = tolerance.end()
                radius = Decimal(tolerance[1])
                if radius < 0 or bool(m[4]) != bool(tolerance[2]) or abs(radius.adjusted()) > 300:
                    raise ValueError
                policy = {"precision": "absolute", "tolerance": tolerance[1]}
            else:
                if _TOL_MARK.match(text, end):
                    raise ValueError
                radius = Decimal("0.5").scaleb(number.as_tuple().exponent)
                policy = {"precision": "reported", "rounding": "half_up"}
            policy["literal"] = m[3] + (m[4] or "")
            probability = field in ex._PROB or any(field == name and kind == "probability" for name, kind, _ in custom)
            bounds = _bounds(number / scale, radius / scale, not tolerance, probability)
            return ((start, end), (field, "between", bounds), reason), policy
    except ValueError:
        return ((start, end), None, "invalid_precision"), {}


_INFERENCE = re.compile(
    r"\b(?:caus(?:e[sd]?|al|ing)|proves?|proving|therefore|implies|consequently|leads? to|result(?:s|ing) in)\b"
    r"|表明|证实|证明|因此|因而|所以|导致|推断|可见",
    re.IGNORECASE,
)


def _gap_reason(text):
    if _INFERENCE.search(text):
        return "unverified_inference"
    if _OTHER_QUANTITY.search(text):
        return "unverified_outcome"
    if re.search(r"[0-9]", text):
        return "unverified_number_or_identifier"
    return "unparsed_text"


class _Frame:
    """Consume visible tokens while retaining a map into the exact, immutable report bytes."""

    def __init__(self, raw, *, scoped=False):
        self.raw = raw
        self.offsets = []
        start = 0
        markup = ex._SCOPED_MARKDOWN if scoped else _MARKDOWN
        for m in markup.finditer(raw):
            self.offsets.extend(range(start, m.start()))
            start = m.end()
        self.offsets.extend(range(start, len(raw)))
        self.text = "".join(raw[i] for i in self.offsets)
        self.mask = list(self.text)
        self.parts = []
        self.gaps = []
        self.tokens = []

    def free(self, start, end):
        return self.mask[start:end] == list(self.text[start:end])

    def slice(self, start, end):
        a, b = self.offsets[start], self.offsets[end - 1] + 1
        self.mask[start:end] = ["\0"] * (end - start)
        return {"start": a, "end": b, "text": self.raw[a:b]}

    def add(self, match, role, **data):
        start, end = match.span() if hasattr(match, "span") else match
        self.parts.append(dict(self.slice(start, end), role=role, **data))

    def remainder(self):
        return "".join(self.mask)

    def finish(self, logic=None):
        rest = self.remainder()
        for m in _GLUE.finditer(rest):
            self.mask[m.start() : m.end()] = ["\0"] * len(m[0])
        # Keep prose gaps exact. Punctuation separating two gaps is outside both.
        boundaries = []
        for m in re.finditer(r"[^\0]+", self.remainder()):
            if boundaries and self.text[boundaries[-1][1] : m.start()].isspace():
                boundaries[-1] = (boundaries[-1][0], m.end())
            else:
                boundaries.append(m.span())
        for a, b in boundaries:
            self.gaps.append(dict(self.slice(a, b), reason=_gap_reason(self.text[a:b])))
        return {"parts": sorted(self.parts, key=lambda part: part["start"]), "gaps": self.gaps, "logic": logic}

    def unsafe(self, issue="ambiguous_scope"):
        piece = {"start": 0, "end": len(self.raw), "text": self.raw, "reason": issue}
        return [(None, None, "check_context")], {"parts": [], "gaps": [piece], "logic": None}


def _expression(tokens):
    """Parse only fully scoped expressions. Mixed AND/OR at one level has no default precedence."""
    it = iter([*tokens, None])
    active = next(it)

    def group(depth):
        nonlocal active
        operands, operator = [], None
        while True:
            negate = active == "not"
            if negate:
                active = next(it)
            if depth > 12:
                raise ValueError
            if type(active) is int:
                term = active
            elif active == "(":
                active = next(it)
                term = group(depth + 1)
                if active != ")":
                    raise ValueError
            else:
                raise ValueError
            operands.append({"not": [term]} if negate else term)
            active = next(it)
            if active in (None, ")"):
                break
            if active not in ("all", "any") or operator and active != operator:
                raise ValueError
            operator = active
            active = next(it)
        return {operator: operands} if operator else operands[0]

    result = group(0)
    if active is not None:
        raise ValueError
    return result


_TABLE_SCOPE = {
    "species": "species",
    "物种": "species",
    "tissue": "tissue",
    "组织": "tissue",
    "unit": "unit",
    "单位": "unit",
    "population": "population",
    "人群": "population",
    "condition": "condition",
    "条件": "condition",
    "cell_type": "cell_type",
    "assay": "assay",
    "timepoint": "timepoint",
    "cohort": "cohort",
    "contrast": "contrast",
    "对比": "contrast",
}


def _qualifier(role, value):
    if role == "contrast":
        for pattern in (_CONTRAST, _ZH_CONTRAST, _ZH_PAIR):
            match = pattern.fullmatch(value)
            if match:
                return [normalize(match[1]), normalize(match[2])]
        return contrast(value)
    return value if role == "unit" else normalize(value)


def _direction(m):
    up, negate = bool(m[2] or m[4]), bool(m[1] or m[3])
    return ("<=" if up else ">=") if negate else (">" if up else "<")


def _direction_index(trials, pos, op):
    for index, (_, test, _) in enumerate(trials):
        if test and test[0] == "log2FoldChange":
            return index
    trials.append((pos, ("log2FoldChange", op, 0), None))
    return len(trials) - 1


def _cell(field, value, custom=()):
    """Use the same decimal comparison as prose, with exact equality for a bare number."""
    invalid = None, "unclear_table_value", {}
    if field in ex._TABLE_LABELS:
        text = "ClinicalSignificance is " + value
        if not ex._LABEL.fullmatch(text):
            return invalid
        _, test, issue = next(ex._tests(text, locate=True))
        return test, issue, {}
    operator = "==" if re.fullmatch(ex._NUMBER + r"(?:\s*[%％])?", value) else ""
    text = field + " " + operator + value
    match = ex.vocabulary(custom)[0].match(text)
    # In Markdown tables a tilde can be markup. Keep this case unresolved as in earlier receipts.
    if not match or match[2] == "~":
        return invalid
    trial = next(ex._tests(match[0], locate=True, custom=custom))
    ((_, end), test, issue), policy = _precision(text, trial, custom)
    if end != len(text):
        return invalid
    return test, issue, policy


def _table(span, ids, trials, *, scoped=False, custom=()):
    from . import report_scope

    frame = _Frame(span["text"], scoped=scoped)
    if not ids or trials and trials[0][0] is None:
        return trials, {"parts": [], "gaps": [], "logic": None}
    table = span["table"]
    qualifiers = report_scope.TABLE if scoped else _TABLE_SCOPE
    fields = table["fields"]
    cells = ex._cells(frame.text)
    if len(cells) != len(fields):
        return frame.unsafe("malformed_table_row")
    policies = {}
    for i in table["columns"]:
        test, issue, policies[i] = _cell(fields[i], cells[i], custom)
        trials.append((i, test, issue))
    cursor = 1 if frame.text.startswith("|") else 0
    for i, cell in enumerate(cells):
        start = frame.text.find(cell, cursor)
        end = start + len(cell)
        if start < 0:
            return frame.unsafe("malformed_table_row")
        cursor = frame.text.find("|", end) + 1
        if not cell:
            if i in table["columns"]:
                frame.gaps.append({"start": 0, "end": len(frame.raw), "text": frame.raw, "reason": "empty_cell"})
            elif scoped and fields[i] in qualifiers:
                frame.gaps.append({"start": 0, "end": len(frame.raw), "text": frame.raw, "reason": "empty_scope"})
            continue
        loc, field = (start, end), fields[i]
        if i in table["keys"]:
            frame.add(loc, "subject")
        elif i in table["columns"]:
            frame.add(loc, "predicate", index=table["columns"].index(i), **policies[i])
        elif field in qualifiers:
            role = qualifiers[field]
            frame.add(loc, role, expected=(report_scope.expected if scoped else _qualifier)(role, cell))
        elif field in ex._DIRECTION_HEADINGS:
            match = _DIRECTION.fullmatch(cell)
            op = _direction(match) if match else {"up": ">", "down": "<"}.get(cell.casefold())
            if op and not any(p["role"] == "direction" for p in frame.parts):
                frame.add(loc, "direction", op=op, index=_direction_index(trials, i, op))
            else:
                frame.gaps.append(dict(frame.slice(*loc), reason="unverified_direction"))
        else:
            frame.gaps.append(dict(frame.slice(*loc), reason="unverified_cell"))
    return trials, frame.finish()


def _subject(frame, ids):
    for pattern in (ex._ID, ex._SITE):
        for m in pattern.finditer(frame.text):
            if frame.free(*m.span()):
                frame.add(m, "subject")
    if len(ids) == 1 and ids[0][0] == "gene":
        for m in ex._SYMBOL.finditer(frame.text):
            if m[0] == ids[0][1] and frame.free(*m.span()):
                frame.add(m, "subject")


def _qualifiers(frame, scoped):
    from . import report_scope

    member = report_scope.member if scoped else normalize
    if not scoped:
        for m in _SCOPE_LABEL.finditer(frame.remainder()):
            role, value = m[1].lower(), m[2].strip()
            frame.add(m, role, expected=_qualifier(role, value))
    for m in _ZH_REFERENCE.finditer(frame.remainder()):
        frame.add(m, "contrast", expected=[member(m[3]), member(m[1] or m[2])])
    for m in _EN_REFERENCE.finditer(frame.remainder()):
        frame.add(m, "contrast", expected=[member(m[2]), member(m[1])])
    for m in _HUMAN.finditer(frame.remainder()):
        frame.add(m, "species", expected="human")
    for pattern in (_CONTRAST, _ZH_CONTRAST, _ZH_PAIR, _ZH_SEPARATE):
        for m in pattern.finditer(frame.remainder()):
            frame.add(m, "contrast", expected=[member(m[1]), member(m[2])])
    for role, pattern in _NATURAL.items():
        for m in pattern.finditer(frame.remainder()):
            frame.add(m, role, expected=normalize(m[0]))
    for m in _SIG.finditer(frame.remainder()):
        frame.add(m, "significance", negated=any(m.groups()))


def parse(span, ids, tests, *, scoped=False, custom=()):
    """Return field proposals and an independent description of everything else the author wrote."""
    from . import report_scope

    if "table" in span:
        return _table(span, ids, tests, scoped=scoped, custom=custom)
    frame = _Frame(span["text"], scoped=scoped)
    if scoped and not report_scope.labels(frame):
        return frame.unsafe("invalid_scope")
    if _UNCLEAR.search(frame.remainder()):
        return frame.unsafe()
    depth = 0
    for char in frame.remainder():
        depth += (char in "(（") - (char in ")）")
        if depth < 0:
            return frame.unsafe()
    if depth:
        return frame.unsafe()
    trials = []
    for test in tests:
        trial, policy = _precision(frame.text, test, custom)
        (a, b), _, _ = trial
        if not frame.free(a, b):
            return frame.unsafe()
        frame.add((a, b), "predicate", index=len(trials), **policy)
        frame.tokens.append((a, len(trials)))
        trials.append(trial)
        unit = _UNIT.match(frame.text, b)
        if trial[1] and custom:
            for name, _, label in custom:
                if name == trial[1][0] and label != "1":
                    declared = re.compile(r"\s+(" + re.escape(label) + ")" + ex._END)
                    unit = declared.match(frame.text, b) or unit
                    break
        if unit:
            frame.add(unit.span(1), "unit", expected=unit[1], index=len(trials) - 1)
    _subject(frame, ids)
    _qualifiers(frame, scoped)
    directions = list(_DIRECTION.finditer(frame.remainder()))
    if len(directions) > 1:
        return frame.unsafe()
    if directions and _OTHER_QUANTITY.search(frame.remainder()):
        # A direction of risk, survival or another outcome cannot be inferred from expression.
        directions = []
    for m in directions:
        op = _direction(m)
        frame.add(m, "direction", op=op, index=_direction_index(trials, m.span(), op))
    rest = frame.remainder()
    logic = None
    if _ANY_NOT.search(rest):
        fields = [x[0] for _, x, _ in trials if x]
        if len(fields) != len(trials) or len(fields) != len(set(fields)) or not _global_labels(frame, scoped):
            return frame.unsafe()
        for m in _BOOL.finditer(rest):
            word = m[0].lower()
            frame.tokens.append((m.start(), _LOGICAL.get(word, word if word in "()" else "all")))
            frame.slice(*m.span())
        try:
            logic = _expression([token for _, token in sorted(frame.tokens)])
        except ValueError:
            return frame.unsafe()
    if ex._UNSAFE.search(frame.remainder()):
        return frame.unsafe()
    # Removed or misplaced words must not change a logical expression silently.
    result = frame.finish(logic)
    if logic is not None and result["gaps"]:
        return frame.unsafe()
    return trials, result


def _global_labels(frame, scoped):
    """Only explicit context before the entire expression applies to every Boolean operand."""
    labels = [p for p in frame.parts if p["role"] not in ("predicate", "subject")]
    if not labels:
        return True
    if not scoped or not frame.tokens:
        return False
    start = min(pos for pos, _ in frame.tokens)
    operator = _BOOL.search(frame.remainder(), 0, start)
    boundary = frame.offsets[operator.start() if operator else start]
    return all("expected" in p and p["text"].startswith("[") and p["end"] <= boundary for p in labels)
