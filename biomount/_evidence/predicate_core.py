"""Shared, data-only comparison and input rules for live readers and frozen planning."""

import json
import math
import operator
import re

MAX_BYTES = 4 << 20
OPS = {"==": operator.eq, "!=": operator.ne, ">": operator.gt, ">=": operator.ge,
       "<": operator.lt, "<=": operator.le, "in": lambda actual, expected: actual in expected}


def _unique(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("duplicate JSON key in claim rules")
    return obj


def parse_float(token):
    # A tiny nonzero threshold must not silently become an equality to zero.
    value = float(token)
    if not math.isfinite(value) or (value == 0 and re.search("[1-9]", token.lower().partition("e")[0])):
        raise ValueError("claim number outside the finite floating-point range")
    return value


def _invalid_number(_):
    raise ValueError("non-finite number in claim rules")


def _decode(raw):
    try:
        return json.loads(raw, object_pairs_hook=_unique, parse_float=parse_float, parse_constant=_invalid_number)
    except RecursionError as exc:
        raise ValueError("excessive rules nesting") from exc


def claim_id(value):
    if not isinstance(value, str) or not re.fullmatch(r"[a-zA-Z0-9][A-Za-z0-9_.-]{0,95}", value):
        raise ValueError("invalid claim identifier")
    return value


def _read(path):
    if path.is_symlink() or not path.is_file():
        raise ValueError("expected regular study input")
    with path.open("rb") as stream:
        data = stream.read(MAX_BYTES + 1)
    if len(data) > MAX_BYTES:
        raise ValueError("study input exceeds 4 MiB")
    return data


_DECIMAL = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][+-]?[0-9]+)?").fullmatch


def _cell(value, numeric, name):
    if not numeric or not _DECIMAL(value):
        if value.strip().lower() in {"", "na", "n/a", "nan", "null", "."}:
            return None
        if numeric:
            raise ValueError("expected a decimal cell")
        # Some site-only VEP records have thousands of annotation characters.
        limit = 128 << 10 if name == "INFO" or name.startswith("INFO.") else 500
        if not value.isprintable() or len(value) > limit:
            raise ValueError("invalid text cell")
        return value
    number = parse_float(value)
    if abs(number) >= 2**53 or (name in ("pvalue", "padj", "FDR", "q_value", "AF") and not 0 <= number <= 1):
        raise ValueError("workflow value outside field bounds")
    return number


def is_number(x):
    return (type(x) is float and math.isfinite(x)) or (type(x) is int and abs(x) <= 2**53)
