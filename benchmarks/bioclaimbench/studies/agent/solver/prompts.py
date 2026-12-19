"""A frozen, typed view of mounted screen results. Never include article text or paths."""

import hashlib
import json
from pathlib import Path

LABELS = {
    "alleles": "VCF frequency and calibration example",
    "changes": "built-in mixed radar example",
    "citations": "literature pack for a separate bibliography",
    "confidence": "complex structure, confidence and binding checks",
    "de": "local expression results without diagnostics",
    "rna": "expression analysis with matched diagnostics",
    "study": "three local study files reviewed together",
    "target": "target dependency and supporting sources",
}

NAMES = tuple(LABELS)
FIELDS = frozenset(
    (
        "counts",
        "status",
        "checks",
        "missing",
        "tested",
        "total",
        "metrics",
        "binding",
        "confidence",
        "patient_weighting_agrees",
    )
)
ORDER = (("bulk", 0), ("select", 0), ("select", 1), ("bulk", 1))
CFG = dict(threads=3, seed=0, temperature=0, max_tokens=56, context=2048)
DESCRIPTION = "Review host-approved public screens. Only exact field values count."


def pack(obj):
    return json.dumps(obj, allow_nan=False, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def pin(data):
    return hashlib.sha256(data if isinstance(data, bytes) else pack(data).encode()).hexdigest()


def file_hash(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def subset(screen):
    return {name: value for name, value in screen.items() if name in FIELDS}


def chat(question, screens=None):
    text = "Question: " + question + "\nReports: " + pack(LABELS) + "\n"
    if screens is None:
        text += "Choose the single best report for this question. Return only its JSON name."
    else:
        text += (
            "Visible evidence: " + pack(screens) + "\n"
            'Return ["report name","field.path",value] for the exact matching field in the evidence. '
            "Use a dot between nested keys. Keep the original type: boolean, number or string. "
            "If no such field is visible return null. Do not infer missing information."
        )
    return (
        "<|im_start|>system\n"
        + DESCRIPTION
        + "<|im_end|>\n<|im_start|>user\n"
        + text
        + "<|im_end|>\n<|im_start|>assistant\n"
    )


def grammar(route=False):
    labels = "name ::= " + " | ".join(json.dumps(pack(n)) for n in NAMES)
    if route:
        return "root ::= name\n" + labels
    return (
        r"""root ::= "null" | "[" ws name ws "," ws path ws "," ws value ws "]"
path ::= "\"" [a-z][a-z0-9_.]{0,63} "\""
value ::= "true" | "false" | "-"? [0-9]{1,7} ("." [0-9]{1,10})? | "\"" [a-z_]{1,32} "\""
ws ::= " "?
"""
        + labels
    )


def read_cases():
    rows = Path(__file__).with_name("cases.jsonl").read_text(encoding="utf8").splitlines()
    return [json.loads(row) for row in rows]
