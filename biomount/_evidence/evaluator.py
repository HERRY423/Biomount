"""Pinned evaluator dialects. Bump semantics on any observable change in a dialect."""

from functools import lru_cache
from hashlib import sha256

from . import execution

SEMANTICS = "1.0.0"
QUANTITATIVE = "1.1.0"

# Explicitly enumerated historical readers. Never accept a digest by copying it
# out of an untrusted lock. Each allowed reader still reconstructs the full lock.
SESSION_040 = "31fc11e73c9733fbe7f638020ea982fb0946394e5ad5684cc1b87a4d096f66d0"
LINKED_040 = "fc7a14cd651afb7216bdad56f6a3a89f3813fc7694a152dbae2adf0fcb2dc77e"
WORKFLOW_040 = "f91958d0801bf827e652ea18180e7cf9594db303300cd33e9a65dfe0949a1705"
PIPELINE_040 = "9617e05f955c43093294adbf5df329d4808475ada72bc7ee15543e7dece77c2c"
EARLIER_LINKED = "d4baffcd4b0f75720430f9f30cdb1f7e8f7d63e38aaf6fdb70a36ba2c4e64679"
EARLIER = "c7f0f2d0dac535a5c03b11173223e1bc092413d8b7d4ee2132379c746ddaa92b"
INITIAL = "f67468b4578f6cb3ad06438a5e05850c2a11b541ad7948a4efe6c0d97fc57cc7"


@lru_cache(maxsize=1)
def vectors():
    """Run executable boundary cases, including missing data and both truth bits."""
    from . import belnap, observed_facts, predicate_core

    truth = {}
    for op, expected in {"all": "0022012322222323", "any": "0101111101231133",
                         "merge": "0123113323233333", "not": "0213"}.items():
        inputs = ([a] for a in belnap.Truth) if op == "not" else (
            [a, b] for a in belnap.Truth for b in belnap.Truth)
        truth[op] = "".join(str(int(belnap.combine(op, args))) for args in inputs)
        if truth[op] != expected:
            raise ValueError("four-state evaluator differs from the contract")
    raw = b"id\tpadj\tlabel\nA\t0.05\tpos\nB\tNA\tdisputed\n"
    sha = sha256(raw).hexdigest()
    event = dict(kind="table", key="id", handle="@e1", baseline=sha, current=sha,
                 where={}, identity=[], check_bh=False, delimiter="\t")
    source = observed_facts.Sources([event], {sha: raw})
    cases = [("A", "padj", "<", .05, "falsified"), ("A", "padj", "<=", .05, "supported"),
             ("A", "padj", "between", [.05, .05], "supported"), ("B", "padj", ">", .01, "undetermined"),
             ("B", "label", "labels", [["pos"], [], ["disputed"]], "conflicted"),
             ("A", "label", "in", ["pos"], "supported")]
    for row, field, op, value, expected in cases:
        result = source.evaluate(dict(inputs=[dict(handle="@e1", path=[row, field])], op=op, value=value))
        if any(item["state"] != expected for item in result.values()):
            raise ValueError("observation evaluator differs from the contract")
    for invalid in ("-1", "1.0001", "inf"):
        try:
            predicate_core._cell(invalid, True, "padj")
        except ValueError:
            continue
        raise ValueError("probability validation differs from the contract")
    return execution.digest([truth, sha, cases, ["-1", "1.0001", "inf"]])


@lru_cache(maxsize=1)
def cache_vectors():
    """The interval calculus belongs to the cache dialect alone."""
    from .epistemic_cache import _implies, _term
    cases = [("<", .001, 1, "<", .05, 1), ("<", .05, 2, "<", .001, 2),
             ("<=", .05, 1, "<", .05, 0), ("<", .05, 1, ">=", .05, 2),
             (">=", 2., 1, ">", 2., 0), (">", 2., 1, ">=", 2., 1),
             (">", 2., 0, "<", 3., 0), ("<", 1., 3, "<", 2., 0)]
    if (any(_implies(*args) != answer for *args, answer in cases)
            or _term("==", 1.) != _term("==", 1) or _term("==", 1) == _term("==", True)
            or _term("in", ["A", "B"]) != _term("in", ["B", "A"])):
        raise ValueError("cache implication differs from the contract")
    return execution.digest([vectors(), cases, _term("==", 1.), _term("==", True), _term("in", ["B", "A"])])


@lru_cache(maxsize=1)
def quantitative_vectors():
    """Keep the original session contract for old locks and ordinary field tests."""
    from . import observed_facts, methodology

    raw = b"id\te\ts\tb\nA\t-2\t.1\t10\nB\t2\t.1\t.1\n"
    pin = sha256(raw).hexdigest()
    event = dict(kind="table", handle="@e1", key="id", identity=[], where={}, check_bh=False,
                 delimiter="\t", current=pin, baseline=pin)
    source = observed_facts.Sources([event], {pin: raw})
    results = []
    for op, cols, value in (("meta", "es", [0, 50]), ("posterior", "b", [.5, .5])):
        refs = [dict(handle="@e1", path=[k, c]) for k in "AB" for c in cols]
        result = source.evaluate(dict(inputs=refs, op=op, value=value))["current"]
        if result["state"] != "conflicted":
            raise ValueError("quantitative conflict differs from the contract")
        results.append([op, value, result["conflict_reason"]])
    printed = [(.01234567, .02469135), (.1234567, .1234567)]
    if methodology.adjustment(printed) != (7, 7):
        raise ValueError("BH rounding differs from the contract")
    return execution.digest([vectors(), pin, results, printed, "bh-half-last-place-v1"])


def contract(dialect, *, quantitative=False):
    if quantitative:
        return {"dialect": dialect, "semantics": QUANTITATIVE, "vectors_sha256": quantitative_vectors()}
    return {"dialect": dialect, "semantics": SEMANTICS,
            "vectors_sha256": cache_vectors() if dialect == "cache" else vectors()}


def pin(dialect, *, quantitative=False):
    return execution.digest(contract(dialect, quantitative=quantitative))


def receipt_pin(*, quantitative=False):
    """Identify the session-to-BCR adapter by its two evidence bits and claim semantics."""
    from . import belnap, claim_fields, claim_v3
    term = {"field": "workflow.cell", "op": "==", "value": 1}
    cases = []
    for state, expected in zip(belnap.Truth, ((False, False), (True, False), (False, True), (True, True))):
        bits = [claim_fields.truth(term, int(v)) for v in (state.support, state.refute)]
        if any(bit is not value for bit, value in zip(bits, expected)):
            raise ValueError("session evidence projection differs from the contract")
        cases.append([state.name, bits])
    return execution.digest([contract("session-receipt", quantitative=quantitative), claim_v3.FORMAT, execution.CLAIM_SEMANTICS, term, cases])


def old_session(requested, config, events):
    if ("priors" in config or any("evidence_type" in x for x in events) or
            len(config["nodes"]) > 4096 or len(config["roots"]) > 2048):
        return None
    linked, reviewed = "links" in config, "reviewed" in config
    if requested == (LINKED_040 if linked else SESSION_040):
        return requested
    if not reviewed and requested == (EARLIER_LINKED if linked else EARLIER):
        return requested
    if (not linked and not reviewed and requested == INITIAL and
            not any(node.get("op") in ("between", "in") for node in config["nodes"].values())):
        return INITIAL
    return None
