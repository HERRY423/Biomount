"""Review the exact public projection. Never copy the parent directory, selectors or arguments."""

from pathlib import Path
import re

from . import claims, evidence_session as capture, execution, session_review
from .predicate_core import claim_id
from .projects import json_bytes


def _allow(value, released):
    if isinstance(value, list):
        for v in value:
            _allow(v, released)
    elif isinstance(value, str) and value not in released:
        raise ValueError("public text must be individually allowlisted")
    elif isinstance(value, dict):
        raise ValueError("only explicit scalars may be promoted")


def _plan(parent, spec):
    if (parent.config["public"] or not isinstance(spec, dict) or set(spec) - {"public_text"} != {"name", "claims", "fields"}
            or not isinstance(spec["fields"], list) or not 1 <= len(spec["fields"]) <= 128
            or not isinstance(spec["claims"], dict) or not 1 <= len(spec["claims"]) <= 64):
        raise ValueError("select named claims and fields in a sealed private session")
    names = list(map(claim_id, spec["claims"].values()))
    if len(set(names)) != len(names) or not spec["claims"].keys() <= parent.rows.keys():
        raise ValueError("expected known private claims and distinct public names")
    released = spec.get("public_text", [])
    if not isinstance(released, list) or not all(isinstance(x, str) and 0 < len(x) <= 160 and x.isprintable()
                                                  for x in released):
        raise ValueError("list each permitted short text value")
    fields, seen = {}, set()
    for field in spec["fields"]:
        if not isinstance(field, dict) or set(field) != {"handle", "path", "as"} or not isinstance(field["path"], list):
            raise ValueError("use handle, path and public alias for each scalar")
        ident = execution.digest([field["handle"], field["path"]])
        label = field["as"]
        if (not isinstance(label, str) or not re.fullmatch("[A-Za-z][A-Za-z0-9_]{0,63}", label)
                or label in seen or ident in fields):
            raise ValueError("choose distinct scalar aliases")
        fields[ident] = label
        seen.add(label)
    resolved, projections, aliases = {}, [], {}
    remaining = 512

    def expression(key):
        nonlocal remaining
        remaining -= 1
        if remaining < 0:
            raise ValueError("split this projection")
        op, children = parent.plan[key]
        if children:
            return [op, *[expression(k) for k in children]]
        node = parent.config["nodes"][key]
        _allow(node["value"], released)
        refs = []
        for i, ref in enumerate(node["inputs"]):
            handle = ref["handle"]
            ident = execution.digest([handle, ref["path"]])
            if ident not in fields:
                raise ValueError("every required scalar must be explicitly released")
            label = fields[ident]
            if handle not in aliases:
                event = parent.sources.events[handle]
                if handle in parent.restricted_handles or event.get("evidence_type") == "in_silico_prior":
                    raise ValueError("sample-derived, private or simulated sources cannot be promoted")
                aliases[handle] = len(projections)
                projections.append(dict(baseline={}, current={}, observed_on=event["observed_on"],
                                        retracted=event["retracted"]))
            index = aliases[handle]
            for side in ("baseline", "current"):
                value = parent.facts[key][side]["observations"][i]["actual"]
                _allow(value, released)
                row = projections[index][side]
                if label in row and json_bytes(row[label]) != json_bytes(value):
                    raise ValueError("ambiguous typed measurement")
                row[label] = value
            resolved[ident] = label
            refs.append([index, label])
        return [node["op"], refs, node["value"]]

    rules = {name: dict(expression=expression(parent.rows[k]["root"]), baseline=parent.rows[k]["baseline"],
                        current=parent.rows[k]["current"]) for k, name in spec["claims"].items()}
    if resolved != fields:
        raise ValueError("remove fields not required by the selected claims")
    return {"name": claim_id(spec["name"]), "projections": projections, "claims": rules,
            "assurance": "reviewed_scalar_projection", "whole_family_exported": False}


def preview(review, spec):
    fresh = session_review.load(review.path, review.pin)
    try:
        raw = json_bytes(spec)
        if len(raw) > 65536:
            raise ValueError("oversized promotion request")
        frozen = claims._decode(raw)
        plan = _plan(fresh, frozen)
        if len(json_bytes(plan)) > 262144:
            raise ValueError("split this projection")
        expected = execution.digest(["biomount.promotion/1", fresh.pin, frozen, plan])
        return dict(public=plan, promotion_sha256=expected)
    except (KeyError, TypeError, AttributeError, RecursionError, OverflowError) as exc:
        raise ValueError("invalid public projection") from exc


def promote(review, root, spec, *, expect_promotion):
    submitted = preview(review, spec)
    if submitted["promotion_sha256"] != expect_promotion:
        raise ValueError("review the exact public projection and pin it before promoting")
    root = Path(root)
    parent = review.path.parent.resolve()
    if root.exists() or root.is_symlink() or parent in root.resolve().parents:
        raise ValueError("choose a new destination outside the private session")
    approved = submitted["public"]
    # No parent hash goes into the public session. Keep the preview receipt privately.
    with capture.Session(approved["name"], root=root, public=True) as dest:
        fields = []
        for item in approved["projections"]:
            field = dest._append("tool", json_bytes(item["current"]), before=json_bytes(item["baseline"]),
                                 observed_on=item["observed_on"], retracted=item["retracted"],
                                 tool="reviewed_projection", arguments_sha256=execution.digest(sorted(item["current"])))
            fields.append(field)

        def rebuild(rule):
            op = rule[0]
            if op in ("all", "any", "not", "merge"):
                return dest._join(op, *(rebuild(child) for child in rule[1:]))
            refs = [fields[group][label]._ref() for group, label in rule[1]]
            return capture.Expression(dest, dict(inputs=refs, op=op, value=rule[2]))

        for name, rule in approved["claims"].items():
            proposal = dest.propose(name, rebuild(rule["expression"]))
            if any(proposal[k] != rule[k] for k in ("baseline", "current")):
                raise ValueError("projection alters the sealed decision")
            dest.confirm(proposal, expect_proposal=proposal["proposal_sha256"])
    return session_review.load(dest.lock, dest.receipt["sha256"])


def command(review, argv):
    import argparse
    import json
    from . import unified
    parser = argparse.ArgumentParser(prog="bm publish --locked FILE --promote-public SPEC", allow_abbrev=False)
    parser.add_argument("--promote-public", required=True, type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--expect-promotion")
    opts = parser.parse_args(argv)
    spec = claims._decode(unified._read(opts.promote_public))
    if bool(opts.out) != bool(opts.expect_promotion):
        parser.error("pair --out with --expect-promotion")
    if opts.out:
        result = promote(review, opts.out, spec, expect_promotion=opts.expect_promotion)
        print(json.dumps({"lock": str(result.path), "sha256": result.pin, "claims": len(result.rows)}))
    else:
        print(json.dumps(preview(review, spec), ensure_ascii=True, indent=2))
    return 0
