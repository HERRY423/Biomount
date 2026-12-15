"""Deterministic, offline grading against the evidence and contract in a pinned snapshot."""

import json

from .resources import ResourceNotFound

PREFIX = "skills/variant-annotation/references/"
DIALECT = "https://json-schema.org/draft/2020-12/schema"
TYPES = {"object": dict, "array": list, "string": str, "null": type(None)}


def parse_submission(text):
    def unique(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"duplicate JSON submission key: {key}")
            result[key] = value
        return result

    def nonfinite(value):
        raise ValueError(f"invalid JSON number: {value}")

    return json.loads(text, object_pairs_hook=unique, parse_constant=nonfinite)


def _contract(snapshot):
    snapshot.verify()
    try:
        rubric = json.loads(snapshot.read(PREFIX + "rubric.json")[1])
        if rubric["format"] != "biomount.variant-audit.v1" or rubric["schema"] != "submission.schema.json":
            raise ValueError("unsupported frozen evaluation contract")
        schema = json.loads(snapshot.read(PREFIX + rubric["schema"])[1])
    except ResourceNotFound:
        raise ValueError("this snapshot predates the variant evaluation contract") from None
    if schema.get("$schema") != DIALECT:
        raise ValueError("unsupported frozen schema dialect")
    fields = rubric["fields"]
    if (not isinstance(fields, list) or not fields or not all(isinstance(f, str) for f in fields)
            or len(set(fields)) != len(fields) or not isinstance(rubric["defaults"], dict)
            or not set(rubric["defaults"]) <= set(fields)):
        raise ValueError("invalid frozen rubric fields")
    _check_schema(schema)
    return rubric, schema


def _check_schema(node):
    # Closed, non-executable subset of JSON Schema used by the frozen v1 contract.
    allowed = {"$schema", "title", "type", "properties", "required", "additionalProperties", "items", "minItems"}
    if not isinstance(node, dict) or set(node) - allowed:
        raise ValueError("unsupported keyword in frozen schema")
    kinds = node.get("type")
    kinds = kinds if isinstance(kinds, list) else [kinds]
    if not kinds or any(k not in TYPES for k in kinds):
        raise ValueError("unsupported type in frozen schema")
    if "object" in kinds:
        if (not isinstance(node.get("properties"), dict) or node.get("additionalProperties") is not False
                or not isinstance(node.get("required"), list) or not set(node["required"]) <= set(node["properties"])):
            raise ValueError("invalid frozen object schema")
        for child in node["properties"].values():
            _check_schema(child)
    if "array" in kinds:
        if type(node.get("minItems", 0)) is not int or node.get("minItems", 0) < 0:
            raise ValueError("invalid frozen array schema")
        _check_schema(node.get("items"))


def _schema_errors(value, schema, path="$"):
    kinds = schema["type"] if isinstance(schema["type"], list) else [schema["type"]]
    if type(value) not in [TYPES[k] for k in kinds]:
        yield f"{path}: expected {' or '.join(kinds)}"
    elif isinstance(value, dict):
        props = schema["properties"]
        for key in sorted(set(schema["required"]) - set(value)):
            yield f"{path}.{key}: missing"
        for key in sorted(set(value) - set(props)):
            yield f"{path}.{key}: unexpected"
        for key in sorted(set(props) & set(value)):
            yield from _schema_errors(value[key], props[key], f"{path}.{key}")
    elif isinstance(value, list):
        if len(value) < schema.get("minItems", 0):
            yield f"{path}: too few items"
        for i, item in enumerate(value):
            yield from _schema_errors(item, schema["items"], f"{path}[{i}]")


def describe(snapshot):
    rubric, schema = _contract(snapshot)
    return {"snapshot_id": snapshot.id, "task": rubric["task"], "schema": schema,
            "rubric_sha256": snapshot.files[PREFIX + "rubric.json"]["sha256"],
            "schema_sha256": snapshot.files[PREFIX + rubric["schema"]]["sha256"]}


def _expected(snapshot, rubric):
    index = json.loads(snapshot.read("evidence.json")[1])
    expected = {}
    for record in index["records"]:
        if record["kind"] != "variant":
            continue
        path = record["path"]
        if path not in snapshot.manifest["evidence"]:
            raise ValueError("variant is outside the frozen evidence index")
        rows = json.loads(snapshot.read(path)[1])["results"]
        for row in rows:
            citation = (path, row["input"])
            if citation in expected:
                raise ValueError("ambiguous input row in frozen variant audit")
            missing = set(rubric["fields"]) - set(row) - set(rubric["defaults"])
            if missing:
                raise ValueError("frozen variant record lacks rubric fields: " + ", ".join(sorted(missing)))
            expected[citation] = {k: row.get(k, rubric["defaults"].get(k)) for k in rubric["fields"]}
    if not expected:
        raise ValueError("the frozen project contains no variant results to grade")
    return expected


def grade(snapshot, submission):
    rubric, schema = _contract(snapshot)
    expected = _expected(snapshot, rubric)
    errors = list(_schema_errors(submission, schema))
    result = {"snapshot_id": snapshot.id, "rubric": rubric["format"],
              "schema_sha256": snapshot.files[PREFIX + rubric["schema"]]["sha256"],
              "rubric_sha256": snapshot.files[PREFIX + "rubric.json"]["sha256"],
              "schema_errors": errors, "errors": [], "correct": 0,
              "total": len(expected) * (len(rubric["fields"])+1), "pass": False}
    if errors:
        return result
    if submission["snapshot_id"] != snapshot.id:
        result["errors"].append({"reason": "wrong_snapshot"})
        return result
    seen = set()
    for row in submission["variants"]:
        key = row["path"], row["input"]
        where = {"path": key[0], "input": key[1]}
        if key not in expected or key in seen:
            result["errors"].append({**where, "reason": "duplicate" if key in seen else "unrecognized_citation"})
            continue
        seen.add(key)
        if row["sha256"] != snapshot.files[key[0]]["sha256"]:
            result["errors"].append({**where, "reason": "wrong_evidence_digest"})
            continue
        result["correct"] += 1
        for field, value in expected[key].items():
            if type(row[field]) is type(value) and row[field] == value:
                result["correct"] += 1
            else:
                result["errors"].append({**where, "field": field, "reason": "wrong_value"})
    for path, item in sorted(set(expected) - seen):
        result["errors"].append({"path": path, "input": item, "reason": "missing_row"})
    result["pass"] = not result["errors"]
    return result
