"""The graph schema checks structure. Semantic validation still starts from the original bytes."""

import json
from pathlib import Path

import pytest

from biomount import claim_dsl, claim_fields, claim_v3, claims
from biomount.projects import json_bytes

ROOT = Path(__file__).resolve().parents[1]
SCHEMA = json.loads((ROOT / "schemas/claim-v3.schema.json").read_bytes())


@pytest.fixture(scope="module")
def validator():
    jsonschema = pytest.importorskip("jsonschema")
    jsonschema.Draft202012Validator.check_schema(SCHEMA)
    return jsonschema.Draft202012Validator(SCHEMA)


def test_contract_names_and_bounds_match_runtime():
    props = SCHEMA["properties"]
    defs = SCHEMA["$defs"]
    assert props["format"]["const"] == claim_v3.FORMAT
    assert props["nodes"]["maxProperties"] == claim_v3.MAX_NODES
    assert props["claims"]["maxItems"] == claim_v3.MAX_CLAIMS
    fields = {k: set(defs[k]["properties"]["field"]["enum"]) for k in ("gap", "comparison", "table")}
    assert fields["table"] == set(claim_fields.TABLES)
    assert fields["gap"] == claims.UNAVAILABLE.keys() - claims.VALID.keys()
    assert fields["comparison"] == claims.VALID.keys() | claim_fields.DIRECT | claim_fields.FREQUENCY_FIELDS
    assert set(defs["comparison"]["properties"]["op"]["enum"]) == claims.OPS.keys()


def test_structural_examples_include_archived_and_imported_graphs(validator):
    variant = "variant/GRCh38/21-25891784-C-T/annotation.json"
    for graph in (
        claim_v3.parse((ROOT / "examples/pillars/rules.json").read_bytes()),
        claim_v3.migrate((ROOT / "examples/hybrid-discovery/claims.json").read_bytes()),
        claim_dsl.compile_rules(f"""
claim app: not(any(clinvar.classification(VCV000018088, gene=APP) in {{P, LP}},
                   literature.retraction(1671712) == true)).
claim population: PM2(record={variant}, stratum=exome, dataset=gnomad_r4, min_an=500, threshold=0.001).
claim table: rna.differential(study=cells-demo, feature_id=f1, cell_type=bulk, column=q_value) < 0.1.
claim effect: rna.differential(study=cells-demo, gene=f1, engine=edgeR, transform=abs).log2fc > 1.
claim transcript: vep.sift(record={variant}, transcript=ENST00000346798) == "tolerated(0.05)".
"""),
    ):
        validator.validate(graph)


def graph(node):
    return {"format": claim_v3.FORMAT, "nodes": {"a": node}, "claims": [{"id": "test", "root": "a"}]}


@pytest.mark.parametrize("node", [
    {}, {"all": []}, {"all": ["a", "a"]}, {"any": "a"}, {"not": ["a"]}, {"not": "a", "all": ["a"]},
    {"not": "a\n"}, {"field": "criterion.PP3", "record": "gene/APP/record.json", "value": True},
    {"field": "other", "record": "gene/APP/record.json", "op": "==", "value": 1},
    {"field": "clinvar.review_status", "record": "gene/APP/record.json", "op": "==", "value": 1},
])
def test_schema_and_runtime_reject_invalid_shapes(validator, node):
    assert not validator.is_valid(graph(node))
    with pytest.raises(ValueError):
        claim_v3.parse(json_bytes(graph(node)))


@pytest.mark.parametrize("node", [
    {"not": "a"}, {"all": ["unresolved"]},
    {"field": "clinvar.review_status", "record": "gene/APP/record.json", "variation_id": 18088,
     "op": ">=", "value": 5},
])
def test_parse_enforces_semantics_after_structural_validation(validator, node):
    validator.validate(graph(node))
    with pytest.raises(ValueError):
        claim_v3.parse(json_bytes(graph(node)))
