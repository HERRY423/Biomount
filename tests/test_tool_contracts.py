"""Check the MCP wire results against the contracts returned by discovery."""

import json
from types import SimpleNamespace

import pytest

from benchmarks.report_adversarial import ROOT, RULES, hybrid
from biomount import observatory, server, tools, verification_tools, workspace
from biomount.config import RuntimeConfig, runtime
from biomount.local import literature
from biomount.projects import PROJECT_FORMAT, Project
from examples.observatory.demo import inputs


def _catalog(**scope):
    params = {}
    result = {}
    while True:
        page = server.handle("tools/list", params, [None], **scope)
        for item in page["tools"]:
            assert item["name"] not in result
            result[item["name"]] = item
        if "nextCursor" not in page:
            return result
        params = {"cursor": page["nextCursor"]}


@pytest.mark.parametrize("mode,allow,sample,network", [
    ("open", False, False, True), ("private", False, False, False),
    ("private", True, False, True), ("private", True, True, False), ("offline", True, False, False),
])
def test_data_hints_follow_effective_project_policy(mode, allow, sample, network):
    project = Project.parse({"format": PROJECT_FORMAT, "name": "panel", "assembly": "GRCh38", "genes": ["HBB"],
                             "privacy": mode, "allow_public_ids": allow, "sample_derived": ["genes"] if sample else []})
    with runtime(RuntimeConfig(mode="open")):
        catalog = _catalog(project=project)
    assert set(catalog) == set(tools.TOOLS)
    for name, item in catalog.items():
        local = name.startswith(("spatial_", "rna_", "scrna_", "literature_")) or name == "pathway_enrichment"
        assert item["annotations"] == {"readOnlyHint": True, "destructiveHint": False, "idempotentHint": True,
                                       "openWorldHint": network and not local}
        assert item["outputSchema"]["type"] == "object"


def _validate(item, args, **scope):
    validator = pytest.importorskip("jsonschema").Draft202012Validator
    for key in ("inputSchema", "outputSchema"):
        validator.check_schema(item[key])
    validator(item["inputSchema"]).validate(args)
    result = server.handle("tools/call", {"name": item["name"], "arguments": args}, [None], **scope)
    assert not result.get("isError"), result
    data = result["structuredContent"]
    check = validator(item["outputSchema"])
    check.validate(data)
    assert not check.is_valid({})
    content, = result["content"]
    if set(data) == {"text", "mime_type"}:
        assert content["text"] == data["text"]
    else:
        assert json.loads(content["text"]) == data
    return data


def test_catalog_text_table_and_json_results(tmp_path, monkeypatch):
    # Exercise actual adapters with isolated source responses, including empty searches.
    def source(req):
        if req.parse == "text":
            return ">record\nA\n"
        if req.source == "gnomAD GraphQL":
            return {"data": {"variant": None, "gene": None}}
        if req.source == "PubChem PUG REST":
            return {"PropertyTable": {"Properties": [{"CID": 2244, "MolecularWeight": "180.16"}]}}
        assert req.source in ("NCBI PubMed", "NCBI ClinVar")
        return {"esearchresult": {"count": "0", "idlist": []}}

    monkeypatch.setattr(tools, "fetch", source)
    monkeypatch.setattr(tools, "try_fetch", lambda req, fallback: fallback)
    monkeypatch.setattr(tools, "fetch_many", lambda requests: [{} for _ in requests])
    network = {"network": "vep-mane"}
    examples = {
        **{name: {"protein": "P68871"} for name in ("protein_sequence", "protein_lookup", "structure_search", "pathways")},
        "region_sequence": {"region": "11:5227002-5227002"},
        "gnomad_variant": {"variant": "rs334"}, "gnomad_constraint": {"gene": "HBB"},
        "compound_lookup": {"cid": 2244}, "pubmed_search": {"query": "HBB"}, "clinvar_search": {"query": "HBB"},
        "literature_network": network, "literature_paper": {**network, "paper": "W2417483443"},
        "literature_path": {**network, "from_paper": "W2417483443", "to_paper": "W4224014283"},
        "literature_export": {**network, "papers": "W2417483443"},
    }
    with runtime(RuntimeConfig(mode="open", data_dir=tmp_path / "data", cache_dir=tmp_path / "cache")):
        literature.install([ROOT / "sample/vep-mane.inciteful.json"], "r1")
        catalog = _catalog()
        for name, args in examples.items():
            item = catalog[name]
            properties = item["inputSchema"]["properties"]
            variants = [{}]
            if "view" in properties:
                variants.append({"view": "compact"})
            if "tsv" in properties.get("format", {}).get("enum", ()):
                variants.append({"format": "tsv"})
            for variant in variants:
                for wrapped in (False, True):
                    _validate(item, {**args, **variant, "with_provenance": wrapped})
        error = server.call_tool("gene_lookup", {}, None)
        assert error["isError"] and "structuredContent" not in error


@pytest.mark.parametrize("watch", [False, True])
def test_workspace_contracts_with_real_report_and_optional_feed(tmp_path, watch):
    if watch:
        pytest.importorskip("pyarrow")
    with runtime(RuntimeConfig(mode="offline", data_dir=tmp_path / "data")):
        base = hybrid(tmp_path)
        out = tmp_path / "comparison"
        workspace.build(base, base, out)
        options = SimpleNamespace(workspace=out, report_rules=RULES, watch_observatory=None)
        if watch:
            inputs(tmp_path)
            options.watch_observatory = tmp_path / "feed"
            options.watch_expect = observatory.build(tmp_path / "baseline", tmp_path / "current", "2026-12-01",
                                                     options.watch_observatory)["release_id"]
            options.watch_allow_sample, options.watch_trusted_root, options.watch_max_age_days = True, None, None
        view = verification_tools.open_workspace(options)
        catalog = _catalog(snapshot=view)
        premise = _validate(catalog["list_claims"], {}, snapshot=view)["claims"][0]
        template = _validate(catalog["report_template"], {}, snapshot=view)["template"]
        draft = _validate(catalog["draft_claim"], {"id": premise["id"], "premise": 1}, snapshot=view)
        validator = pytest.importorskip("jsonschema").Draft202012Validator(catalog["draft_claim"]["outputSchema"])
        assert not validator.is_valid({**draft, "human_endorsed": True})
        assert not validator.is_valid({**draft, "review": {}})
        assert not validator.is_valid({**draft, "review": {"status": "verified"}})
        validator.validate({**draft, "review": {"status": "confirmed_for_review"}})
        comparison = _validate(catalog["evaluate_claims"], {}, snapshot=view)
        proof = _validate(catalog["verify_report"], {"template": template}, snapshot=view)
        assert comparison["evaluation_id"] == proof["evaluation_id"]
        assert ("watch_check" in catalog) == watch
        if watch:
            audit = _validate(catalog["watch_check"], {}, snapshot=view)
            assert audit["feed_id"] == options.watch_expect
        for name in catalog:
            result = server.handle("tools/call", {"name": name, "arguments": {"path": "unexpected"}},
                                   [None], snapshot=view)
            assert result["isError"] and "structuredContent" not in result
