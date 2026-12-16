"""Compatibility checks for the MCP registry and its lazy query modules."""

import gzip
import hashlib
from itertools import islice
import json
import os
from pathlib import Path
import subprocess
import sys
from unittest.mock import Mock

from biomount import execution, policy, server, tools
from biomount.config import RuntimeConfig, runtime


def test_offline_catalog_matches_pre_split_pages():
    with runtime(RuntimeConfig(mode="offline")), policy.mount("offline"):
        first = server.handle("tools/list", {}, [None])
        last = server.handle("tools/list", {"cursor": first["nextCursor"]}, [None])
    names = [item["name"] for item in first["tools"] + last["tools"]]
    assert names == list(tools.TOOLS)
    for name in names[:18]:  # The remaining spatial and RNA tools use closures.
        assert tools.TOOLS[name].fn is getattr(tools, name)
    # Include cursor, order, annotations and schema text in the wire contract.
    raw = json.dumps([first, last], ensure_ascii=False, separators=(",", ":")).encode()
    assert hashlib.sha256(raw).hexdigest() == "d42c2914d81c6c1390c9114da7ef119419d8937ad935063f1804c69704ca92b5"


def test_catalog_discovery_and_first_query_in_fresh_process(tmp_path):
    env = {key: value for key, value in os.environ.items() if not key.startswith("BIOMOUNT_")}
    env.update(BIOMOUNT_MODE="offline", BIOMOUNT_DATA_DIR=str(tmp_path / "data"),
               BIOMOUNT_CACHE_DIR=str(tmp_path / "cache"))
    code = """
import sys
from biomount import server, tools

def loaded():
    return {m for m in sys.modules if m.startswith("biomount.") and m.endswith("_queries")}

assert "_gnomad_id" in dir(tools)
assert server.handle("tools/list", {}, [None])["tools"]
assert not loaded()
gene = server.call_tool("gene_lookup", {"gene": "HBB"}, None)["structuredContent"]
assert gene["entrez_id"] == 3043
assert loaded() == {"biomount.gene_queries"}
"""
    subprocess.run([sys.executable, "-c", code], env=env, check=True, timeout=30)


def test_query_implementations_contribute_to_software_digest():
    files = execution._installed()
    for module in set(tools._QUERY_HELPERS.values()):
        path = Path(tools.__file__).parent / "_catalog" / (module + ".py")
        expected = hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
        assert files[path.name] == expected


def test_loaded_query_uses_current_fetch_override(monkeypatch):
    for count in (3, 7):
        fetch = Mock(return_value={"esearchresult": {"count": str(count), "idlist": []}})
        monkeypatch.setattr(tools, "fetch", fetch)
        assert tools.pubmed_search({"query": "HBB"})["total_matches"] == count
        fetch.assert_called_once()


def test_variant_and_clinical_entry_points_share_upstream_ids(upstream, tmp_path):
    with gzip.open(upstream("clinvar_20261208_papu.vcf.gz"), "rt") as handle:
        rows = islice((line.split("\t") for line in handle if not line.startswith("#")), 2)
        ids = ["-".join((chrom, pos, ref, alt)) for chrom, pos, _, ref, alt, *_ in rows]
    assert ids == ["Y-284151-T-A", "Y-284165-A-G"]
    with runtime(RuntimeConfig(mode="offline", data_dir=tmp_path, cache_dir=tmp_path / "cache")):
        result = server.call_tool("variant_normalize", {"variant": ",".join(ids)}, None)["structuredContent"]
    assert result["provenance"]["sources"] == []
    assert [tools._gnomad_id(row["input"]) for row in result["results"]] == [(v, None) for v in ids]
