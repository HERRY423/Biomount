"""Offline tests: input parsing and the MCP stdio protocol surface mcpfs relies on.

    python3 -m pytest -q tests/test_offline.py      (or: python3 tests/test_offline.py)
"""

import csv
import hashlib
import io
import json
import os
import subprocess
import sys
import tempfile
from contextlib import redirect_stdout
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import quote
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from biomount import dossier as dossiers, fetch, server, tools  # noqa: E402
from biomount.__main__ import main  # noqa: E402
from biomount.config import CONFIG  # noqa: E402


def test_parsers():
    assert tools.parse_vcflike("chr17:7674220:C:T") == ("17", 7674220, "C", "T")
    assert tools.parse_vcflike("17-7674220-C-T") == ("17", 7674220, "C", "T")
    assert tools.parse_vcflike("X 100 A G") == ("X", 100, "A", "G")
    assert tools.parse_vcflike("chrM-10-A-G")[0] == "MT"
    assert tools.parse_vcflike("NM_000546.6:c.743G>A") is None
    assert tools.UNIPROT_ACC.match("P04637") and tools.UNIPROT_ACC.match("P04637-2")
    assert tools.UNIPROT_ACC.match("A0A024R161")
    assert not tools.UNIPROT_ACC.match("TP53")
    assert tools.REGION.match("chr17:7,674,200-7,674,240")
    assert tools._split_variants("a, b;c\n") == ["a", "b", "c"]
    assert tools._mygene_query("ENSG00000141510.18") == "ensembl.gene:ENSG00000141510"
    assert tools._mygene_query("7157") == "entrezgene:7157"
    t = tools.to_tsv([{"a": 1, "b": [1, 2], "c": True}, {"a": None}]).text
    assert t == "a\tb\tc\n1\t1;2\ttrue\n\t\t\n"


def test_input_errors():
    for fn, args in [
        (tools.variant_annotate, {"variant": "nonsense"}),
        (tools.region_sequence, {"region": "chr1:5-1"}),
        (tools.region_sequence, {"region": "chr1:1-99999999"}),
        (tools.gnomad_variant, {"variant": "TP53"}),
        (tools.compound_lookup, {}),
    ]:
        try:
            fn(args)
        except tools.ToolInputError:
            continue
        raise AssertionError(f"{fn.__name__} accepted {args}")


def _rpc(lines):
    env = {**os.environ, "PYTHONPATH": str(ROOT), "BIOMOUNT_CACHE_DIR": tempfile.mkdtemp()}
    p = subprocess.run([sys.executable, "-m", "biomount", "serve", "--classic"], input="\n".join(map(json.dumps, lines)) + "\n",
                       capture_output=True, text=True, env=env, timeout=60)
    return {m["id"]: m for m in map(json.loads, p.stdout.splitlines())}


def test_protocol():
    out = _rpc([
        {"jsonrpc": "2.0", "id": 0, "method": "server/discover", "params": {}},
        {"jsonrpc": "2.0", "id": 1, "method": "initialize",
         "params": {"protocolVersion": "2025-11-25", "capabilities": {}, "clientInfo": {"name": "t", "version": "0"}}},
        {"jsonrpc": "2.0", "method": "notifications/initialized"},
        {"jsonrpc": "2.0", "id": 2, "method": "tools/list", "params": {}},
        {"jsonrpc": "2.0", "id": 3, "method": "resources/list", "params": {}},
        {"jsonrpc": "2.0", "id": 4, "method": "skills/list", "params": {}},
        {"jsonrpc": "2.0", "id": 5, "method": "resources/read", "params": {"uri": "skill://variant-annotation/SKILL.md"}},
        {"jsonrpc": "2.0", "id": 6, "method": "tools/call", "params": {"name": "variant_annotate", "arguments": {"variant": "x"}}},
        {"jsonrpc": "2.0", "id": 7, "method": "resources/read", "params": {"uri": "bio://nope"}},
        {"jsonrpc": "2.0", "id": 8, "method": "resources/templates/list", "params": {}},
    ])
    assert out[0]["error"]["code"] == -32601  # mcpfs falls back to initialize
    init = out[1]["result"]
    assert init["protocolVersion"] == "2025-11-25"
    # mcpfs panics unless the skills extension settings contain directoryRead
    assert "directoryRead" in init["capabilities"]["extensions"]["io.modelcontextprotocol/skills"]
    names = {t["name"] for t in out[2]["result"]["tools"]}
    assert {"gene_lookup", "variant_annotate", "gnomad_variant", "clinvar_search"} <= names
    for t in out[2]["result"]["tools"]:
        assert t["inputSchema"]["type"] == "object" and "/" not in t["name"]
    uris = [r["uri"] for r in out[3]["result"]["resources"]]
    assert "bio://gene/TP53/summary.md" in uris and len(uris) == len(set(uris))
    skill = next(s for s in out[4]["result"]["skills"] if s["uri"] == "skill://variant-annotation/SKILL.md")
    entry = next(f for f in skill["resources"] if f["uri"] == skill["uri"])
    text = out[5]["result"]["contents"][0]["text"]
    assert entry["digest"] == "sha256:" + hashlib.sha256(text.encode()).hexdigest()
    assert entry["size"] == len(text.encode())
    assert skill["frontmatter"]["name"] == "variant-annotation"
    assert out[6]["result"]["isError"] is True
    assert out[7]["error"]["code"] == -32002
    assert out[8]["result"]["resourceTemplates"]


def test_variant_ref_validation_preserves_batch_rows():
    submitted = []

    def upstream(requests):
        answers = []
        for request in requests:
            body = json.loads(request.body)
            if request.url.endswith("/sequence/region/human"):
                answers.append([{"query": "1:100..100:1", "seq": "G"},
                                {"query": "1:101..101:1", "seq": "A"}])
            else:
                submitted.extend(body["variants"])
                answers.append([{"input": line, "seq_region_name": "1", "start": 101, "end": 101,
                                 "assembly_name": "GRCh38", "allele_string": "A/G",
                                 "transcript_consequences": [{"variant_allele": "G", "hgvsp": "fixture"}]}
                                for line in body["variants"] if line.split()[4] == "G"])
        return answers

    variants = "1-100-A-T,1-101-A-G,1-102-A-C,1-101-A-T,1-101-A-G"
    with patch.object(tools, "fetch_many", side_effect=upstream):
        result = server.call_tool("variant_annotate", {"variant": variants}, None)
        rows = result["structuredContent"]["results"]
        assert [row["input"] for row in rows] == variants.split(",")
        assert [row["annotation_status"] for row in rows] == [
            "ref_mismatch", "annotated", "ref_unavailable", "no_annotation", "annotated",
        ]
        assert rows[0]["ref_check"].startswith("MISMATCH") and not rows[0]["transcripts"]
        assert rows[2]["ref_check"] == "UNAVAILABLE" and not rows[2]["transcripts"]
        assert rows[1]["ref_check"] == "ok" and rows[1]["transcripts"][0]["hgvsp"] == "fixture"
        assert [line.split()[1:2] + line.split()[3:5] for line in submitted] == [
            ["101", "A", "G"], ["101", "A", "T"],
        ]
        submitted.clear()
        rejected = server.call_tool("variant_annotate", {"variant": "1-100-A-T", "format": "tsv"}, None)
        assert not submitted
        table = list(csv.DictReader(io.StringIO(rejected["content"][0]["text"]), delimiter="\t"))
        assert table[0]["annotation_status"] == "ref_mismatch" and not table[0]["hgvsp"]
        assert list(table[0]) == tools.VEP_COLUMNS


def test_variant_evidence_is_specific_to_allele():
    position = {"seq_region_name": "1", "start": 100, "end": 100, "strand": 1}
    variants = [{
        **position, "input": "rs1234", "assembly_name": "GRCh38", "allele_string": "A/G/T",
        "transcript_consequences": [
            {"variant_allele": "G", "canonical": 1, "transcript_id": "G-only"},
            {"variant_allele": "T", "mane_select": "test", "transcript_id": "T-only"},
        ],
        "colocated_variants": [
            {**position, "id": "other", "allele_string": "A/C", "clin_sig": ["unrelated"],
             "frequencies": {"C": {"gnomade": 0.23}}},
            {**position, "id": "multi", "allele_string": "A/G/T", "clin_sig": ["ambiguous"],
             "frequencies": {"G": {"gnomade": 0.01}, "T": {"gnomade": 0.08}}},
            {**position, "id": "reverse", "allele_string": "T/C", "strand": -1,
             "clin_sig": ["G-specific"], "frequencies": {"C": {"gnomadg": 0.02}}},
            {**position, "id": "conflict", "allele_string": "A/T", "frequencies": {"T": {"gnomade": 0.09}}},
            {**position, "id": "unknown", "allele_string": "COSMIC_MUTATION", "clin_sig": ["unknown"]},
            {**position, "start": 101, "id": "adjacent", "allele_string": "A/G",
             "frequencies": {"G": {"gnomadg": 0.4}}},
        ],
    }]
    with patch.object(tools, "fetch_many", side_effect=lambda requests: [variants] if requests else []):
        response = server.call_tool("variant_annotate", {"variant": "rs1234"}, None)
    g, t = response["structuredContent"]["results"]
    assert g["allele"] == "G" and t["allele"] == "T"
    assert g["transcripts"][0]["transcript_id"] == "G-only"
    assert t["transcripts"][0]["transcript_id"] == "T-only"
    assert g["existing_ids"] == ["multi", "reverse"] and t["existing_ids"] == ["conflict", "multi"]
    assert g["gnomad_exomes_af"] == 0.01 and g["gnomad_genomes_af"] == 0.02
    assert t["gnomad_exomes_af"] is None and t["frequency_conflicts"] == ["gnomade"]
    assert g["clinvar_significance"] == ["G-specific"] and t["clinvar_significance"] == []
    anchored = tools._allele_identity(position, "ACG", "AG")
    assert anchored == tools._allele_identity({**position, "start": 101}, "C", "-")


def test_public_provenance_and_old_cache():
    key = "fixture-ncbi-key"
    email = "fixture@example.invalid"
    with tempfile.TemporaryDirectory() as folder, patch.object(CONFIG, "ncbi_api_key", key), \
            patch.object(CONFIG, "contact_email", email):
        path = Path(folder) / "cache.sqlite"
        original = fetch.Request(fetch.ncbi("esearch.fcgi", db="clinvar", term="HBB[gene]"), "NCBI").wire_url()
        old = fetch.Cache(path)
        with old._db:
            old._db.execute("PRAGMA user_version=0")
            old._db.execute("INSERT INTO http VALUES (?, ?, ?, ?)", ("old", original, 123, b"old"))
            old._db.execute("INSERT INTO http VALUES (?, ?, ?, ?)", ("echo", original, 123, key.encode()))
        old._db.close()
        cache = fetch.Cache(path)
        body = b'{"esearchresult":{"idlist":[],"count":"0"}}'
        try:
            assert cache._db.execute("SELECT url, body FROM http WHERE key = 'old'").fetchone() == (
                fetch.public_url(original), b"old",
            )
            assert cache._db.execute("SELECT 1 FROM http WHERE key='echo'").fetchone() is None
            with patch.object(fetch, "_cache", cache), patch.object(fetch, "_http", return_value=body) as http:
                result = server.call_tool("clinvar_search", {"query": "HBB[gene]"}, None)
                actual = http.call_args.args[0]
                assert key not in actual.url and key in actual.wire_url() and quote(email, safe="") in actual.wire_url()
                source = result["structuredContent"]["provenance"]["sources"][-1]
                assert source["url"] == "https://eutils.ncbi.nlm.nih.gov" and source["method"] == "GET"
                assert source["payload_mac"].startswith("hmac-sha256:")
                assert source["response_sha256"] == hashlib.sha256(body).hexdigest()
                assert key not in json.dumps(result) and "email=" not in json.dumps(result)
                with patch.object(CONFIG, "ncbi_api_key", "rotated-fixture-key"):
                    again = server.call_tool("clinvar_search", {"query": "HBB[gene]"}, None)
                assert again["structuredContent"]["provenance"]["sources"][0]["from_cache"]
                assert http.call_count == 2  # metadata and data are both reusable after key rotation
                urls = [row[0] for row in cache._db.execute("SELECT url FROM http")]
                assert all("api_key=" not in url and "email=" not in url for url in urls)
        finally:
            cache._db.close()

    error = HTTPError(original, 400, "Bad Request", {}, io.BytesIO(original.encode()))
    with patch.object(CONFIG, "ncbi_api_key", key), patch.object(CONFIG, "contact_email", email), \
            patch.object(fetch, "_throttle"), patch.object(fetch, "_open_request", side_effect=error):
        try:
            fetch._http(fetch.Request(original, "NCBI"))
        except fetch.UpstreamError as exc:
            assert not isinstance(exc, fetch.NotFound)
            assert key not in str(exc) and quote(email, safe="") not in str(exc)
        else:
            raise AssertionError("HTTP error was not raised")


def test_text_exports_include_provenance_on_request():
    fasta = b">fixture\nACGT\n"
    with tempfile.TemporaryDirectory() as folder:
        cache = fetch.Cache(Path(folder) / "cache.sqlite")
        try:
            with patch.object(fetch, "_cache", cache), patch.object(fetch, "_http", return_value=fasta):
                request = {"name": "protein_sequence", "arguments": {"protein": "P69905"}}
                raw = server.handle("tools/call", request, [None])
                assert raw["content"][0]["text"] == fasta.decode()
                assert raw["_meta"]["biomount/provenance"]["sources"][0]["response_sha256"] == hashlib.sha256(fasta).hexdigest()
                out = io.StringIO()
                with redirect_stdout(out):
                    assert main(["call", "protein_sequence", "--protein", "P69905", "--with_provenance"]) == 0
                envelope = json.loads(out.getvalue())
                assert envelope["text"] == fasta.decode() and envelope["mime_type"] == "text/x-fasta"
                assert envelope["provenance"]["sources"][0]["from_cache"]
            clinvar = b'{"esearchresult":{"idlist":[],"count":"0"}}'
            with patch.object(fetch, "_cache", cache), patch.object(fetch, "_http", return_value=clinvar):
                params = {"query": "HBB[gene]", "format": "tsv"}
                raw = server.call_tool("clinvar_search", params, None)
                wrapped = server.call_tool("clinvar_search", {**params, "with_provenance": True}, None)
                envelope = wrapped["structuredContent"]
                assert envelope["text"] == raw["content"][0]["text"]
                assert envelope["mime_type"] == "text/tab-separated-values"
                assert envelope["provenance"]["sources"][0]["from_cache"]
                assert "with_provenance" not in params
        finally:
            cache._db.close()


def test_dossier_distinguishes_missing_data_and_upstream_errors():
    with patch.object(dossiers, "gene_record", return_value={"symbol": "HBB"}), \
            patch.object(dossiers, "protein_lookup", side_effect=fetch.UpstreamError("fixture unavailable")), \
            patch.object(dossiers, "gnomad_constraint", return_value={"found": False}), \
            patch.object(dossiers, "fetch", return_value={"esearchresult": {"count": "0"}}):
        result = server.handle("resources/read", {"uri": "bio://gene/HBB/record.json"}, [None])
        dossier = json.loads(result["contents"][0]["text"])
        components = dossier["components"]
        assert dossier["protein"] is None and components["protein"]["status"] == "upstream_error"
        assert dossier["gnomad_constraint"] is None and components["gnomad_constraint"]["status"] == "not_found"
        assert components["clinvar_counts"]["status"] == "ok"
        assert list(dossier["clinvar_counts"].values()) == [0, 0, 0]
        summary = server.handle("resources/read", {"uri": "bio://gene/HBB/summary.md"}, [None])
        text = summary["contents"][0]["text"]
        assert "protein: upstream_error" in text and "gnomad_constraint: not_found" in text
    with patch.object(tools, "fetch", return_value={"errors": [{"message": "fixture backend unavailable"}]}):
        result = server.call_tool("gnomad_constraint", {"gene": "HBB"}, None)
        assert result["isError"] and result["content"][0]["text"].startswith("upstream error:")


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok", name)
