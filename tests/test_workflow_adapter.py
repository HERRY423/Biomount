"""Exercise real pipeline metadata and keep the workflow boundary explicit."""

from hashlib import sha256
import json
from pathlib import Path
import runpy
import shutil

import pytest

from biomount import brief_cli, workflow_adapter as adapter


def arguments(tmp_path, params, name="sarek"):
    source = tmp_path / "params.json"
    source.write_text(json.dumps(params), encoding="utf-8")
    return ["--workflow", f"nf-core/{name}", "--revision", "3.5.1", "--root", str(tmp_path),
            "--params", str(source), "--out", str(tmp_path / "biomount.lock")]


def test_sarek_refs_replay_and_never_export_config(tmp_path, upstream):
    source = upstream("split-vep.2.vcf")
    trace = upstream("wow-sarek-trace.csv")
    cache = tmp_path / "vep"
    cache.mkdir()
    (cache / "version").write_bytes(b"115")
    shutil.copyfile(source, tmp_path / source.name)
    options = arguments(tmp_path, {"vep_cache": "vep", "vep_cache_version": 115, "input": "secret",
                                    "gnomad_vcf": source.name, "token": "sensitive"}) + ["--trace", str(trace)]
    # The fixture is a VEP output. The role here is user-declared, independent of provider identity.
    assert brief_cli.main(["lock", *options]) == 0
    target = tmp_path / "biomount.lock"
    raw = target.read_bytes()
    lock = json.loads(raw)
    assert b"secret" not in raw and b"sensitive" not in raw and b"/input/data/" not in raw
    assert lock["nextflow"]["counts"] == {"COMPLETED": 121, "FAILED": 1}
    assert lock["nextflow"]["attribution"] == "unassigned"
    assert lock["references"]["vep_cache"]["files"] == 1
    assert lock["references"]["gnomad_vcf"]["sha256"] == sha256(source.read_bytes()).hexdigest()
    assert lock["labels"] == {"vep_cache_version": "115"}
    assert adapter.main(options + ["--check", "--expect", sha256(raw).hexdigest()]) == 0
    assert adapter.main(options + ["--check", "--expect", "0" * 64]) == 2
    assert adapter.main(options) == 2
    (cache / "version").write_bytes(b"116")
    assert adapter.main(options + ["--check"]) == 2
    assert target.read_bytes() == raw


def test_unmodified_rnaseq_table_cell_and_trace(tmp_path, upstream):
    trace = upstream("nf-core-rnaseq-trace.txt")
    args = arguments(tmp_path, {}, "rnaseq") + [
        "--trace", str(trace), "--table", str(trace), "--key", "task_id",
        "--row", "2", "--column", "status", "--claim-id", "task-two", "--equals", "COMPLETED"]
    assert adapter.main(args) == 0
    lock = json.loads((tmp_path / "biomount.lock").read_bytes())
    assert lock["table"]["sha256"] == lock["nextflow"]["sha256"]
    assert lock["table"]["selection"]["value"] == "COMPLETED"
    assert lock["table"]["claim"] == "task-two"
    assert lock["nextflow"]["same_name_after_failure"] == 4
    assert adapter.main([*args[:-1], "FAILED", "--check"]) == 2


@pytest.mark.parametrize("value", ["../params.json", "https://example.org/clinvar.gz", ".", 5, ["params.json"]])
def test_bad_reference_is_never_locked(tmp_path, value):
    assert adapter.main(arguments(tmp_path, {"clinvar": value})) == 2
    assert not (tmp_path / "biomount.lock").exists()


def test_duplicate_json_parameter(tmp_path):
    args = arguments(tmp_path, {})
    (tmp_path / "params.json").write_text('{"gtf":"a", "gtf":"params.json"}')
    assert adapter.main(args) == 2


def test_output_replays_external_bh_and_rejects_incomplete_or_ambiguous_rows(tmp_path):
    table, ids = tmp_path / "out.tsv", tmp_path / "tested.txt"
    args = arguments(tmp_path, {}, "differentialabundance") + [
        "--table", str(table), "--key", "gene_id", "--row", "HGNC:1100", "--column", "padj",
        "--taxon", "9606", "--bh-family", str(ids)]
    rows = "gene_id\tpvalue\tpadj\nHGNC:1100\t0.01\t0.02\nHGNC:4827\t0.5\t0.5\n"
    table.write_text(rows)
    for inventory in ["HGNC:1100\n", "HGNC:1100\nHGNC:1100\nHGNC:4827\n"]:
        ids.write_text(inventory)
        assert adapter.main(args) == 2
    ids.write_text("HGNC:1100\nHGNC:4827\n")
    for bad in [rows.replace("0.02", "0.03"), rows.replace("0.02", "NA"),
                rows.replace("HGNC:4827", "HGNC:1100"), rows.replace("pvalue", "padj")]:
        table.write_text(bad)
        assert adapter.main(args) == 2
    table.write_text(rows)
    assert adapter.main(args) == 0
    record = json.loads((tmp_path / "biomount.lock").read_bytes())["table"]["selection"]
    assert record["bh"]["tested"] == 2 and record["identity"]["curie"] == "hgnc:1100"


def test_rare_disease_spdi_normalized_offline(tmp_path):
    table = tmp_path / "output.csv"
    spdi = "NC_000011.10:5227001:T:A"
    table.write_text(f"allele,pass_filter\n{spdi},true\n")
    args = arguments(tmp_path, {"genome": "GRCh38"}, "raredisease") + [
        "--table", str(table), "--key", "allele", "--row", spdi, "--column", "pass_filter", "--assembly"]
    assert adapter.main(args + ["GRCh37"]) == 2
    assert adapter.main(args + ["GRCh38"]) == 0
    identity = json.loads((tmp_path / "biomount.lock").read_bytes())["table"]["selection"]["identity"]
    assert identity["vrs_id"] == "ga4gh:VA.JGrSjQEcYOJ14vlkvm7sIyYSgHfpC5UG"
    assert identity["refget"] == "SQ.2NkFm8HK88MqeNkCgj78KidCAXgnsfV1"


@pytest.mark.parametrize("taxon,gene,curie", [
    ("10090", "ENSMUSG00000017146", "ensembl:ENSMUSG00000017146"),
    ("7955", "ZDB-GENE-990415-8", "zfin:ZDB-GENE-990415-8"),
    ("3702", "AT1G01010", "tair:AT1G01010")])
def test_curie_requires_consistent_gene_namespace(taxon, gene, curie):
    assert adapter._identity(gene, taxon)["curie"] == curie
    with pytest.raises(ValueError):
        adapter._identity(gene, "9606")


def test_multiqc_retains_all_statuses():
    path = Path(__file__).resolve().parents[1] / "integrations/workflows/summary_mqc.py"
    content = runpy.run_path(str(path))["content"]
    counts = dict(still_holds=12, now_false=1, undetermined=2, baseline_false=1)
    summary = {"evaluation_id": "0" * 64, "summary": counts}
    assert content(summary)["data"] == {"0" * 64: counts}
    counts["undetermined"] = False
    with pytest.raises(ValueError):
        content(summary)


def test_protein_mapping_syntax_and_explicit_source(tmp_path, upstream):
    import gzip
    import re

    # Exercise the identifier normalizer with an actual ClinVar UniProtKB xref.
    raw = gzip.decompress(upstream("VCV000013961.143.gz").read_bytes())
    accession = re.search(rb'<XRef ID="([A-Z0-9]+)#VAR_[0-9]+" DB="UniProtKB"', raw)[1].decode()
    assert adapter._protein_accessions(accession) == ["uniprot:P15056"]
    with pytest.raises(ValueError):
        adapter._protein_accessions("P15056|P15056")
    table = tmp_path / "mapping.tsv"
    table.write_text(f"ensembl_gene_id\tuniprot_ids\nENSG00000157764\t{accession}\n")
    args = arguments(tmp_path, {}, "rnaseq") + [
        "--table", str(table), "--key", "ensembl_gene_id", "--row", "ENSG00000157764",
        "--column", "uniprot_ids", "--taxon", "9606"]
    assert adapter.main(args) == 0
    binding = json.loads((tmp_path / "biomount.lock").read_bytes())["table"]["selection"]
    assert binding["protein_curies"] == ["uniprot:P15056"]
    assert binding["identity"]["curie"] == "ensembl:ENSG00000157764"
