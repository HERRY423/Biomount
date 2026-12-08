import hashlib
from itertools import product

import pytest

from biomount import reference, tools, variants
from biomount.config import CONFIG
from biomount.projects import Project


def identify(text, assembly="GRCh38"):
    edit = variants.parse_edit(text, assembly)
    return variants.identify(edit, reference.Sequence(edit.contig))


def test_ga4gh_v2_published_vectors_and_equivalence():
    # ga4gh/vrs@2.0.0/validation/models.yaml (SNV and repeat expansion).
    snv = identify("19-44908822-C-T")
    assert snv["vrs_id"] == "ga4gh:VA.0AePZIWZUNsUlQTamyLrjm2HWUw2opLt"
    assert snv["vrs"]["location"]["id"] == "ga4gh:SL.wIlaGykfwHIpPY2Fcxtbx4TINbbODFVz"
    expected = "NC_000001.11:40819438:CTCCTCCT:CTCCTCCTCCT"
    expansion = identify(expected)
    assert expansion["vrs_id"] == "ga4gh:VA.Oop4kjdTtKcg1kiZjIJAAR3bp7qi4aNT"
    assert expansion["spdi"] == expected
    assert expansion["vrs"]["state"] == {"type": "ReferenceLengthExpression", "length": 11, "repeatSubunitLength": 3}
    for pos, alt in [(40819438, "CTC"), (40819439, "TCC"), (40819441, "CTC"), (40819446, "CCT")]:
        assert identify(f"NC_000001.11:{pos}::{alt}") == expansion
    contraction = identify("NC_000001.11:40819438:CTCCTCCT:CTCCT")
    assert contraction == identify("NC_000001.11:40819441:3:")
    assert contraction["vrs_id"] != expansion["vrs_id"]
    assert contraction["vrs"]["state"]["length"] == 5
    assert identify("11-5227002-T-A")["spdi"] == "NC_000011.10:5227001:T:A"
    assert identify("11-5227002-C-A") == {"status": "ref_mismatch"}
    assert identify("11-5227002-T-T") == {"status": "no_change"}
    assert identify("11-5227002-T-N") == {"status": "ambiguous_sequence"}
    assert identify("11-5227002-T-A", "GRCh37") == {"status": "local_miss"}
    with pytest.raises(ValueError, match="incompatible"):
        identify("NC_000011.9:5227001:T:A")


def test_expansion_groups_by_resulting_haplotype():
    # Independent oracle for every 1-2 bp insertion/deletion in a short linear reference.
    dna = "ATATCGGAATAT"
    c = reference.Contig("fixture", "F", "test.1", len(dna), "SQ." + reference.truncated(hashlib.sha512(dna.encode())))
    seq = reference.Sequence(c)
    seq.spans.append((0, dna))
    groups = {}
    for start in range(len(dna)+1):
        changes = [(size, "") for size in (1, 2) if start+size <= len(dna)]
        changes += [(0, "".join(letters)) for k in (1, 2) for letters in product("ACGT", repeat=k)]
        for size, alt in changes:
            edit = variants.Edit(c, start, dna[start:start+size], alt)
            identity = variants.identify(edit, seq)
            _, pos, deleted, inserted = identity["spdi"].split(":")
            pos = int(pos)
            haplotype = dna[:start]+alt+dna[start+size:]
            assert dna[pos:pos+len(deleted)] == deleted
            assert dna[:pos]+inserted+dna[pos+len(deleted):] == haplotype
            assert groups.setdefault(haplotype, identity["vrs_id"]) == identity["vrs_id"]
    assert len(set(groups.values())) == len(groups)


def test_project_aliases_and_shifted_vep_evidence(monkeypatch):
    aliases = ["NC_000001.11:40819438::CTC", "NC_000001.11:40819441::CTC"]
    project = Project.parse({"format": "biomount.project.v1", "name": "repeat", "assembly": "GRCh38", "variants": aliases})
    records = [r for r in project.evidence_index()["records"] if r["kind"] == "variant"]
    assert len(records) == 1 and records[0]["aliases"] == aliases
    identity = identify(aliases[0])
    c = reference.chromosome("GRCh38", "1")
    pos = {"seq_region_name": "1", "strand": 1, "assembly_name": "GRCh38"}
    rec = {**pos, "start": 40819439, "allele_string": "-/CTC", "colocated_variants": [
        {**pos, "start": 40819442, "allele_string": "-/CTC", "id": "equivalent"},
        {**pos, "start": 40819442, "allele_string": "-/CCA", "id": "different"}]}
    row = tools._vep_row(rec, False, "-", "CTC", False, reference.Sequence(c), identity)
    assert row["existing_ids"] == ["equivalent"]
    monkeypatch.setattr(tools, "fetch", lambda req: {"data": {"variant": None}})
    assert tools.gnomad_variant({"variant": aliases[0]})["vrs_id"] == identity["vrs_id"]


def test_reference_import_requires_whole_contig_digest(tmp_path, monkeypatch):
    dna = "AACGTACCT"
    c = reference.Contig("GRCh38", "99", "TEST.1", len(dna), "SQ."+reference.truncated(hashlib.sha512(dna.encode())))
    monkeypatch.setitem(reference.CONTIGS, ("GRCh38", "TEST.1"), c)
    fasta, store = tmp_path/"test.fa", tmp_path/"refs"
    fasta.write_text(">TEST.1\naaCGT\nacct\n")
    assert reference.index_reference(fasta, store, "GRCh38")["sequences"] == {"TEST.1": c.refget}
    monkeypatch.setattr(CONFIG, "reference_dir", str(store))
    assert reference.Sequence(c).read(1, 4) == "ACG"
    fasta.write_text(">TEST.1\nCACGTACCT\n")
    with pytest.raises(ValueError, match="does not match"):
        reference.index_reference(fasta, store, "GRCh38")
    assert (store/c.refget).read_text() == dna
    (store/c.refget).write_text("CACGTACCT")
    with pytest.raises(ValueError, match="corrupt"):
        reference.Sequence(c).read(0, 2)
