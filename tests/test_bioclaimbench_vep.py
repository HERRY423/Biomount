"""Small offline controls for the independent VEP comparison."""

from hashlib import sha256
import json
from pathlib import Path

import pytest

from benchmarks.bioclaimbench import vep_review as vep
from biomount import claim_packs, native_packs


SITE = dict(pos=55039894, id="rs7", ref="G", alt="T")
OTHER = dict(variant_allele="C", transcript_id="ENST2.1", mane_select="NM_2.1",
             consequence_terms=["missense_variant"], revel=.998)
NO_MANE = dict(variant_allele="T", transcript_id="ENST3.1",
               consequence_terms=["missense_variant"], revel=.88)
SELECTED = dict(variant_allele="T", transcript_id="ENST4.1", mane_select="NM_4.1",
                consequence_terms=["missense_variant"], revel=.173)
ANSWER = dict(input="rs7", id="rs7", strand=1, seq_region_name="1", assembly_name="GRCh38",
              start=55039894, end=55039894, allele_string="G/C/T",
              transcript_consequences=[OTHER, NO_MANE, SELECTED])


def test_response_scopes_and_reference():
    matched = vep.match(SITE, [ANSWER], None)
    assert matched["maximum"] == matched["first"] == .998
    assert vep.selected(matched["rows"]) == ("NM_4.1", .173)
    assert vep.points(.998) == {"PP3": 4} and vep.points(.173) == {"BP4": -2}
    region = dict(ANSWER, input=vep.variant_text(SITE), id=".", allele_string="G/T",
                  transcript_consequences=[NO_MANE, SELECTED])
    assert vep.mane(vep.match(SITE, [region], None, region=True)) == vep.mane(matched)
    for override in (dict(allele_string="G/C"), dict(assembly_name="GRCh37"), dict(strand=-1),
                     dict(input="rs6"), dict(start=55039893), dict(transcript_consequences=[OTHER])):
        with pytest.raises(ValueError):
            vep.match(SITE, [dict(ANSWER, **override)], None)
    with pytest.raises(ValueError):
        vep.match(SITE, [ANSWER] * 2, None)
    ref = [dict(id="chromosome:GRCh38:1:55039894:55039894:1", seq="G")]
    assert vep.validate_bases([SITE, dict(SITE, alt="C")], ref) == 1
    with pytest.raises(ValueError, match="reference"):
        vep.validate_bases([SITE, dict(SITE, ref="C")], ref)
    with pytest.raises(ValueError, match="reference"):
        vep.validate_bases([SITE], ref * 2)


def test_shift_requires_identical_edited_window():
    site = dict(SITE, pos=55039864, alt="GAT")
    inserted = dict(ANSWER, start=55039867, end=55039866, allele_string="-/AT")
    assert vep.match(site, [inserted], "GATC") == 2
    with pytest.raises(ValueError, match="different edited"):
        vep.match(site, [inserted], "GACC")
    with pytest.raises(ValueError, match="reference"):
        vep.match(site, [inserted], "TATC")


def test_order_duplicate_site_and_contradiction(tmp_path):
    _, pack = claim_packs._load(native_packs.SVI, claim_packs.bundled_registry(), None)
    vcf = tmp_path / "input.vcf"
    for mode in ("observed", "reverse", "site", "duplicate", "contradict"):
        line = vep.project(vep.match(SITE, [ANSWER], None), mode)
        assert ".998" not in line
        vcf.write_bytes((vep.HEADER + line).encode())
        row, = native_packs.evaluate(pack, [vcf])["result"]["alleles"]
        if mode in ("site", "contradict"):
            assert row["points"] == {} and row["revel"] is None
        else:
            assert row["points"] == {"BP4": -2} and row["transcript"] == "NM_4.1"
        assert row["posterior"] is None
    no_score = dict(SELECTED)
    no_score.pop("revel")
    assert vep.selected([NO_MANE, no_score]) == ("NM_4.1", None)


def test_frozen_population_and_regional_requests(upstream):
    sites = vep.population(upstream("gnomad-genomes.1.vcf"))
    assert len(sites) == 22
    scored = [s for s in sites if s["maximum"] is not None]
    assert len(scored) == 14
    assert all(set(s["pairs"]) == {("ENST00000302118.5", "NM_174936.4"),
                                   ("NM_174936.4", "ENST00000302118.5")} for s in scored)
    requests = vep.requests(sites)
    assert len([r for r in requests if r.startswith("rs")]) == 21
    assert len(requests["region.json"]["json_body"]["variants"]) == 20
    assert len(requests["bases-0.json"]["json_body"]["regions"]) == 19
    folder = Path(vep.__file__).parent
    sensitivity = json.loads((folder / "vep-sensitivity.json").read_bytes())
    assert sha256((folder / "vep-plan.json").read_bytes()).hexdigest() == sensitivity["source_plan_sha256"]
