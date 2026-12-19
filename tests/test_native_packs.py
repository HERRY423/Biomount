"""Evidence policies consume original exports, not manual attestations."""

from hashlib import sha256
import json
from pathlib import Path

import pytest

from biomount import brief_cli, claim_packs, delta_shards, native_packs as packs, svi_adapter, target_adapter

ROOT = Path(__file__).resolve().parents[1]


def review(name, path, **kwargs):
    _, pack = claim_packs._load(name, claim_packs.bundled_registry(), None)
    return packs.evaluate(pack, [path], **kwargs)["result"]


def write(tmp, name, data):
    path = tmp / name
    path.write_bytes((data if isinstance(data, str) else json.dumps(data)).encode())
    return path


def test_installed_native_profiles_ignore_ambient_registry(tmp_path, monkeypatch, capsys, upstream):
    src = upstream("treatment_mCherry_hND6_.deseq2.results.tsv")
    monkeypatch.chdir(tmp_path)
    Path("packs").mkdir()
    Path("packs/registry.json").write_text("{}")
    main = brief_cli.main
    assert main(["pack", "list"]) == 0
    policies = json.loads(capsys.readouterr().out)
    assert {p["name"] for p in policies} == set(packs.SPECS)
    assert main(["pack", "install", packs.DE, "--out", "de.json"]) == 0
    capsys.readouterr()
    args = ["pack", "run", packs.DE, str(src), "--installed", "de.json", "--summary"]
    assert main([*args, "--out", "audit.json"]) == 0
    doc = json.loads(Path("audit.json").read_bytes())
    assert doc["files"]["input1"] == sha256(src.read_bytes()).hexdigest()
    assert doc["result"]["missing"] == {"raw_and_adjusted_missing": 22}
    assert doc["result"]["precision"] == [7, 7]
    assert doc["result"]["status"] == "undetermined"
    assert main([*args, "--check", "audit.json"]) == 0
    assert main([*args, "--check", "audit.json", "--set", "alpha=0.02"]) == 2
    assert main([*args, "--out", "audit.json"]) == 2
    Path("audit.json").write_text("{}")
    assert main([*args, "--check", "audit.json"]) == 2
    Path("de.json").write_text("{}")
    assert main(args) == 2


@pytest.mark.parametrize("name, expected", [
    (packs.SVI, "falsified"), (packs.DE, "supported"), (packs.QUALITY, "undetermined"),
    (packs.PAPER, "supported"), (packs.TARGET, "falsified")])
def test_every_reviewed_example_is_replayable(name, expected, tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    args = ["pack", "run", name, "--demo", "--summary"]
    assert brief_cli.main([*args, "--out", "proof.json"]) == 0
    proof = json.loads(Path("proof.json").read_bytes())
    assert proof["result"]["status"] == expected
    assert proof["receipt_sha256"] == packs._RECEIPTS[name]
    capsys.readouterr()
    assert brief_cli.main([*args, "--check", "proof.json"]) == 0
    summary = json.loads(capsys.readouterr().out)
    assert summary["checked"] is True
    if name == packs.TARGET:
        assert summary["patient_weighting_agrees"] is True
        screen = packs.mount_screens(tmp_path, {"panel": {"pack": name, "demo": True}})["panel"]
        assert screen["patient_weighting_agrees"] is True
        assert "chronos" not in screen
    assert brief_cli.main([*args, "--source", "criteria=proof.json"]) == 2
    assert brief_cli.main([*args, "--set", "alpha=0.05"]) == 2


def test_demo_checks_attribution_before_reading_native_data(tmp_path, monkeypatch):
    import shutil
    root = shutil.copytree(packs.CONTROLS, tmp_path / "controls")
    monkeypatch.setattr(packs, "CONTROLS", root)
    (root / "DepMap-24Q4-NOTICE").write_bytes(b"")
    assert brief_cli.main(["pack", "run", packs.TARGET, "--demo"]) == 2


def test_workflow_labels_bind_trace_without_opening_workflow_name(tmp_path, upstream):
    trace = upstream("nf-core-rnaseq-trace.txt")
    params = write(tmp_path, "params.json", {})
    args = ["--params", str(params), "--root", str(tmp_path), "--revision", "4.2.1",
            "--trace", str(trace), "--table", str(trace), "--key", "task_id", "--row", "2",
            "--column", "status", "--out", str(tmp_path / "biomount.lock")]
    for name in ("nf-core/customanalysis", "lab-team/splice.study"):
        dest = tmp_path / (name.split("/")[1] + ".lock")
        cmd = ["lock", "--workflow", name, *args[:-1], str(dest)]
        assert brief_cli.main(cmd) == brief_cli.main([*cmd, "--check"]) == 0
        assert json.loads(dest.read_bytes())["workflow"] == name
    for bad in ("../foo", "lab/../../secret", "lab/x;cat", "a/b../c", "https://lab/tool"):
        with pytest.raises(SystemExit):
            brief_cli.main(["lock", "--workflow", bad, *args])


def test_allele_specific_raw_sources_are_preserved(upstream):
    vep = review(packs.SVI, upstream("split-vep.2.vcf"))
    assert [v["af"] for v in vep["alleles"]] == [1, .5, .2]
    assert all(v["status"] == "falsified" and v["annotations"] > 0 for v in vep["alleles"])
    variants = review(packs.SVI, upstream("gnomad-genomes.1.vcf"))
    first = variants["alleles"][0]
    assert first["faf95_max"] == .00010366
    assert first["fields"]["fafmax_faf95_max"] == .00009562
    assert variants["counts"] == {"falsified": 1, "undetermined": 21}
    clinvar = review(packs.SVI, upstream("clinvar_20261208_papu.vcf.gz"))
    assert len(clinvar["alleles"]) == 2396 and clinvar["counts"]["conflicted"] == 32
    assert sum(bool(r["clnsig"]) for r in clinvar["alleles"]) == 880
    assert clinvar["omitted"] == {"long_allele": 6, "reference_only": 2, "nonprimary_contig": 2}


def test_clinvar_and_gnomad_join_preserves_same_position_alternatives(upstream):
    observed = upstream("clinvar_20261215_grch38_window.vcf")
    population = upstream("gnomad-genomes.1.vcf")
    result = review(packs.SVI, observed, sources={"population": population})
    rows = result["alleles"]
    assert len(rows) == 55 and result["omitted"] == {}
    assert result["counts"] == {"undetermined": 48, "conflicted": 6, "falsified": 1}
    assert sum(r["population_line"] is not None for r in rows) == 18
    assert sum(r["faf95_max"] is not None for r in rows) == 15
    assert sum(r["clinical_dispute"] for r in rows) == 7
    calls = {r["allele"]: r for r in rows}
    # Same position and rs number. Only VCV000927151 is in the supplied population file.
    a, t = (calls["GRCh38:1-55039907-G-" + alt] for alt in "AT")
    assert (a["population_line"], a["faf95_max"]) == (471, .00001406)
    assert t["population_line"] is t["faf95_max"] is None
    assert calls["GRCh38:1-55039931-G-A"]["common"] and calls["GRCh38:1-55039931-G-A"]["clinical_dispute"]
    assert all(r["posterior"] is None and r["revel"] is None for r in rows)
    with pytest.raises(ValueError, match="assembly"):
        review(packs.SVI, observed, sources={"population": population}, settings={"assembly": "GRCh37"})


def test_phase3_allele_frequencies_match_counts_and_alt_order(upstream, tmp_path):
    """Validate frequency slots with the AC and AN columns of real sites, including ties."""
    from decimal import Decimal
    import gzip

    raw = gzip.decompress(upstream("1000G-phase3-sites.bgzf").read_bytes())
    complete = raw[:raw.rindex(b"\n") + 1]
    assert sha256(complete).hexdigest() == "063c5b5ee811f55c8a6857f164c9f5d9a5bb78df87683167a5479f0787987d33"
    path = tmp_path / "phase3.vcf"
    path.write_bytes(complete)
    expected, multi = {}, 0
    for line, text in enumerate(complete.decode().splitlines(), 1):
        if text.startswith("#"):
            continue
        chrom, pos, _, ref, alleles, _, _, fields = text.split("\t")
        info = dict(f.split("=", 1) for f in fields.split(";") if "=" in f)
        alts = alleles.split(",")
        counts = info["AC"].split(",")
        values = info["AF"].split(",")
        assert len(alts) == len(values) == len(counts)
        multi += len(alts) > 1
        for alt, count, value in zip(alts, counts, values):
            af = Decimal(value)
            half_step = Decimal("0.5").scaleb(af.as_tuple().exponent)
            assert abs(af - Decimal(count) / Decimal(info["AN"])) <= half_step
            expected[line, f"GRCh37:{chrom}-{pos}-{ref}-{alt}"] = float(af)
    assert multi == 4 and len(expected) == 1665
    report = review(packs.SVI, path)
    assert not report["omitted"] and len(report["alleles"]) == len(expected)
    assert {(r["line"], r["allele"]): r["af"] for r in report["alleles"]} == expected


def test_real_multiallelic_csq_matches_every_original_allele_number(upstream):
    from collections import Counter
    source = upstream("split-vep.vcf")
    # Independent check against the number column of the unmodified VEP export.
    counts, multi = {}, 0
    for line, text in enumerate(source.read_text().splitlines(), 1):
        if text.startswith("#"):
            continue
        _, _, _, _, alts, _, _, info = text.split("\t")
        annotations = dict(field.split("=", 1) for field in info.split(";"))["CSQ"]
        freqs = Counter(int(record.split("|")[18]) for record in annotations.split(","))
        multi += "," in alts
        for i, alt in enumerate(alts.split(","), 1):
            if alt != "*":
                counts[line, alt] = freqs[i]
    report = review(packs.SVI, source)
    assert multi == 34 and len(counts) == 818 and sum(counts.values()) == 2219
    assert report["omitted"] == {"spanning_deletion": 20}
    assert {(r["line"], r["allele"].split("-")[-1]): r["annotations"] for r in report["alleles"]} == counts
    assert all(x["allele"].startswith("GRCh37:") for x in report["alleles"])
    assert counts[261, "GTT"] == counts[261, "G"] == 1
    assert counts[326, "G"] == counts[326, "C"] == 1


def test_ambiguous_trim_and_spanning_deletion_keep_alt_ordinals(tmp_path):
    with pytest.raises(ValueError, match="ambiguous"):
        list(svi_adapter._annotations("C", ["Allele"], "G", ["C", "GC"], 0))
    raw = """##fileformat=VCFv4.2
##reference=GRCh38
##INFO=<ID=AF,Number=A,Type=Float,Description="Frequency">
##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: Allele|Consequence|Feature|REVEL|ALLELE_NUM">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
1	42	.	G	*,C,GC	.	PASS	AF=0.9,0.01,0.02;CSQ=C|missense_variant|ENST1|0.99|2,GC|intron_variant|ENST2||3
"""
    a, b = review(packs.SVI, write(tmp_path, "star.vcf", raw))["alleles"]
    assert (a["af"], a["points"], a["annotations"]) == (.01, {"PP3": 4}, 1)
    assert (b["af"], b["points"], b["annotations"]) == (.02, {}, 1)


@pytest.mark.parametrize("n,points", [
    (0., -8), (.003, -8), (.00301, -4), (.016, -4), (.01601, -2), (.183, -2), (.1831, -1), (.29, -1),
    (.291, 0), (.6439, 0), (.644, 1), (.773, 2), (.932, 4), (1., 4)])
def test_revel_closed_boundaries(n, points):
    assert svi_adapter.revel_points(n) == points


def test_curated_evidence_calibration_and_conflict():
    assert svi_adapter.odds({"PVS1": 8}, .1)["likelihood_ratio"] == 350
    assert svi_adapter.odds({"PVS1": 8}, .1)["posterior"] == pytest.approx(350 / 359)
    mixed = svi_adapter.odds({"PS1": 4, "BS1": -4}, .1)
    assert mixed["evidence"] == "conflicted" and mixed["posterior"] is None
    for bad in [True, float("nan"), 1.001, -1, "1"]:
        with pytest.raises(ValueError):
            svi_adapter.revel_points(bad)


def test_vcf_predictor_uses_only_declared_allele_and_transcript(tmp_path):
    raw = """##fileformat=VCFv4.2
##reference=GRCh38
##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: Allele|Consequence|Feature|MANE_SELECT|REVEL|ALLELE_NUM">
##INFO=<ID=AF,Number=A,Type=Float,Description="Frequency">
##INFO=<ID=CLNSIG,Number=A,Type=String,Description="Class">
##INFO=<ID=fafmax_faf95_max_joint,Number=A,Type=Float,Description="FAF">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	private
1	42	.	A	C,G	.	PASS	AF=0.0002,0.99;CLNSIG=Uncertain_significance,Benign;fafmax_faf95_max_joint=0.00005,0.3;CSQ=C|missense_variant|ENST123|NM_123.1|0.99|1,G|intron_variant|ENST456||0.999|2	GT	0/1
"""
    f = write(tmp_path, "x.vcf", raw)
    a, b = review(packs.SVI, f)["alleles"]
    assert a["points"] == {"PP3": 4} and a["evidence"] == "supported"
    assert a["posterior"] == pytest.approx(350 ** .5 / (350 ** .5 + 9))
    assert b["points"] == {} and b["posterior"] is None and b["status"] == "falsified"
    assert "private" not in json.dumps([a, b])
    with pytest.raises(ValueError, match="assembly"):
        review(packs.SVI, f, settings={"assembly": "GRCh37"})
    criteria = "evidence_id\tallele\tcriterion\tindependence_group\n"
    key = a["allele"]
    source = write(tmp_path, "criteria.tsv", criteria + f"1\t{key}\tBS1\tpopulation\n")
    record = review(packs.SVI, f, sources={"criteria": source})["alleles"][0]
    assert record["status"] == "conflicted" and record["posterior"] is None
    for rows in (f"1\t{key}\tPP3\tother\n", f"1\t{key}\tPVS1\tg\n2\t{key}\tPS2\tg\n"):
        source.write_text(criteria + rows)
        with pytest.raises(ValueError):
            review(packs.SVI, f, sources={"criteria": source})
    for s in (raw.replace("0.00005,0.3", ".001"), raw.replace("Number=A,Type=Float", "Number=1,Type=Float"),
              raw.replace("AF=0.0002", "AF=NaN"), raw.replace("C|missense", "G|missense")):
        with pytest.raises(ValueError):
            review(packs.SVI, write(tmp_path, "broken.vcf", s))


def test_original_af3_confidence_and_measured_binding_are_independent(upstream, tmp_path):
    f = upstream("fold_ssipe_1wqj_summary_confidences_3.json")
    summary = review(packs.QUALITY, f)
    assert summary["confidence"] == "supported" and summary["status"] == "undetermined"
    assert summary["metrics"]["worst_pair_min_pae_angstrom"] == .89
    digest = summary["summary_sha256"]
    base = "assay_id\tsummary_sha256\tunit\trelation\tkd\n"
    one = base + f"r1\t{digest}\tuM\t=\t0.08\n"
    table = write(tmp_path, "binding.tsv", one)
    sources = {"binding": table}
    result = review(packs.QUALITY, f, sources=sources)
    assert result["assays"] == [{"line": 2, "kd_nm": 80.0, "identity": "missing_identity"}]
    assert result["status"] == "undetermined"
    for bad in (one.replace("uM", "mg"), one.replace("=", ">"), one.replace(digest, "0" * 64)):
        table.write_text(bad)
        with pytest.raises(ValueError, match="binding"):
            review(packs.QUALITY, f, sources=sources)


def test_1wqj_published_value_is_a_reference_not_a_matched_measurement(tmp_path):
    f = packs.CONTROLS / "fold_ssipe_1wqj_summary_confidences_3.json"
    src = dict(model=packs.CONTROLS / "1wqj-model.tsv", binding=packs.CONTROLS / "1wqj-reference.tsv")
    result = review(packs.QUALITY, f, sources=src, settings={"max_kd_nm": 1000})
    assert sorted(component.split(":")[1] for component in result["model"]["components"]) == ["62", "80"]
    assert result["assays"] == [dict(line=2, kd_nm=865., identity="component_mismatch")]
    assert result["binding"] == result["status"] == "undetermined"
    # Even an explicit label cannot override a different chain.
    asserted = src["binding"].read_text().replace("reference\tprotein", "assayed\tprotein")
    src["binding"] = write(tmp_path, "asserted.tsv", asserted)
    assert review(packs.QUALITY, f, sources=src)["binding"] == "undetermined"


def test_af3_identity_panel_preserves_confidence_without_promoting_reference_affinity(tmp_path):
    # Job and RCSB canonical polymer digests only. One reviewed molecule per entity.
    data = (ROOT / "tests/af3-identities.json").read_bytes()
    assert sha256(data).hexdigest() == "94ab5e4d23820c21618b67bf07ca65b7846398968c3f367ca22696aca7a98e51"
    panel = json.loads(data)["cases"]
    assert len(panel) == 16
    references = {}
    for name, item in panel.items():
        raw = item["summary"].encode()
        assert sha256(raw).hexdigest() == item["summary_sha256"]
        f = tmp_path / item["summary_file"]
        f.write_bytes(raw)
        summary, job = item["summary_sha256"], item["job_sha256"]
        rows = "component_id\tsummary_sha256\tjob_sha256\tcomponent\n"
        rows += "".join(f"{i}\t{summary}\t{job}\t{x}\n" for i, x in enumerate(item["model"], 1))
        sources = dict(model=write(tmp_path, "inventory.tsv", rows))
        components = sorted(x["component"] for x in item["reference"].values())
        assert (sorted(item["model"]) == components) == (name in {"1LFD", "1A4Y"})
        columns = "assay_id\tsummary_sha256\tjob_sha256\tendpoint\tunit\trelation\tkd\tidentity\tcomponents\treference\n"
        measurement = item.get("published")
        if measurement:
            # Even if somebody marks a reference as assayed, incompatible components must block it.
            kd = measurement["kd_nm"]
            references[name] = kd
            record = f"{name}\t{summary}\t{job}\tKd\tnM\t=\t{kd}\tassayed\t{','.join(components)}\t{measurement['doi']}\n"
            sources["binding"] = write(tmp_path, "observation.tsv", columns + record)
        result = review(packs.QUALITY, f, sources=sources)
        assert result["model"]["components"] == sorted(item["model"])
        assert result["binding"] == "undetermined" and result["status"] != "supported"
        assert result["metrics"]["iptm"] == json.loads(raw)["iptm"]
        if name == "1LFD":
            # Both deposited polymer digests match. The reported biochemical
            # study used full-length Ras, so it cannot label this model.
            assert result["metrics"]["iptm"] == .62 and result["confidence"] == "falsified"
            assert result["assays"] == [] and measurement is None
            assert sorted(int(x.split(":")[1]) for x in components) == [87, 167]
        else:
            assert result["confidence"] == "supported"
        if name == "1A4Y":
            # The explicit endpoint must take precedence even if a caller asserts a direct assay.
            published = item["assay_scope"]
            assert result["metrics"]["iptm"] == .92 and published["endpoint"] == "Ki"
            assert published["pmid"] == "2706246" and result["assays"] == []
            record = (f"{name}\t{summary}\t{job}\t{published['endpoint']}\t{published['unit']}\t=\t"
                      f"{published['value']}\tassayed\t{','.join(components)}\t{published['source']}\n")
            sources["binding"] = write(tmp_path, "wrong-endpoint.tsv", columns + record)
            with pytest.raises(ValueError, match="exact Kd"):
                review(packs.QUALITY, f, sources=sources)
        if measurement:
            assert result["assays"] == [dict(line=2, identity="component_mismatch", kd_nm=kd)]
    assert references == {"1WQJ": 865, "3EQS": 3.3, "3EQY": 8.9}


def test_measured_kd_requires_matching_components_and_replicates(tmp_path):
    f = write(tmp_path, "summary.json", dict(iptm=.9, pae=3, chain_iptm=[.9, .9, .9]))
    job = write(tmp_path, "input.json", [{"sequences": [{"proteinChain": {"sequence": seq, "count": count}}
                                                       for seq, count in [("X", 1), ("XX", 2)]]}])
    meta = review(packs.QUALITY, f, sources=dict(model=job))
    pin = sha256(job.read_bytes()).hexdigest()
    a, b, c = meta["model"]["components"]
    assert meta["model"]["job_sha256"] == pin and a != b == c
    digest = meta["summary_sha256"]
    header = "assay_id\tsummary_sha256\tjob_sha256\tendpoint\tunit\trelation\tkd\tidentity\tcomponents\treference\n"
    first = f"r1\t{digest}\t{pin}\tKd\tuM\t=\t0.08\tassayed\t{c},{a},{b}\tfixture\n"
    second = f"r2\t{digest}\t{pin}\tKd\tpM\t=\t120000\tassayed\t{a},{b},{c}\tfixture\n"

    def run(text, model=True):
        sources = dict(binding=write(tmp_path, "measurements.tsv", text))
        if model:
            sources["model"] = job
        return review(packs.QUALITY, f, sources=sources)

    one = header + first
    assert run(one, False)["status"] == "undetermined"
    assert run(one)["status"] == "supported"
    assert run(header + second)["status"] == "falsified"
    assert run(one + second)["status"] == "conflicted"
    assert run(one + second)["assays"] == [dict(line=2, kd_nm=80., identity="matched"),
                                            dict(line=3, kd_nm=120., identity="matched")]
    for text, reason in ((one.replace("assayed", "reference"), "reference_only"),
                         (one.replace(f",{b}\t", "\t"), "component_mismatch"),
                         (one.replace(f",{b}\t", f",{a}\t"), "component_mismatch")):
        res = run(text)
        assert res["assays"][0]["identity"] == reason and res["status"] == "undetermined"
    for old, new in (("Kd", "Ki"), ("Kd", "IC50"), ("Kd", "ΔΔG"), ("\tkd\t", "\tki\t"),
                     (pin, "a"*64), (digest, "b"*64), ("fixture", " "), ("assayed", "approved"), (b, "bad")):
        with pytest.raises(ValueError):
            run(one.replace(old, new))
    for n in (True, 0, -1, 3.0, 1, 2, 1001):
        job.write_text(json.dumps([{"sequences": [{"proteinChain": {"sequence": "X", "count": n}}]}]))
        with pytest.raises(ValueError):
            review(packs.QUALITY, f, sources=dict(model=job))


def test_boltz_native_asymmetric_chain_pairs(upstream, tmp_path):
    f = upstream("confidence_1ckp_cdk2_model_0.json")
    result = review(packs.QUALITY, f)
    assert result["metrics"]["weakest_pair_iptm"] == pytest.approx(.6996849775314331)
    assert result["metrics"]["interface_pde"] == pytest.approx(.399920791387558)
    assert result["checks"]["iptm"] and result["checks"]["pair_iptm"] is False
    assert result["checks"]["pae"] is None and result["status"] == "falsified"
    relaxed = review(packs.QUALITY, f, settings={"min_iptm": .65})
    assert relaxed["status"] == "undetermined"
    broken = json.loads(f.read_bytes())
    del broken["pair_chains_iptm"]["0"]["1"]
    with pytest.raises(ValueError, match="Boltz"):
        review(packs.QUALITY, write(tmp_path, "broken.json", broken))


def test_confidence_holes_and_boltz_pde_is_not_pae(tmp_path):
    p = write(tmp_path, "bad.json", dict(plddt=5, pae=999, iptm=.9))
    assert review(packs.QUALITY, p)["status"] == "falsified"
    boltz = write(tmp_path, "boltz.json", dict(iptm=.85, complex_ipde=.3, complex_plddt=.8))
    result = review(packs.QUALITY, boltz)
    assert result["checks"]["pae"] is None and result["status"] == "undetermined"
    assert result["metrics"]["plddt_100"] == 80
    pae = write(tmp_path, "pae.json", dict(summary_sha256=result["summary_sha256"], interface_pae_angstrom=4))
    assert review(packs.QUALITY, boltz, sources={"pae": pae})["confidence"] == "supported"
    assert review(packs.QUALITY, boltz, settings={"min_iptm": .95})["confidence"] == "falsified"
    for data in (dict(iptm=True), dict(iptm=1.1), dict(reviewed="reviewed"), dict(iptm=.8, chain_pair_pae_min=[[1]])):
        with pytest.raises(ValueError):
            review(packs.QUALITY, write(tmp_path, "invalid.json", data))


def test_paired_diagnostics_need_the_exact_export_and_the_full_contrast(upstream, tmp_path):
    result = upstream("treatment_mCherry_hND6_.deseq2.results.tsv")
    source = upstream("SRP254919.salmon.merged.gene_counts.top1000cov.assay.tsv")
    for name in ("SRP254919.samplesheet.sample_metadata.tsv", "SRP254919.contrasts.csv",
                 "SRP254919.spoofed_lengths.tsv"):
        upstream(name)
    roles = delta_shards.de_control()
    observed = [line.split("\t") for line in source.read_text().splitlines()[1:]]
    assert len(observed) == 1000
    assert [r[0] for r in observed if max(map(float, r[1:])) >= 10] == roles["family"].read_text().splitlines()
    plain = review(packs.DE, result)
    assert plain["status"] == "undetermined" and plain["missing"] == {"raw_and_adjusted_missing": 22}
    checked = review(packs.DE, result, sources=roles)
    assert checked["status"] == "supported" and checked["missing"] == {"cook_outlier_replayed": 22}
    assert checked["tested"] == checked["diagnostics"]["tested_no_filter"] == 960
    assert all(row["diagnostic_line"] == row["line"] and row["max_cook"] > row["cook_cutoff"] == 18
               and 0 <= row["pvalue_no_cook"] <= 1 for row in checked["excluded"].values())
    with pytest.raises(ValueError, match="different table"):
        review(packs.DE, write(tmp_path, "new.tsv", result.read_text().replace("\n", "\r\n")), sources=roles)
    text = roles["diagnostics"].read_text()
    first = text.splitlines()[1]
    for col, value in (("deseq2_version", "2"), ("baseMean", "30"), ("pvalue", ".3"),
                       ("max_cook", "18"), ("cook_cutoff", "40"), ("table_sha256", "0" * 64)):
        fields = first.split("\t")
        fields[text.splitlines()[0].split("\t").index(col)] = value
        altered = write(tmp_path, "altered.tsv", text.replace(first, "\t".join(fields), 1))
        with pytest.raises(ValueError):
            review(packs.DE, result, sources=dict(roles, diagnostics=altered))
    for text2 in (text.replace(first + "\n", ""), text + first + "\n"):
        with pytest.raises(ValueError):
            review(packs.DE, result, sources={"diagnostics": write(tmp_path, "altered.tsv", text2)})


def test_unfiltered_bh_and_filter_threshold_must_both_agree(tmp_path):
    raw = "gene_id\tbaseMean\tpvalue\tpadj\na\t9\t0.01\t0.01\nb\t1\t0.4\tNA\nc\t0\tNA\tNA\n"
    data = write(tmp_path, "de.tsv", raw)
    digest = sha256(data.read_bytes()).hexdigest()
    rows = ("gene_id\ttable_sha256\tdeseq2_version\tbaseMean\tpvalue\tpadj\tpvalue_no_cook\t"
            "padj_no_filter\tmax_cook\tcook_cutoff\tfilter_threshold\n"
            f"a\t{digest}\t1.46.0\t9\t0.01\t0.01\t0.01\t0.02\tNA\t18\t2\n"
            f"b\t{digest}\t1.46.0\t1\t0.4\tNA\t0.4\t0.4\tNA\t18\t2\n"
            f"c\t{digest}\t1.46.0\t0\tNA\tNA\tNA\tNA\tNA\t18\t2\n")
    diag = write(tmp_path, "details.tsv", rows)
    report = review(packs.DE, data, sources={"diagnostics": diag})
    assert report["missing"] == {"independent_filter_replayed": 1, "zero_mean": 1}
    assert report["bh_valid"] and report["excluded"]["b"]["padj_no_filter"] == .4
    for changed in (rows.replace("0.02", "0.01"), rows.replace("\t18\t2\n", "\t18\t0\n"),
                    rows.replace("\t0.4\t0.4", "\t0.39\t0.4")):
        diag.write_bytes(changed.encode())
        with pytest.raises(ValueError):
            review(packs.DE, data, sources={"diagnostics": diag})


def test_bh_with_unequivocal_reasons_and_independent_donors(tmp_path):
    data = ("gene_id\tbaseMean\tlog2FoldChange\tpvalue\tpadj\tcooksOutlier\tindependent_filter\n"
            "a\t30\t1.1\t0.01\t0.02\tfalse\tfalse\nb\t10\t-2\t0.4\t0.4\tfalse\tfalse\n"
            "c\t14\tNA\tNA\tNA\ttrue\tfalse\nd\t0\tNA\tNA\tNA\tfalse\tfalse\n"
            "e\t.1\tNA\t0.5\tNA\tfalse\ttrue\n")
    table = write(tmp_path, "de.tsv", data)
    family = write(tmp_path, "genes", "a\nb\nc\nd\ne\n")
    design = write(tmp_path, "obs.tsv", "cell_id\tdonor\tcondition\na\td1\tA\nb\td1\tA\nc\td2\tB\nd\td2\tB\n")
    sources = dict(family=family, design=design)
    result = review(packs.DE, table, sources=sources)
    assert result["status"] == "falsified" and result["tested"] == 2
    assert "pseudoreplication" in result["replication"]["reasons"]
    assert result["missing"] == {"independent_filter_reported": 1, "zero_mean": 1, "cook_outlier_reported": 1}
    design.write_text("sample_id\tdonor\tcondition\na\td1\tA\nb\td3\tA\nc\td2\tB\nd\td4\tB\n")
    assert review(packs.DE, table, sources=sources)["status"] == "supported"
    family.write_text("a\nb\nc\nd\n")
    with pytest.raises(ValueError, match="inventory"):
        review(packs.DE, table, sources=sources)
    table.write_text(data.replace("0.02", "0.01"))
    with pytest.raises(ValueError, match="BH"):
        review(packs.DE, table)


def test_unmodified_nf_core_sample_ids_need_independent_donor_labels(upstream, tmp_path):
    pytest.importorskip("h5py")
    raw = upstream("SRR28679759_filtered_matrix.h5ad")
    table = write(tmp_path, "de.tsv", "gene_id\tpvalue\tpadj\na\t.1\t.1\n")
    design = {"design": raw}
    result = review(packs.DE, table, sources=design)
    rep = result["replication"]
    assert rep["cells"] == 7373 and rep["samples"] == 1 and rep["passed"] is None
    standalone = review(packs.DE, raw)
    assert standalone["replication"] == rep and standalone["design_only"]
    assert standalone["status"] == "undetermined" and set(standalone["checks"].values()) == {None}
    assert result["status"] == "undetermined" and rep["missing"] == ["condition", "donor"]
    sample = "sample,donor,condition\nSRR28679759,unit1,condition1\n"
    design["samples"] = write(tmp_path, "samples.csv", sample)
    result = review(packs.DE, table, sources=design)
    assert result["status"] == "falsified" and result["replication"]["units"] == 1
    assert review(packs.DE, raw, sources={"samples": design["samples"]})["replication"] == result["replication"]
    assert result["replication"]["repeated_rows"] == 7372 and "unit1" not in json.dumps(result)
    for broken in (sample.replace("759", "758"), sample + "extra,d2,c2\n", sample.replace("unit1", '"u1,u2"')):
        design["samples"].write_text(broken)
        with pytest.raises(ValueError, match="sample|ambiguous"):
            review(packs.DE, table, sources=design)


def legacy_design(path, fault=None):
    h5py = pytest.importorskip("h5py")
    import numpy as np
    dtype = [("index", h5py.string_dtype()), ("person", "i1"), ("arm", "i1"), ("unused", "f8")]
    rows = np.zeros(8, dtype=dtype)
    rows["index"] = [f"cell{k}" for k in range(len(rows))]
    rows["person"] = [0, 0, 1, 1] * 2
    rows["arm"] = [0, 1, 0, 1] * 2
    if fault == "missing":
        rows["person"][2] = -1
    if fault == "bounds":
        rows["person"][2] = 2
    if fault == "duplicate":
        rows["index"][2] = rows["index"][1]
    with h5py.File(path, "w") as f:
        f["X"] = h5py.ExternalLink("not-an-input.h5", "/matrix")
        f.create_dataset("obs", data=rows, compression="gzip")
        group = f.create_group("uns")
        group["arm_categories"] = [b"control", b"test"]
        group["unused_categories"] = h5py.ExternalLink("ignored.h5", "/unused")
        if fault == "linked":
            group["person_categories"] = h5py.ExternalLink("not-an-input.h5", "/levels")
        else:
            group["person_categories"] = [b"donorA", b"donorA" if fault == "levels" else b"donorB"]
        if fault == "index":
            f["obs"].attrs["_index"] = "person"
    return path


def test_h5ad_standalone_review_and_paired_cells(tmp_path, capsys):
    path = legacy_design(tmp_path / "legacy.h5ad")
    missing = review(packs.DE, path)
    assert missing["replication"]["missing"] == ["condition", "donor"]
    assert missing["replication"]["cells"] == 8 and missing["replication"]["samples"] is None
    assert missing["status"] == "undetermined"
    with pytest.raises(ValueError, match="sample identifiers"):
        review(packs.DE, path, sources={"samples": path})
    options = dict(donor="person", condition="arm")
    for mode in ("independent", "pseudobulk"):
        report = review(packs.DE, path, settings=dict(options, model=mode))
        assert report["design_only"] and report["status"] == "falsified"
        assert report["replication"]["reasons"] == ["pseudoreplication", "unmodeled_pairing"]
    args = ["pack", "run", packs.DE, str(path), "--set", "donor=person", "--set", "condition=arm",
            "--set", "model=donor_blocked", "--summary"]
    assert brief_cli.main(args) == 0
    summary = json.loads(capsys.readouterr().out)
    assert summary["design_only"] and summary["status"] == "undetermined"
    rep = summary["replication"]
    assert rep["reasons"] == ["within_unit_replication_unverified"] and rep["passed"] is None
    assert rep["units"] == rep["paired_units"] == 2
    assert rep["cells"] == 8 and rep["repeated_rows"] == 4
    assert not any(x in json.dumps(summary) for x in ("cell0", "donorA", "donorB"))
    with pytest.raises(ValueError, match="standalone"):
        review(packs.DE, path, settings=options, sources={"family": path})
    with pytest.raises(ValueError, match="index"):
        review(packs.DE, path, settings=dict(options, donor="index"))


@pytest.mark.parametrize("fault,reason", [
    ("linked", "linked"), ("bounds", "code"), ("missing", "code"),
    ("duplicate", "duplicate cell"), ("levels", "duplicate observation"), ("index", "index"),
])
def test_legacy_design_must_resolve_selected_categories(tmp_path, fault, reason):
    path = legacy_design(tmp_path / "legacy.h5ad", fault)
    with pytest.raises(ValueError, match=reason):
        review(packs.DE, path, settings=dict(donor="person", condition="arm"))


def test_balanced_design_cannot_certify_unobserved_results(tmp_path):
    h5py = pytest.importorskip("h5py")
    path = tmp_path / "design.h5ad"
    with h5py.File(path, "w") as f:
        obs = f.create_group("obs")
        obs["_index"] = [b"a", b"b", b"c", b"d"]
        obs["donor"] = [b"d1", b"d1", b"d2", b"d2"]
        obs["condition"] = [b"A", b"B"] * 2
    result = review(packs.DE, path, settings={"model": "donor_blocked"})
    assert result["checks"] == dict(replication=True, adjustment=None, family_inventory=None)
    assert result["status"] == "undetermined"
    assert "bh_valid" not in result and "tested" not in result


def test_h5ad_design_only_reads_declared_axes(tmp_path):
    h5py = pytest.importorskip("h5py")
    table = write(tmp_path, "de.tsv", "gene_id\tpvalue\tpadj\na\t.1\t.1\n")
    adata = tmp_path / "cells.h5ad"
    with h5py.File(adata, "w") as f:
        obs = f.create_group("obs")
        obs.create_dataset("_index", data=[b"a", b"b", b"c", b"d"])
        obs.create_dataset("condition", data=[b"A", b"A", b"B", b"B"])
        donor = obs.create_group("donor")
        donor.attrs["encoding-type"] = "categorical"
        donor.create_dataset("codes", data=[0, 0, 1, 1])
        donor.create_dataset("categories", data=[b"private01", b"private02"])
        f["X"] = h5py.ExternalLink("never-open.h5", "/matrix")
    result = review(packs.DE, table, sources={"design": adata})
    assert "private01" not in json.dumps(result) and "pseudoreplication" in result["replication"]["reasons"]
    with h5py.File(adata, "a") as f:
        f["obs/donor/categories"][0] = b"d1,d2"
    with pytest.raises(ValueError, match="ambiguous"):
        review(packs.DE, table, sources={"design": adata})
    with h5py.File(adata, "a") as f:
        del f["obs/condition"]
        f["obs/condition"] = h5py.ExternalLink("never-open.h5", "/names")
    with pytest.raises(ValueError, match="linked"):
        review(packs.DE, table, sources={"design": adata})


def test_depmap_full_column_retains_all_models_and_only_group_membership():
    root = packs.CONTROLS
    matrix = root / "CRISPRGeneEffect-NRAS.csv"
    assert sha256(matrix.read_bytes()).hexdigest() == "9249b8e65c6ef308df6e6a13bd2269b6732c6e419305bb6eb1822978f813d268"
    models = root / "model-groups.csv"
    assert "PT-" not in models.read_text()
    effect = target_adapter.chronos(matrix, "NRAS", "4893", models=models)
    assert effect["models"] == 1178 and effect["missing"] == 0
    assert effect["median_gene_effect"] == pytest.approx(-.2059078330242065)
    assert effect["patient_weighted"] == dict(observed_groups=1129, missing_groups=0,
                                             multiple_observed_models=41, median_gene_effect=pytest.approx(-.2053635376279468))


def test_depmap_patient_sensitivity_keeps_primary_rule_and_rejects_ambiguous_mapping(tmp_path):
    f = packs.CONTROLS
    table = write(tmp_path, "effects.csv", "ModelID,NRAS (4893)\nACH-1,-1\nACH-2,-1\nACH-3,-1\nACH-4,0\nACH-5,0\nACH-6,\n")
    rows = ("ModelID,PatientID,unused\nACH-1,PT-fK1x7A,x\nACH-2,PT-fK1x7A,y\nACH-3,PT-fK1x7A,z\n"
            "ACH-4,PT-fK1x7a,x\nACH-5,PT-13,x\n")
    models = write(tmp_path, "Model.csv", rows+"ACH-6,PT-14,x\nACH-7,PT-15,x\n")
    sources = dict(chronos=table, models=models, uniprot=f/"protein.dat", gtex=f/"expression.gct")
    settings = dict(gene="ENSG00000213281", disease="EFO_0000222", tissue="Liver", protein="P01111")
    result = review(packs.TARGET, f/"association.jsonl", sources=sources, settings=settings)
    assert result["checks"]["dependency"] and result["chronos"]["median_gene_effect"] == -1
    assert result["chronos"]["patient_weighted"] == dict(observed_groups=3, missing_groups=1,
            multiple_observed_models=1, median_gene_effect=0., same_side_of_cutoff=False)
    assert packs._sensitivity(result) == {"patient_weighting_agrees": False}
    assert "PT-" not in json.dumps(result) and "ACH-" not in json.dumps(result)
    settings["min_models"] = 6
    result = review(packs.TARGET, f/"association.jsonl", sources=sources, settings=settings)
    assert result["chronos"]["patient_weighted"]["same_side_of_cutoff"] is None
    for extra in ("", "ACH-6,,x\n", "ACH-1,PT-99,x\n", "ACH-6,NA,x\n", "ACH-6,group-1,x\n",
                  "ACH-6,PT-12\n", "ACH-6,PT-12,x\nACH-6,PT-12,x\n"):
        models.write_text(rows + extra)
        with pytest.raises(ValueError, match="DepMap"):
            target_adapter.chronos(table, "NRAS", "4893", models=models)


def test_target_combines_quantitative_sources_chronos_export_and_identity(upstream, tmp_path):
    dep = upstream("chronos_combined_score.csv")
    gene = "ENSG00000213281"
    entry = write(tmp_path, "entry.json", {
        "primaryAccession": "P01111", "organism": {"taxonId": 9606}, "proteinExistence": "1: Evidence at protein level",
        "genes": [{"geneName": {"value": "NRAS"}}], "uniProtKBCrossReferences": [
            {"database": "Ensembl", "properties": [{"key": "GeneId", "value": gene + ".6"}]},
            {"database": "GeneID", "id": "4893"}]})
    expr = write(tmp_path, "tpm.gct", "#1.2\n1\t1\nName\tDescription\tLiver\n" + gene + ".4\tNRAS\t8.7\n")
    obs = dict(targetId=gene, diseaseId="EFO_0000222", aggregationType="overall",
               aggregationValue="None", associationScore=.69, evidenceCount=100)
    f = write(tmp_path, "ot.jsonl", obs)
    sources = dict(chronos=dep, uniprot=entry, gtex=expr)
    settings = dict(gene=gene, disease="EFO_0000222", tissue="Liver", protein="P01111")
    result = review(packs.TARGET, f, sources=sources, settings=settings)
    assert result["chronos"] == dict(missing=1, models=10, median_gene_effect=pytest.approx(-.0872627275))
    assert result["status"] == "falsified" and result["checks"]["dependency"] is False
    settings["max_effect"] = -.05
    assert review(packs.TARGET, f, sources=sources, settings=settings)["status"] == "supported"
    for overrides in (dict(protein="ABC"), dict(gene="ENSG00000213280"), dict(disease="EFO_1"), dict(tissue="x")):
        with pytest.raises(ValueError):
            review(packs.TARGET, f, sources=sources, settings={**settings, **overrides})
    with pytest.raises(ValueError, match="one matched"):
        target_adapter.association(write(tmp_path, "dup", [obs, obs]), gene, settings["disease"])
    with pytest.raises(ValueError, match="metrics"):
        target_adapter.association(write(tmp_path, "alias", dict(obs, score=.62)), gene, settings["disease"])
    with pytest.raises(ValueError):
        review(packs.TARGET, f, sources=sources, settings=dict(settings, min_models=True))
    protein = json.loads(entry.read_bytes())
    protein["genes"].append({"geneName": {"value": "OTHER"}})
    with pytest.raises(ValueError, match="ambiguous UniProt"):
        target_adapter.uniprot(write(tmp_path, "entry.json", protein), "P01111", gene)


def test_parquet_target_filter_keeps_duplicate_checks_across_batches(tmp_path):
    pa = pytest.importorskip("pyarrow")
    pq = pytest.importorskip("pyarrow.parquet")
    path = tmp_path / "source.parquet"
    gene, disease = "ENSG00000213281", "EFO_0000222"
    obs = dict(targetId=gene, diseaseId=disease, aggregationType="overall", score=.69, evidenceCount=100)
    rows = [dict(obs, targetId=None), dict(obs, diseaseId="EFO_0000001"), dict(obs, aggregationType="source"), obs]
    pq.write_table(pa.Table.from_pylist(rows), path, row_group_size=2)
    assert target_adapter.association(path, gene, disease) == dict(score=.69, evidence_count=100)
    # Both ends of a large file must be considered even after finding a match.
    middle = [dict(obs, targetId="ENSG00000213282")] * 65536
    pq.write_table(pa.Table.from_pylist([obs, *middle, obs]), path)
    with pytest.raises(ValueError, match="one matched"):
        target_adapter.association(path, gene, disease)
    pq.write_table(pa.Table.from_pylist([dict(obs, associationScore=.9)]), path)
    with pytest.raises(ValueError, match="metrics"):
        target_adapter.association(path, gene, disease)


def test_live_shield_public_text_and_no_hit_have_distinct_scope(upstream, tmp_path):
    article = upstream("PMC4796320.1.txt")
    report = review(packs.PAPER, article)
    assert any(r["matched"] == "gene:MTRNR1" for r in report["findings"])
    assert review(packs.PAPER, write(tmp_path, "note.md", "Study\n"))["status"] == "undetermined"
    with pytest.raises(ValueError):
        review(packs.PAPER, article, settings={"command": "true"})
