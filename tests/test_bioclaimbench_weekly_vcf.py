"""Two complete weekly VCFs provide a separate extraction path from the XML parser."""

from io import BytesIO

import pytest

from benchmarks.bioclaimbench import weekly_vcf as reader


def stream(rows, stamp="2026-12-08", build="GRCh38"):
    header = (
        f"##fileformat=VCFv4.1\n##fileDate={stamp}\n##reference={build}\n"
        "##source=ClinVar\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    )
    lines = [
        f"1\t{pos}\t{vcv}\tA\t{alt}\t.\t.\tCLNSIGCONF=not_primary;ALLELEID={allele};{info}\n"
        for (pos, vcv, allele, alt, info) in rows
    ]
    return BytesIO((header + "".join(lines)).encode())


def test_site_id_and_allele_must_all_match_and_ties_can_reorder():
    first = [
        (1, 1, 10, "T", "CLNSIG=Likely_benign"),
        (1, 2, 11, "C", "CLNSIG=Pathogenic"),
        (2, 3, 12, "G", "CLNSIG=Benign"),
        (3, 4, 13, "G", "CLNSIG=Pathogenic"),
        (4, 5, 14, "<DEL>", "CLNSIG=Benign"),
        (5, 6, 15, "A", "CLNSIG=Benign"),
        (6, 7, 16, "T", "CLNSIGINCL=Benign"),
        (7, 8, 17, "T", "CLNSIG=Pathogenic|drug_response"),
        (8, 9, 18, "T", "CLNSIG=Pathogenic"),
    ]
    second = [
        (1, 2, 11, "C", "CLNSIG=Likely_pathogenic"),
        (1, 1, 10, "T", "CLNSIG=Uncertain_significance"),
        (2, 3, 20, "G", "CLNSIG=Pathogenic"),  # different AlleleID
        (3, 4, 13, "C", "CLNSIG=Benign"),  # different ALT
        (6, 7, 16, "T", "CLNSIG=Pathogenic"),
        (7, 8, 17, "T", "CLNSIG=Uncertain_significance"),
        (8, 10, 18, "T", "CLNSIG=Benign"),  # different VCV
    ]
    proof = reader.compare(stream(first), stream(second, "2026-12-15"), "GRCh38")
    assert proof["comparison"] == dict(
        paired=4,
        current_only=3,
        baseline_only=3,
        within_primary=1,
        outside_primary=1,
        additional_traits_changed=1,
        tier_shift=1,
    )
    assert proof["baseline"]["excluded_allele"] == 2
    assert proof["changes"] == [
        dict(
            vcv="VCV000000001",
            allele_id="10",
            site="GRCh38:1-1-A-T",
            kind="tier_shift",
            from_band="B",
            to_band="U",
            baseline_line=6,
            current_line=7,
            left="Likely_benign",
            right="Uncertain_significance",
        )
    ]


def test_wrong_assembly_date_unsorted_or_duplicate_cannot_pass():
    row = (5, 6, 100, "C", "CLNSIG=Benign")
    for handle, message in (
        (stream([row], build="GRCh37"), "wrong VCF header"),
        (stream([row], stamp="2026-12-15"), "wrong VCF header"),
        (stream([row, row]), "duplicate complete identity"),
        (stream([row, (1, *row[1:])]), "out of site order"),
    ):
        with pytest.raises(ValueError, match=message):
            list(reader.positions(handle, "GRCh38", reader.DATES[0], reader.Counter()))


def test_non_primary_contig_is_counted_without_aliasing_the_chromosome():
    rows = stream([(1, 2, 3, "G", "CLNSIG=Benign")]).getvalue()
    data = rows + b"NT_113889.1\t1\t2\tA\tG\t.\t.\tALLELEID=3;CLNSIG=Pathogenic\n"
    counts = reader.Counter()
    assert len(list(reader.positions(BytesIO(data), "GRCh38", reader.DATES[0], counts))) == 1
    assert counts == dict(rows=2, eligible=1, non_primary_contig=1)


def test_grade_separates_incorrect_direction_from_different_allele():
    token = "GRCh37:4-235-C-G"
    row = dict(
        vcv="VCV000000432",
        allele_id="55",
        kind="tier_shift",
        site=token,
        from_band="U",
        to_band="B",
        left="Uncertain_significance",
        right="Likely_benign",
        baseline_line=6,
        current_line=8,
    )
    ref = {"results": {"GRCh37": {"changes": [row]}, "GRCh38": {"changes": []}}}
    head = "vcv\tallele_id\tkind\tfrom_band\tto_band\tbefore\tafter\tGRCh37\tGRCh38\n"
    sample = head + f"VCV000000432\t55\ttier_shift\tU\tB\tUncertain significance\tLikely benign\t{token}\t\n"

    def run(tab):
        return reader.grade(ref, tab)["assemblies"]["GRCh37"]

    assert run(sample)["complete_label_matches"] == 1
    assert run(sample.replace("Likely benign", "Benign"))["discordant"]
    wrong = run(sample.replace("55", "56"))
    assert len(wrong["xml_only"]) == len(wrong["vcf_only"]) == 1
    assert not wrong["discordant"]
    with pytest.raises(ValueError, match="duplicate accession"):
        run(sample + sample.splitlines()[-1])


def test_raw_locations_require_decoded_bytes_and_both_physical_lines():
    token = "GRCh38:4-235-C-G"
    row = dict(
        vcv="VCV000000432",
        allele_id="55",
        kind="tier_shift",
        site=token,
        from_band="U",
        to_band="B",
        left="Uncertain_significance",
        right="Likely_benign",
        baseline_line=6,
        current_line=8,
    )
    ref = dict(
        baseline_decoded="old",
        current_decoded="new",
        baseline={"eligible": 1, "rows": 1},
        current={"eligible": 1, "rows": 2},
        changes=[row],
    )
    info = dict(assembly="GRCh38", counts={"tier_shift": 1})
    event = dict(
        id=row["vcv"],
        allele_id=55,
        before="Uncertain significance",
        after="Likely benign",
        source="clinvar",
        kind="tier_shift",
        matched=token,
    )
    result = dict(
        release={"manifest_sha256": "key", "native": True},
        omitted=0,
        inputs=[
            dict(info, file=1, decoded_sha256="old", sites={"literal_alleles": 1}),
            dict(info, file=2, decoded_sha256="new", sites={"literal_alleles": 1, "out_of_scope": 1}),
        ],
        findings=[dict(event, file=1, line=6), dict(event, file=2, line=8)],
    )
    args = ref, result, "GRCh38", "key", True
    assert reader.verify_locations(*args)["current"]["matches"] == 1
    result["findings"][0]["line"] = 8
    with pytest.raises(ValueError, match="line references"):
        reader.verify_locations(*args)
    result["inputs"][0]["decoded_sha256"] = "new"
    with pytest.raises(ValueError, match="decoded"):
        reader.verify_locations(*args)


def test_checked_in_weekly_panel_and_incomplete_raw_files(tmp_path):
    score = reader.recheck()
    assert score["xml_sha256"] == "99610792e423dc0d5f590aaa1666a89db35d9225c5a3c09c5894da33c2b7dd1f"
    assert score["xml_accessions"] == 427
    for assembly, pairs in zip(reader.ASSEMBLIES, [4617441, 4617073]):
        report = score["assemblies"][assembly]
        assert report["comparison"]["paired"] == pairs
        assert report["comparison"]["within_primary"] == 407
        assert report["complete_label_matches"] == report["vcf_transitions"] == 427
        assert report["exact_by_kind"] == dict(tier_shift=26, conflict_to_tier=46, new_conflict=355)
        assert report["discordant"] == report["vcf_only"] == report["xml_only"] == []
    (tmp_path / "GRCh37-20261208.vcf.gz").write_bytes(b"incomplete")
    with pytest.raises(ValueError, match="different VCF"):
        reader.recheck(tmp_path)
