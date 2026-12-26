"""Grounding, transition and coverage controls for the manuscript reviewer."""

import csv
import gzip
from collections import Counter
from hashlib import sha256

import pytest

from biomount import radar, report_review


def test_unmodified_nf_core_and_clinvar_data(upstream, tmp_path):
    vcf = upstream("clinvar_20261215_grch38_window.vcf")
    table = upstream("treatment_mCherry_hND6_.deseq2.results.tsv")
    paper = tmp_path / "note.qmd"
    paper.write_text(
        "---\ntitle: review\n---\n# Results\n\n"
        "VCV001749764 is Likely benign. AlleleID 1810683 has at least two review stars.\n"
        "GRCh38:1-55039894-G-C is Likely benign.\n\n"
        "ENSMUSG00000076613 has adjusted p-value < 5% and log2FC > 1.\n"
        "ENSMUSG00000023978 padj < 0.05.\n",
        encoding="utf-8",
    )
    result, pin = report_review.create(paper, [vcf, table], out=tmp_path / "draft")
    rows = result["checks"]
    assert len(rows) == 6 and rows[0]["span"]["line"] == 6
    assert [r["current"]["value"] for r in rows] == ["Likely benign", 2, "Likely benign", 1.769978e-15, 10.3761, None]
    assert [r["current"]["state"] for r in rows] == ["supported"] * 5 + ["undetermined"]
    assert rows[0]["current"]["field"] == "INFO.CLNSIG" and rows[0]["current"]["raw"] == "Likely_benign"
    assert rows[1]["current"]["field"] == "INFO.CLNREVSTAT"
    assert len({r["current"]["row_sha256"] for r in rows[:3]}) == 1
    for row in rows:
        obs = row["current"]
        source = vcf if row["rule"]["source"] == "s1" else table
        assert obs["source_sha256"] == sha256(source.read_bytes()).hexdigest()
        line = source.read_bytes().splitlines()[obs["line"] - 1]
        if source == vcf:
            assert obs["row_sha256"] == sha256(line).hexdigest() and b"ALLELEID=1810683;" in line
        else:
            assert line.startswith(row["rule"]["row"].encode() + b"\t")
    assert rows[-1]["status"] == "unlinked" and rows[-1]["issue"] == "missing_value"
    confirmed, accepted_pin = report_review.update(
        tmp_path / "draft", out=tmp_path / "locked", expect=pin, confirm_all=True
    )
    assert confirmed["summary"]["accepted"] == 5
    assert report_review.verify(tmp_path / "locked", expect=accepted_pin) == confirmed


def test_historical_panel_exact_rule_recovers_all_within_band_flips(tmp_path):
    """Fixed report-style queries on public projections. This is a regression, not a general recall estimate."""
    from benchmarks.bioclaimbench.panel import PINS
    from examples.discovery.panel import CONFLICTS, PANEL, REFUTES, SUPPORTS

    def read(name):
        path = PANEL / name
        assert sha256(path.read_bytes()).hexdigest() == PINS[name]
        with path.open(encoding="utf-8", newline="") as stream:
            return {r["#AlleleID"]: r for r in csv.DictReader(stream, delimiter="\t") if r["Assembly"] == "GRCh38"}

    def broad(label):
        return (
            "supported"
            if label in SUPPORTS
            else "falsified"
            if label in REFUTES
            else "conflicted"
            if label in CONFLICTS
            else "undetermined"
        )

    before, after = map(read, ("2020-12.tsv", "2026-12.tsv"))
    assert before.keys() <= after.keys() and (len(before), len(after)) == (799, 1059)
    scan = radar.scan([PANEL / "queries.vcf"], limit=5000)
    hits = {f["allele_id"] for f in scan["findings"]}
    assert not scan["omitted"] and len(hits) == 236
    report = tmp_path / "report.md"
    report.write_text(
        "".join(f"AlleleID {i}: ClinicalSignificance == Pathogenic. AlleleID {i} is P/LP.\n" for i in after),
        encoding="utf-8",
    )
    first, pin = report_review.create(report, [PANEL / "2020-12.tsv"], assembly="GRCh38", out=tmp_path / "draft")
    assert first["summary"]["proposed"] == 2 * len(before)
    result, pin = report_review.update(
        tmp_path / "draft", [PANEL / "2026-12.tsv"], out=tmp_path / "monitor", expect=pin, confirm_all=True
    )
    assert result == report_review.verify(tmp_path / "monitor", expect=pin)
    assert result["summary"]["preview"]["events"] == {"gained_coverage": 520}
    exact, grouped = set(), set()
    missed = Counter()
    for r in result["checks"]:
        key = r["rule"]["row"]
        if key not in before:
            assert r["status"] == "proposed" and r["event"] == "gained_coverage" and not r["changed"]
            continue
        assert r["status"] == "accepted"
        a, b = before[key]["ClinicalSignificance"], after[key]["ClinicalSignificance"]
        assert (r["baseline"]["value"], r["current"]["value"]) == (a, b)
        if r["rule"]["op"] == "labels":
            assert (r["baseline"]["state"], r["current"]["state"]) == (broad(a), broad(b))
            if r["changed"]:
                grouped.add(key)
        else:
            assert r["changed"] == ((a == "Pathogenic") != (b == "Pathogenic"))
            if r["changed"]:
                exact.add(key)
                if key not in hits:
                    assert broad(a) == broad(b)
                    missed[r["event"]] += 1
    assert (len(exact), len(grouped)) == (132, 221)
    assert grouped <= hits
    assert missed == {"now_false": 64, "now_supported": 16}
    assert result["summary"]["monitored"]["changed"] == 353


def test_identity_is_pinned_across_a_coverage_gap(tmp_path):
    report = tmp_path / "report.md"
    report.write_text("AlleleID 44 is Pathogenic.")
    table = tmp_path / "evidence.tsv"
    header = "AlleleID\tVariationID\tHGNC_ID\tGeneSymbol\tClinicalSignificance\n"
    table.write_text(header + "44\t101\tHGNC:1\tOLD\tPathogenic\n")
    _, pin = report_review.create(report, [table], out=tmp_path / "draft")
    table.write_text(header + "44\t101\tHGNC:1\tRENAMED\tPathogenic\n")
    a, pin = report_review.update(tmp_path / "draft", [table], out=tmp_path / "a", confirm_all=True, expect=pin)
    assert a["checks"][0]["event"] == "unchanged"
    table.write_text(header)
    b, pin = report_review.update(tmp_path / "a", [table], out=tmp_path / "b", expect=pin)
    assert b["checks"][0]["event"] == "lost_coverage"
    table.write_text(header + "44\t101\tHGNC:2\tRENAMED\tBenign\n")
    c, pin = report_review.update(tmp_path / "b", [table], out=tmp_path / "c", expect=pin)
    (check,) = c["checks"]
    assert check["current"]["issue"] == "identity_mismatch"
    assert check["current"]["state"] == "undetermined" and check["event"] == "not_comparable"
    assert check["identity"]["HGNC_ID"] == "HGNC:1"
    assert not check["changed"] and check["attention"]
    assert c == report_review.verify(tmp_path / "c", expect=pin)


@pytest.mark.parametrize(
    "issue,body",
    [
        ("ambiguous_row", "A\t0.01\nA\t0.02\n"),
        ("missing_value", "A\tNA\n"),
        ("invalid_value", "A\t-0.01\n"),
        ("invalid_value", "A\t1.2\n"),
        ("invalid_value", "A\t1e-500\n"),
        ("invalid_value", "A\tInfinity\n"),
        ("invalid_value", "A\t5%\n"),
    ],
)
def test_bad_observation_does_not_suppress_other_checks(tmp_path, issue, body):
    note, table = tmp_path / "note.md", tmp_path / "t.tsv"
    note.write_text("gene:A padj < .05. gene:B padj < .05.")
    table.write_text("gene_id\tpadj\n" + body + "B\t0.03\n")
    result, _ = report_review.create(note, [table], out=tmp_path / "draft")
    a, b = result["checks"]
    assert a["issue"] == issue and a["status"] == "unlinked" and not a["confirmable"]
    assert b["current"]["state"] == "supported"


_VCF = (
    "##fileformat=VCFv4.2\n##reference=GRCh38\n"
    '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    "1\t100\t.\tA\tC,G\t.\tPASS\tAF=0.07,0.002\n"
)


def test_vcf_allele_specific_frequency_and_gzip(tmp_path):
    note, table = tmp_path / "note.md", tmp_path / "t.vcf.gz"
    note.write_text("GRCh38:1-100-A-G AF < 1%. chr1:100 A>C INFO.AF <= .01.")
    table.write_bytes(gzip.compress(_VCF.encode()))
    result, _ = report_review.create(note, [table], out=tmp_path / "draft", assembly="GRCh38")
    a, b = result["checks"]
    assert a["current"]["value"] == 0.002 and a["current"]["state"] == "supported"
    assert b["current"]["value"] == 0.07 and b["current"]["state"] == "falsified"
    assert (
        tmp_path / "draft" / "inputs" / (a["current"]["source_sha256"] + ".vcf.gz")
    ).read_bytes() == table.read_bytes()


@pytest.mark.parametrize(
    "source",
    [
        _VCF.replace("\tINFO\n", "\tINFO\tFORMAT\tpatient\n"),
        _VCF.replace("GRCh38", "GRCh37"),
        _VCF.replace("GRCh38", "unknown"),
        _VCF.replace("Number=A", "Number=."),
        _VCF.replace("0.07,0.002", "0.07"),
        _VCF.replace("0.07,0.002", "1.07,0.002"),
        _VCF.replace("AF=0.07,0.002", "AF=0.07,0.002;AF=1"),
        _VCF.replace("C,G", "C,C"),
        _VCF.replace("C,G", "C,<DEL>"),
    ],
)
def test_invalid_or_private_vcf_never_publishes(tmp_path, source):
    note, table = tmp_path / "note.md", tmp_path / "t.vcf"
    note.write_text("GRCh38:1-100-A-G AF < 1%.")
    table.write_text(source)
    with pytest.raises(ValueError):
        report_review.create(note, [table], out=tmp_path / "draft", assembly="GRCh38")
    assert not (tmp_path / "draft").exists() and not list(tmp_path.glob(".bm-review-*"))


def test_site_only_radar_does_not_supply_a_missing_study_label(tmp_path):
    paper, variants = tmp_path / "report.md", tmp_path / "sites.vcf"
    paper.write_text(
        "# Note\n\nSee https://doi.org/10.1002/jcp.22146\n\n"
        "GRCh38:1-110064634-G-A is Pathogenic.\nGRCh38:1-110064634-G-C is Benign.\n"
    )
    variants.write_text(
        "##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t110064634\t.\tG\tA,C\t.\t.\t.\n"
    )
    result, pin = report_review.create(paper, [variants], out=tmp_path / "review")
    note, a, c = result["checks"]
    assert result["advisories"]["counts"] == {"retraction": 1, "tier_shift": 1}
    assert len(note["line_leads"]) == len(a["site_leads"]) == 1
    assert result["advisories"]["findings"][a["site_leads"][0] - 1]["matched"] == "GRCh38:1-110064634-G-A"
    assert not c["site_leads"] and not note["site_leads"] and not a["line_leads"]
    assert result["coverage"]["excluded_nonblank_lines"] == 1
    scope = result["coverage"]["sources"]["s1"]["current"]
    assert scope["records"] == 2 and scope["lines"] == 1 and scope["measured"] == 0
    assert a["issue"] == c["issue"] == "missing_column"
    assert a["status"] == c["status"] == "unlinked" and not a["changed"]
    assert result == report_review.verify(tmp_path / "review", expect=pin)


def test_complete_citation_inventory_from_unmodified_pmc_reports(upstream, tmp_path):
    articles = [
        (upstream("PMC4796320.1.txt"), 38, 37, "PMID:26969326"),
        (upstream("PMC4985612.1.txt"), 33, 32, "PMID:26681312"),
    ]
    for path, mentions, unique, pmid in articles:
        root = tmp_path / path.stem
        view, pin = report_review.create(path, out=root)
        refs = view["coverage"]["references"]
        assert len(refs) == mentions and view["coverage"]["distinct_references"] == unique
        assert [r["identifier"] for r in refs if r["identifier"].startswith("PMID:")] == [pmid]
        assert all(1 <= r["line"] <= view["coverage"]["lines"] for r in refs)
        assert not view["summary"]["accepted"] and not view["summary"]["proposed"]
        assert all(not r["changed"] and not r["confirmable"] for r in view["checks"])
        assert report_review.verify(root, expect=pin) == view
    assert sum(r["identifier"] == "doi:10.1101/gr.229102" for r in refs) == 2
    assert view["coverage"]["citations_with_leads"] == 0


def test_unknown_status_never_defaults_to_zero_stars(tmp_path):
    note, data = tmp_path / "note.md", tmp_path / "stars.tsv"
    note.write_text("VCV000598618 has fewer than two stars.")
    data.write_text("id\tReviewStatus\nVCV000598618\tunknown future category\n")
    result, _ = report_review.create(note, [data], out=tmp_path / "unknown")
    (check,) = result["checks"]
    assert check["issue"] == "unknown_review_status" and not check["confirmable"]
    assert check["current"]["value"] is None


def test_assembly_scope_and_explicit_version_are_never_guessed(tmp_path):
    note, table = tmp_path / "study.md", tmp_path / "f.tsv"
    note.write_text("AlleleID 1 is Benign. VCV000000099.3 is Benign. GRCh37:1-23-C-G is Benign. chr1:23 C>G is Benign.")
    table.write_text("AlleleID\tVariationID\tAssembly\tClinicalSignificance\n1\t99\tGRCh37\tBenign\n")
    result, _ = report_review.create(note, [table], out=tmp_path / "other", assembly="GRCh38")
    assert result["checks"][0]["issue"] == result["checks"][2]["issue"] == "assembly_mismatch"
    assert result["checks"][1]["issue"] == "no_matching_row"
    assert result["coverage"]["sources"]["s1"]["current"]["in_scope"] == 0
    missing, _ = report_review.create(note, [table], out=tmp_path / "unknown")
    assert missing["checks"][3]["issue"] == "assembly_required"


def test_missing_source_column_is_retained_when_it_disappears(tmp_path):
    note, table = tmp_path / "study.md", tmp_path / "data.csv"
    note.write_text("gene:Alpha padj < .05.")
    table.write_text("gene_id,padj\nAlpha,0.04\n")
    _, pin = report_review.create(note, [table], out=tmp_path / "draft")
    table.write_text("gene_id,pvalue\nAlpha,0.01\n")
    result, _ = report_review.update(tmp_path / "draft", [table], out=tmp_path / "next", confirm_all=True, expect=pin)
    (check,) = result["checks"]
    assert check["event"] == "lost_coverage" and check["current"]["issue"] == "missing_column"
    assert check["current"]["line"] == 2
    assert check["current"]["state"] == "undetermined"


@pytest.mark.parametrize(
    "claim,header,data,reason",
    [
        (
            "VCV000000101 is Pathogenic.",
            "ID\tVariation ID\tClinical significance",
            "VCV000000101\t102\tPathogenic",
            "identity_mismatch",
        ),
        (
            "VCV000000101.2 is Pathogenic.",
            "id\tVCV\tCLNSIG",
            "VCV000000101.2\tVCV000000101.3\tPathogenic",
            "identity_mismatch",
        ),
        ("rs152 is Pathogenic.", "ID\trsid\tCLNSIG", "rs152\trs253\tPathogenic", "identity_mismatch"),
        ("AlleleID 10 is Pathogenic.", "Allele ID\tHGNC_ID\tCLNSIG", "10\t HGNC:1\tPathogenic", "invalid_identity"),
        ("AlleleID 10 is Pathogenic.", "AlleleID\tCLNSIG", "10\tPathogenic|Benign", "ambiguous_value"),
        (
            "VCV000000101 has at least two stars.",
            "VCV\treview_stars\tReview status",
            "VCV000000101\t3\tcriteria provided, single submitter",
            "ambiguous_value",
        ),
        (
            "GRCh38:1-123-A-C AF < 1%.",
            "allele\tAssembly\tchrom\tpos_vcf\tref_vcf\talt_vcf\tAF",
            "GRCh38:1-123-A-C\tGRCh38\t1\t123\tA\tG\t0.02",
            "identity_mismatch",
        ),
        ("gene:A donors > 10.", "Gene\tdonors", "A\t12.5", "invalid_value"),
        ("gene:A submitters < 3.", "Symbol\tsubmitters", "A\t-1", "invalid_value"),
    ],
)
def test_conflicting_source_fields_never_silently_choose_a_value(tmp_path, claim, header, data, reason):
    note, table = tmp_path / "study.md", tmp_path / "data.tsv"
    note.write_text(claim)
    table.write_text(header + "\n" + data + "\n")
    draft = tmp_path / "draft"
    view, pin = report_review.create(note, [table], out=draft)
    (row,) = view["checks"]
    assert row["issue"] == reason
    assert row["status"] == "unlinked" and not row["confirmable"]
    assert row["current"]["value"] is None and row["current"]["state"] == "undetermined"
    with pytest.raises(ValueError, match="eligible"):
        report_review.update(draft, out=tmp_path / "bad", expect=pin, confirm_all=True)
    assert view == report_review.verify(draft, expect=pin)


def test_disagreeing_vcf_id_and_declared_info_are_not_resolved_by_order(tmp_path):
    note, table = tmp_path / "note.md", tmp_path / "sites.vcf"
    note.write_text("rs152 AF < 1%.")
    table.write_text(
        _VCF.split("#CHROM")[0] + '##INFO=<ID=RS,Number=1,Type=Integer,Description="dbSNP identifier">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t100\trs152\tA\tC\t.\tPASS\tAF=0.002;RS=253\n"
    )
    with pytest.raises(ValueError, match="ID and INFO disagree"):
        report_review.create(note, [table], out=tmp_path / "bad")
    assert not (tmp_path / "bad").exists()


def test_markdown_tables_keep_headers_and_cell_positions_on_real_data(upstream, tmp_path):
    paper = tmp_path / "results.qmd"
    table = upstream("treatment_mCherry_hND6_.deseq2.results.tsv")
    vcf = upstream("clinvar_20261215_grch38_window.vcf")
    header = "| Gene ID | **padj** | log2FC |"
    paper.write_text(
        "# Results\n\n" + header + "\n|:---|---:|---:|\n"
        "| `ENSMUSG00000076613` | < 5% | 10.3761 |\n\n"
        "Allele ID | Clinical Significance | review stars\n---|:---|---:\n"
        "1810683 | Likely benign | >= 2\n\n"
        "| 位点 | 分类 |\n| --- | --- |\n| GRCh38:1-55039894-G-C | 可能良性 |\n",
        encoding="utf-8",
    )
    draft, active = tmp_path / "draft", tmp_path / "active"
    result, pin = report_review.create(paper, [table, vcf], out=draft)
    rows = result["checks"]
    assert (result["summary"]["spans"], result["summary"]["proposed"]) == (3, 5)
    assert [r["current"]["state"] for r in rows] == ["supported"] * 5
    assert [r["span"]["line"] for r in rows] == [5, 5, 9, 9, 13]
    assert [r["span"]["table"]["column"] for r in rows] == [2, 3, 2, 3, 2]
    assert rows[0]["span"]["table"]["header_sha256"] == sha256(header.encode()).hexdigest()
    assert rows[0]["span"]["table"]["header_line"] == 3
    assert rows[0]["rule"]["value"] == 0.05 and rows[1]["rule"]["op"] == "=="
    assert rows[2]["rule"]["row"] == "1810683" and rows[4]["rule"]["key"] == "variant"
    assert rows[2]["current"]["row_sha256"] == rows[4]["current"]["row_sha256"]
    html = (draft / "review.html").read_text(encoding="utf-8")
    assert "table column 2" in html and "Table header · L3" in html
    confirmed, pin = report_review.update(draft, out=active, confirm_all=True, expect=pin)
    assert confirmed["summary"]["accepted"] == 5
    assert report_review.verify(active, expect=pin) == confirmed


def test_equivalent_identifiers_do_not_conflate_allele_and_variation(tmp_path):
    note, source = tmp_path / "paper.md", tmp_path / "classified.csv.gz"
    note.write_text(
        "VariationID 101 is Likely benign. AlleleID 101 is Likely benign. "
        "rs102 is Likely benign. VCV000000101.1 is Likely benign."
    )
    source.write_bytes(gzip.compress(b"ID,VCV,Allele ID,CLNSIG\nrs102,VCV000000101,200,Likely_benign\n"))
    view, pin = report_review.create(note, [source], out=tmp_path / "draft")
    var, allele, rs, versioned = view["checks"]
    assert var["current"]["row_sha256"] == rs["current"]["row_sha256"]
    assert var["identity"] == rs["identity"] == {"VariationID": "101", "AlleleID": "200"}
    assert allele["issue"] == versioned["issue"] == "no_matching_row"
    assert view["summary"]["proposed"] == 2
    assert report_review.verify(tmp_path / "draft", expect=pin) == view
