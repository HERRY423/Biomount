"""Exercise private table previews, real JATS tables, mapping decisions and editions end to end."""

import functools
import gzip
import json
import operator
from hashlib import sha256
from pathlib import Path

import pytest

import biomount as bm
from biomount import report_review as review
from biomount.brief_cli import main


def write(path, data):
    path.write_bytes(data.encode() if isinstance(data, str) else data)
    return path


def read(path):
    return json.loads(path.read_bytes())


def test_real_merged_jats_header_and_exact_comparison(tmp_path, upstream):
    data = upstream("PMC9331514.xml")
    paper = write(tmp_path / "draft.md", "ENSG00000221869 was downregulated.\n\nENSG00000221869 had q_value < .05.")
    preview, dest = tmp_path / "prep", tmp_path / "result"
    view, pin = review.preview(paper, [data], out=preview)
    assert review.verify_preview(preview, expect=pin) == view
    info = view["sources"]["s1"]
    assert "confirm_comparison" in info["reasons"]
    t = next(t for t in info["tables"] if t["table"] == "Tab2")
    assert len(t["columns"]) == 18 and t["rows"] == 13
    assert t["columns"][2]["header"] == ["Control", "Log2FC"]
    assert t["columns"][5]["header"] == ["Control", "Mean normalized counts", "CEBPD"]
    assert len(t["choices"]) == 4
    choices = read(preview / "mapping.json")
    with pytest.raises(ValueError, match="requires confirmation"):
        review.import_review(preview, expect=pin, out=dest, mapping=choices)
    assert not dest.exists()
    decision = choices["sources"]["s1"]
    decision.update(confirmed=True, context={"condition": "Control"})
    decision["fields"]["q_value"]["column"] = 8
    with pytest.raises(ValueError, match="comparison block"):
        review.import_review(preview, expect=pin, out=dest, mapping=choices)
    decision["fields"]["q_value"]["column"] = 4
    result, key = review.import_review(preview, expect=pin, out=dest, mapping=choices, link_symbols=True)
    assert result == review.verify(dest, expect=key)
    assert result["summary"]["verification"] == {"supported": 2}
    assert result["summary"]["symbol_links"]["pending"] == 2
    first, second = [c["current"] for c in result["checks"]]
    assert first["origin"]["raw"] == "−\xa01.73" and first["raw"] == "-1.73"
    assert first["origin"]["header"] == ["Control", "Log2FC"]
    assert first["identity"]["condition"] == "Control"
    assert first["origin"]["key_column"] == 2 and first["origin"]["column"] == 3
    assert first["origin"]["row"] == 1 and first["origin"]["table"] == "Tab2"
    assert second["origin"]["raw"] == "6.40E−54" and second["value"] == 6.4e-54
    assert second["origin"]["column"] == 4
    assert not any(c["admissible"] for c in result["statements"])
    assert first["source_sha256"] == sha256(data.read_bytes()).hexdigest()


def test_original_section_rows_raw_and_adjusted_statistics(tmp_path, upstream):
    source = upstream("PMC5514036.xml")
    paper = write(tmp_path / "p.md", "LOC_Os09g29460.1 was upregulated.\n\nLOC_Os09g29460.1 had q_value < .05.")
    folder = tmp_path / "preview"
    view, pin = review.preview(paper, [source], out=folder)
    info = view["sources"]["s1"]
    assert info["status"] == "ready" and info["tables"][0]["rows"] == 48
    cols = info["selection"]["fields"]
    assert cols["pvalue"]["column"] == 9 and cols["q_value"]["column"] == 8
    a, key = review.import_review(folder, expect=pin, out=tmp_path / "a", link_symbols=True)
    b, other = bm.review_report(paper, [source], out=tmp_path / "b", auto_map=True, link_symbols=True)
    assert a == b and key == other
    obs = [r["current"] for r in a["checks"]]
    assert [o["origin"]["column"] for o in obs] == [7, 8]
    assert all(o["line"] == 32 and o["origin"]["section"] for o in obs)
    assert [o["value"] for o in obs] == [1.852464825, 9.27157e-9]


def test_correction_transposed_rows_and_linked_edits(tmp_path, upstream):
    source = upstream("PMC9187703.xml")
    paper = write(tmp_path / "p.md", "id:T2_GLUCOSE gene_count == 231.\n\nid:T3_GLUCOSE gene_count == 163.")
    preview = tmp_path / "p"
    _, pin = review.preview(paper, [source, source], out=preview)
    selected = read(preview / "mapping.json")
    for slot, name, key in (("s1", "Tabb", "T2_GLUCOSE"), ("s2", "Tabd", "T3_GLUCOSE")):
        selected["sources"][slot] = {
            "table": name,
            "confirmed": True,
            "key": {"role": "id", "labels": {"4": key}},
            "scope": {},
            "fields": {
                "gene_count": {
                    "row": 1,
                    "label": "Number of genes",
                    "unit": "genes",
                    "type": "count",
                    "operators": ["=="],
                }
            },
        }
    result, ref = review.import_review(preview, expect=pin, mapping=selected, out=tmp_path / "draft")
    assert [s["verification"] for s in result["statements"]] == ["falsified", "supported"]
    obs = [r["current"] for r in result["checks"]]
    assert [o["value"] for o in obs] == [1219, 163]
    assert [o["origin"]["table"] for o in obs] == ["Tabb", "Tabd"]
    assert all(o["origin"]["header"] == ["Fasting glucose"] for o in obs)
    assert obs[0]["field"] != obs[1]["field"] and obs[0]["row_sha256"] != obs[1]["row_sha256"]
    assert len(list((tmp_path / "draft/inputs").iterdir())) == 1
    revised, key = review.update(tmp_path / "draft", expect=ref, apply=["S0001"], out=tmp_path / "edited")
    assert (tmp_path / "edited/report.md").read_bytes().startswith(b"id:T2_GLUCOSE gene_count == 1219.")
    assert revised["summary"]["verification"] == {"supported": 2}
    assert revised["checks"][0]["current"]["origin"] == obs[0]["origin"]
    assert review.verify(tmp_path / "edited", expect=key, parent=tmp_path / "draft") == revised
    selected["sources"]["s1"]["fields"]["gene_count"]["label"] = "Total"
    with pytest.raises(ValueError, match="label"):
        review.import_review(preview, expect=pin, mapping=selected, out=tmp_path / "wrong")


def test_cli_preview_fails_closed_and_replays_edited_count(tmp_path, capsys):
    file = write(tmp_path / "values.csv", "id,gene_count\nd1,25\n")
    report = write(tmp_path / "paper.md", "id:d1 gene_count == 17.")
    prep, out = tmp_path / "prep", tmp_path / "review"

    def run(*args):
        return main(["review", *map(str, args)])

    assert run(report, file, "--preview", "--out", prep, "--json", "--fail-on", "mapping") == 1
    result = json.loads(capsys.readouterr().out)
    pin = result["preview_sha256"]
    assert result["summary"] == {"needs_confirmation": 1}
    mapping = read(prep / "mapping.json")
    mapping["sources"]["s1"]["confirmed"] = True
    write(prep / "mapping.json", json.dumps(mapping))
    assert run("--verify-preview", prep, "--expect", pin) == 0
    assert run("--import", prep, "--expect", pin, "--out", out) == 2
    assert not out.exists()
    file.unlink()
    report.unlink()
    capsys.readouterr()
    assert run("--import", prep, "--expect", pin, "--out", out, "--mapping", prep / "mapping.json", "--json") == 0
    active = json.loads(capsys.readouterr().out)
    assert active["summary"]["actions"] == {"review_contradiction": 1}
    assert run("--verify", out, "--expect", active["review_sha256"]) == 0
    assert (out / "report.md").read_text() == "id:d1 gene_count == 17."


def test_edition_choice_cannot_move_to_other_data_or_changed_schema(tmp_path):
    paper = write(tmp_path / "p.md", "id:a gene_count == 17.")
    csv = write(tmp_path / "src.csv", "id,gene_count\na,17\n")
    old = tmp_path / "old"
    _, pin = review.preview(paper, [csv], out=old)
    choice = read(old / "mapping.json")
    choice["sources"]["s1"]["confirmed"] = True
    changed = tmp_path / "new"
    write(csv, "id,gene_count\nb,7\na,25\n")
    _, other = review.preview(paper, [csv], out=changed)
    assert other != pin
    with pytest.raises(ValueError, match="this exact preview"):
        review.import_review(changed, expect=other, out=tmp_path / "wrong", mapping=choice)
    current, key = review.import_review(old, expect=pin, out=tmp_path / "first", mapping=choice)
    assert current["checks"][0]["current"]["value"] == 17
    assert current["checks"][0]["status"] == "proposed"
    monitored, k2 = review.update(tmp_path / "first", expect=key, out=tmp_path / "confirmed", confirm_all=True)
    assert monitored["checks"][0]["status"] == "accepted"
    refreshed, k3 = review.update(tmp_path / "confirmed", [csv], expect=k2, out=tmp_path / "refresh")
    rec = refreshed["checks"][0]
    assert rec["changed"] and rec["status"] == "accepted"
    assert rec["baseline"]["origin"]["row"] == 2 and rec["current"]["origin"]["row"] == 3
    assert rec["current"]["value"] == 25 and rec["baseline"]["value"] == 17
    assert rec["current"]["origin"]["mapping_sha256"] == rec["baseline"]["origin"]["mapping_sha256"]
    assert rec["current"]["source_sha256"] != rec["baseline"]["source_sha256"]
    assert review.verify(tmp_path / "refresh", expect=k3) == refreshed
    for header in ("gene_count,id", "id,gene_count [cells]", "id,other"):
        write(csv, header + "\na,17\n")
        with pytest.raises(ValueError, match="schema changed"):
            review.update(tmp_path / "refresh", [csv], expect=k3, out=tmp_path / "bad")
        assert not (tmp_path / "bad").exists()
    assert review.verify(tmp_path / "first", expect=key) == current


@pytest.mark.parametrize("part", ["report.md", "preview.json", "preview.html", "preview.lock", "input"])
def test_preview_replays_except_mutable_selection(tmp_path, part):
    paper = write(tmp_path / "study.md", "gene:g1 log2FC > 0.")
    source = write(tmp_path / "x.tsv.gz", gzip.compress(b"\xef\xbb\xbfGene\tlog2 FC\ng1\t1\n"))
    root = tmp_path / "preview"
    view, pin = review.preview(paper, [source], out=root)
    assert view["summary"] == {"ready": 1}
    write(root / "mapping.json", "not a mapping")
    assert review.verify_preview(root, expect=pin) == view
    file = next((root / "inputs").iterdir()) if part == "input" else root / part
    file.write_bytes(file.read_bytes() + b" ")
    with pytest.raises(ValueError):
        review.import_review(root, expect=pin, out=tmp_path / "invalid")
    assert not (tmp_path / "invalid").exists()


def test_prior_preview_is_accepted_only_with_exact_replayed_payload_and_editor(tmp_path):
    # The fixture is the first 0.5.0 editor's preview of these two synthetic inputs.
    paper = write(tmp_path / "draft.md", "gene:Tmp1 log2FC > 1.\n")
    src = write(tmp_path / "metrics.tsv", "gene\tlog2FC\nTmp1\t1.5\n")
    prep = tmp_path / "prep"
    view, pin = review.preview(paper, [src], out=prep)
    assert pin == "9d89948fa404727e07bc8b82777952b0748213644c8ba486eb0be0812a531cf3"
    path = prep / "preview.html"
    previous = gzip.decompress((Path(__file__).parent / "fixtures/review-first-preview.html.gz").read_bytes())
    assert previous != path.read_bytes()
    write(path, previous)
    assert review.verify_preview(prep, expect=pin) == view
    report, _ = review.import_review(prep, expect=pin, out=tmp_path / "draft")
    assert report["statements"][0]["verification"] == "supported"
    for altered in (
        previous.replace(b"Tmp1", b"Tmp2"),
        previous.replace(b'{"fields":', b'{ "fields":', 1),
        previous.replace(b"Review table mappings", b"Review different data", 1),
        previous.replace(b'"use strict"', b'"alt strict"', 1),
        previous.replace(b"application/json", b"text/plain", 1),
        previous + b" ",
    ):
        assert altered != previous
        write(path, altered)
        with pytest.raises(ValueError, match="preview products"):
            review.import_review(prep, expect=pin, out=tmp_path / "bad")
        assert not (tmp_path / "bad").exists()


def test_comparison_subsets_are_pinned_and_enforced_per_measurement(tmp_path):
    paper = write(
        tmp_path / "draft.md",
        "\n\n".join(
            f"gene:Tmp1 {clause}."
            for clause in ("log2FC > 1", "log2FC <= 2", "log2FC < 2", "padj < 0.05", "padj >= 0.05", "padj > 0.01")
        ),
    )
    src = write(tmp_path / "table.csv", "gene,log2FC,padj\nTmp1,1.5,0.02\n")
    prep = tmp_path / "prep"
    _, pin = review.preview(paper, [src], out=prep)
    mapping = read(prep / "mapping.json")
    spec = mapping["sources"]["s1"]
    spec["fields"]["log2FoldChange"]["operators"] = [">", "<="]
    spec["fields"]["padj"]["operators"] = ["<", ">="]
    with pytest.raises(ValueError, match="edited_mapping"):
        review.import_review(prep, expect=pin, mapping=mapping, out=tmp_path / "unchecked")
    spec["confirmed"] = True
    view, key = review.import_review(prep, expect=pin, mapping=mapping, out=tmp_path / "draft")
    assert review.verify(tmp_path / "draft", expect=key) == view
    assert view["imports"]["s1"]["mapping"] == spec
    assert [s["verification"] for s in view["statements"]] == [
        "supported",
        "supported",
        "inapplicable",
        "supported",
        "falsified",
        "inapplicable",
    ]
    for i in (2, 5):
        stmt = view["statements"][i]
        assert "operator_not_allowed" in stmt["issues"]
        assert not stmt["trace_sha256"] and not stmt["proposal"]
    for operators in ([], ["==", "=="], ["<", "unknown"]):
        spec["fields"]["padj"]["operators"] = operators
        with pytest.raises(ValueError, match="operator"):
            review.import_review(prep, expect=pin, mapping=mapping, out=tmp_path / "bad")
        assert not (tmp_path / "bad").exists()


def test_preview_checks_schema_and_exclusions_in_both_editions(tmp_path):
    data = write(tmp_path / "data.tsv", "Gene\tlog2FC\nGX\t1\n")
    first = write(tmp_path / "old.tsv", "Gene\tlog2FC [mg]\nGX\t-1\n")
    paper = write(tmp_path / "draft.md", "gene:GX log2FC > 0.")
    failed, pin = review.preview(paper, [data], baseline=[first], out=tmp_path / "drift")
    source = failed["sources"]["s1"]
    assert source["status"] == "unparsed"
    table = source["tables"][0]
    assert table["issue"] == "baseline_schema_changed"
    assert table["earlier"]["headers"] == [["Gene"], ["log2FC [mg]"]]
    with pytest.raises(ValueError):
        review.import_review(tmp_path / "drift", expect=pin, out=tmp_path / "bad")
    first = write(first, "Gene\tlog2FC\nGX\t-1\n\t2\n")
    info, key = review.preview(paper, [data], baseline=[first], out=tmp_path / "clear")
    src = info["sources"]["s1"]
    assert "unreadable_keys" in src["reasons"]
    assert src["tables"][0]["columns"][0]["earlier_invalid_rows"] == [3]
    selected = read(tmp_path / "clear" / "mapping.json")
    selected["sources"]["s1"].update(confirmed=True, skip_invalid_keys=True)
    result, ref = review.import_review(tmp_path / "clear", expect=key, mapping=selected, out=tmp_path / "done")
    assert result["checks"][0]["changed"]
    assert result["coverage"]["sources"]["s1"]["baseline"]["unreadable_keys"]["count"] == 1
    assert review.verify(tmp_path / "done", expect=ref) == result


@pytest.mark.parametrize(
    "flags",
    [
        ["--preview"],
        ["--verify-preview", "prep"],
        ["--preview", "--link-symbols"],
        ["--import", "prep"],
        ["--import", "prep", "unexpected.csv", "--expect", "a" * 64],
        ["--fail-on", "mapping"],
        ["--auto-map", "--mapping", "choices.json"],
        ["--verify-preview", "prep", "--expect", "a" * 64, "--out", "out"],
        ["--preview", "--fail-on", "semantic"],
        ["--preview", "--verify", "review"],
    ],
)
def test_table_import_rejects_incompatible_modes(flags, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit) as exit_status:
        main(["review", *flags])
    assert exit_status.value.code == 2
    assert not list(tmp_path.iterdir())


def test_several_tables_one_file_refresh_and_apply_together(tmp_path, upstream):
    paper = write(tmp_path / "p.md", "id:T2 gene_count == 231.\n\nid:T3 gene_count == 163.")
    src = upstream("PMC9187703.xml")
    prep = tmp_path / "prep"
    _, pin = review.preview(paper, [src], out=prep)
    selected = read(prep / "mapping.json")

    def spec(table, key):
        return {
            "table": table,
            "confirmed": True,
            "key": {"role": "id", "labels": {"4": key}},
            "scope": {},
            "fields": {
                "gene_count": {
                    "row": 1,
                    "label": "Number of genes",
                    "unit": "genes",
                    "type": "count",
                    "operators": ["=="],
                }
            },
        }

    selected["sources"]["s1"] = spec("Tabb", "T2")
    selected["additional"] = [{"source": "s1", "mapping": spec("Tabd", "T3")}]
    result, k = review.import_review(prep, expect=pin, mapping=selected, out=tmp_path / "current")
    assert result["summary"]["verification"] == {"supported": 1, "falsified": 1}
    assert result["shared_inputs"] == {"s2": "s1"}
    assert len(list((tmp_path / "current/inputs").iterdir())) == 1
    changed = write(tmp_path / "new.xml", src.read_bytes() + b"\n")
    for num, params in enumerate(({"evidence": [changed]}, {"replacements": {"s1": changed}})):
        now = tmp_path / f"next{num}"
        item, ref = review.update(tmp_path / "current", expect=k, out=now, **params)
        assert item["sources"]["s1"] == item["sources"]["s2"]
        assert item["sources"]["s1"]["baseline"] == result["sources"]["s1"]["current"]
        assert len(list((now / "inputs").iterdir())) == 2 and item["carried"] == []
        assert {row["current"]["source_sha256"] for row in item["checks"]} == {
            sha256(changed.read_bytes()).hexdigest()
        }
        assert review.verify(now, expect=ref) == item
    with pytest.raises(ValueError, match="original source"):
        review.update(tmp_path / "current", expect=k, replacements={"s2": changed}, out=tmp_path / "mixed")
    revised, ref = review.update(tmp_path / "current", expect=k, out=tmp_path / "correct", apply=["S0001"])
    assert revised["shared_inputs"] == result["shared_inputs"]
    assert review.verify(tmp_path / "correct", expect=ref, parent=tmp_path / "current") == revised


@pytest.mark.parametrize("mode", ["unconfirmed", "chained", "duplicate", "too_many", "wrong_shape"])
def test_additional_selections_are_explicit_bounded_and_distinct(tmp_path, mode):
    src = write(tmp_path / "data.csv", "id,pvalue,padj\na,.8,.9\n")
    report = write(tmp_path / "report.md", "id:a padj < .05.")
    prep = tmp_path / "p"
    _, pin = review.preview(report, [src], out=prep)
    m = read(prep / "mapping.json")
    spec = dict(m["sources"]["s1"], confirmed=mode != "unconfirmed")
    extra = {"source": "s2" if mode == "chained" else "s1", "mapping": spec}
    m["additional"] = [extra] * (16 if mode == "too_many" else 1)
    if mode == "wrong_shape":
        m["additional"] = extra
    with pytest.raises(ValueError):
        review.import_review(prep, expect=pin, mapping=m, out=tmp_path / "failed")
    assert not (tmp_path / "failed").exists()


def test_published_correction_same_article_earlier_tables_and_refresh(tmp_path, upstream):
    article = upstream("PMC9187703.xml")
    old = ([17, 27, 231, 11, 61, 13], [43, 189, 98, 38, 31, 9])
    new = ([25, 27, 1219, 76, 73, 29], [177, 443, 163, 112, 70, 27])
    labels = ["BMI", "M_VALUE", "GLUCOSE", "FFA", "HMW", "CSA"]

    def selection(number, earlier, current):
        return {
            "table": current,
            "baseline_table": earlier,
            "confirmed": True,
            "key": {"role": "id", "labels": {str(i + 2): f"T{number}_{k}" for i, k in enumerate(labels)}},
            "scope": {},
            "fields": {
                "gene_count": {
                    "row": 1,
                    "label": "Number of genes",
                    "type": "count",
                    "unit": "genes",
                    "operators": ["=="],
                }
            },
        }

    paper = write(
        tmp_path / "report.md",
        "\n\n".join(
            f"id:T{i}_{label} gene_count == {v}."
            for i, values in enumerate(old, 2)
            for label, v in zip(labels, values)
        ),
    )
    prep = tmp_path / "p"
    info, pin = review.preview(paper, [article], baseline=[article], out=prep)
    table = info["sources"]["s1"]["tables"][1]
    assert table["table"] == "Tabb" and [x["table"] for x in table["baseline_choices"]] == ["Taba"]
    mapping = read(prep / "mapping.json")
    mapping["sources"]["s1"] = selection(2, "Tabc", "Tabb")
    mapping["additional"] = [{"source": "s1", "mapping": selection(3, "Tabc", "Tabd")}]
    with pytest.raises(ValueError, match="earlier table"):
        review.import_review(prep, expect=pin, mapping=mapping, out=tmp_path / "bad")
    mapping["sources"]["s1"]["baseline_table"] = "Taba"
    result, k = review.import_review(prep, expect=pin, mapping=mapping, out=tmp_path / "done")
    assert result["baseline_tables"] == {"s1": "Taba", "s2": "Tabc"}
    assert result["summary"]["verification"] == {"supported": 1, "falsified": 11}
    assert [c["baseline"]["value"] for c in result["checks"]] == functools.reduce(operator.iadd, old, [])
    assert [c["current"]["value"] for c in result["checks"]] == functools.reduce(operator.iadd, new, [])
    assert sum(c["changed"] for c in result["checks"]) == 11
    assert {c["current"]["origin"]["table"] for c in result["checks"]} == {"Tabb", "Tabd"}
    assert {c["baseline"]["origin"]["table"] for c in result["checks"]} == {"Taba", "Tabc"}
    assert len(list((tmp_path / "done/inputs").iterdir())) == 1
    corrected = [s["id"] for s in result["statements"] if s["verification"] == "falsified"]
    updated, key = review.update(tmp_path / "done", expect=k, apply=corrected, out=tmp_path / "edited")
    assert updated["summary"]["verification"] == {"supported": 12}
    assert review.verify(tmp_path / "edited", expect=key, parent=tmp_path / "done") == updated
    newer, ref = review.update(tmp_path / "edited", [article], expect=key, out=tmp_path / "again")
    assert "baseline_tables" not in newer
    assert [c["baseline"]["value"] for c in newer["checks"]] == functools.reduce(operator.iadd, new, [])
    assert all(not c["changed"] for c in newer["checks"])
    assert review.verify(tmp_path / "again", expect=ref) == newer


def test_mixed_direction_labels_block_sign_inference_but_not_literal_numbers(tmp_path, upstream):
    src = upstream("PMC11936997.xml")
    draft = write(
        tmp_path / "paper.md",
        "gene:CCoAOMT_1 was downregulated.\n\ngene:DFR was downregulated.\n\ngene:CCoAOMT_1 log2FC > 0.\n\ngene:DFR log2FC < 0.\n\ngene:CCoAOMT_1 pvalue < .05.\n\ngene:CCoAOMT_1 was downregulated (log2FC > 0).",
    )
    prep = tmp_path / "p"
    view, pin = review.preview(draft, [src], out=prep)
    entry = view["sources"]["s1"]
    assert "confirm_direction" in entry["reasons"]
    assert entry["tables"][0]["direction_counts"] == {"negative_is_up": 5, "positive_is_up": 1}
    selected = read(prep / "mapping.json")
    with pytest.raises(ValueError, match="direction"):
        review.import_review(prep, expect=pin, out=tmp_path / "unknown")
    for policy, expected in [
        ("numeric_only", ["inapplicable", "inapplicable"]),
        ("positive_is_up", ["inapplicable", "supported"]),
        ("negative_is_up", ["supported", "inapplicable"]),
    ]:
        selected["sources"]["s1"].update(confirmed=True, direction=policy)
        result, ref = review.import_review(prep, expect=pin, out=tmp_path / policy, mapping=selected)
        claims = result["statements"]
        assert [s["verification"] for s in claims[:5]] == [*expected, "supported", "supported", "invalid_input"]
        assert claims[5]["verification"] == expected[0]
        assert not any(c["proposal"] for c in claims)
        assert all(c["trace_sha256"] is None for c in claims if c["verification"] != "supported")
        assert result["checks"][4]["current"]["origin"]["raw"] == "1.95.E-10"
        if policy == "positive_is_up":
            assert "direction_label_mismatch" in claims[0]["issues"]
            assert result["checks"][0]["current"]["origin"]["direction_label"] == {
                "row": 1,
                "column": 2,
                "raw": "Down",
                "consistent_with": "negative_is_up",
            }
        assert review.verify(tmp_path / policy, expect=ref) == result
