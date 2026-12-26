"""Existing report -> pinned proposals -> reviewed graph -> changed local evidence."""

import json
import os
import subprocess
import sys
from hashlib import sha256
from pathlib import Path

import pytest

import biomount as bm
from biomount import report_review
from biomount.brief_cli import main


def text(path, data):
    path.write_bytes(data.encode())
    return path


def decide(pin, *choices):
    return {"review_sha256": pin, "decisions": list(choices)}


def action(name, choice, reason="", **extra):
    return dict(id=name, choice=choice, reason=reason, **extra)


def test_round_trip_decline_defer_reopen_and_move(tmp_path):
    note = text(
        tmp_path / "study.md",
        "# Study\n\nAlleleID 44 is Pathogenic. AlleleID 44 is P/LP.\n\n"
        "VCV000000101 has at least two stars.\nWe need a new control.\n",
    )
    header = "AlleleID\tVariationID\tClinicalSignificance\tstars\n"
    a = text(tmp_path / "a.tsv", header + "44\t101\tPathogenic\t3\n")
    b = text(tmp_path / "b.tsv", header + "44\t101\tLikely pathogenic\t1\n")
    draft, active, seen, repeat, back = (tmp_path / name for name in ("draft", "active", "seen", "repeat", "back"))
    result, pin = report_review.create(note, [a], out=draft)
    assert result["summary"]["proposed"] == 3
    assert not (draft / "biomount.lock").exists()
    assert {r["event"] for r in result["checks"]} == {"initial", None}
    assert result["checks"][1]["span"]["column"] == 28
    assert result["checks"][2]["span"]["paragraph"] == 3
    assert all(r["baseline"] is None for r in result["checks"])
    assert not any(r["changed"] for r in result["checks"])
    assert draft.joinpath("report.md").read_bytes() == note.read_bytes()
    assert sha256(draft.joinpath("review.lock").read_bytes()).hexdigest() == pin
    decision = decide(
        pin,
        action("R0001", "accept"),
        action("R0002", "accept"),
        action("R0003", "defer", "Check the source"),
        action("R0004", "reject", "Commentary"),
    )
    result, pin2 = report_review.update(draft, [b], out=active, expect=pin, decisions=decision)
    assert result["parent_sha256"] == pin
    exact, broad, rating, prose = result["checks"]
    assert exact["event"] == "now_false" and exact["changed"]
    assert broad["value_changed"] and not broad["changed"] and broad["event"] == "unchanged"
    assert exact["baseline"]["value"] == "Pathogenic"
    assert exact["current"]["value"] == "Likely pathogenic"
    assert (
        rating["status"] == "proposed"
        and rating["disposition"] == "reopened"
        and rating["followup"]["choice"] == "defer"
    )
    assert rating["event"] == "now_false" and rating["reopened"]
    assert prose["status"] == "rejected" and prose["reason"] == "Commentary"
    assert result["paragraphs"][0]["attention"] == ["R0001"]
    assert result["summary"]["review_paragraphs"] == result["summary"]["monitored"]["changed"] == 1
    assert result["summary"]["preview"]["changed"] == 1
    view = bm.open_session(active / "biomount.lock", expect_lock=result["session_sha256"])
    assert set(view.rows) == {"R0001", "R0002"} and not view.config["public"]
    assert view.rows["R0001"]["event"] == "now_false"
    with pytest.raises(ValueError, match="eligible"):
        report_review.update(active, out=seen, confirm_all=True, expect=pin2)
    result, pin3 = report_review.update(
        active,
        out=seen,
        decisions=decide(pin2, action("R0001", "acknowledge", "Corrected draft"), action("R0003", "accept")),
    )
    assert result["checks"][0]["disposition"] == "acknowledge"
    assert result["summary"]["review_paragraphs"] == 1
    # A new file digest and a different line number do not change the observation.
    c = text(tmp_path / "c.tsv", header + "99\t999\tBenign\t2\n44\t101\tLikely pathogenic\t1\n")
    result, pin4 = report_review.update(seen, [c], out=repeat, expect=pin3)
    assert not result["checks"][0]["attention"] and not result["checks"][0]["reopened"]
    assert result["checks"][0]["current"]["line"] == 3
    assert result["checks"][2]["attention"]
    result, pin5 = report_review.update(repeat, [a], out=back, expect=pin4)
    assert result["checks"][0]["event"] == "now_supported"
    assert result["checks"][0]["reopened"] and result["checks"][0]["attention"]
    assert result["checks"][0]["followup"]["reason"] == "Corrected draft"
    assert result["checks"][3]["status"] == "rejected"
    assert result["generation"] == 5
    reverted, _ = report_review.update(back, [b], out=tmp_path / "reverted", expect=pin5)
    assert reverted["checks"][0]["reopened"] and reverted["checks"][0]["attention"]
    for path in (note, a, b, c):
        path.unlink()
    moved = back.rename(tmp_path / "moved")
    assert report_review.verify(moved, expect=pin5) == result
    assert report_review.verify(draft, expect=pin)["summary"]["accepted"] == 0
    if os.name != "nt":
        assert all(p.stat().st_mode & 0o077 == 0 for p in [moved, *moved.rglob("*")])


def test_correlated_missing_evidence_is_not_stable_or_a_flip(tmp_path):
    report = text(tmp_path / "study.qmd", "gene:A padj < .05. gene:B padj < .05. gene:C padj < .05.\n")
    a = text(tmp_path / "a.tsv", "gene_id\tpadj\nA\t0.01\nC\tNA\n")
    b = text(tmp_path / "b.tsv", "gene_id\tpadj\nC\t.\nB\t0.04\n")
    initial, pin = report_review.create(report, [b], baseline=[a], out=tmp_path / "first")
    checks = initial["checks"]
    assert [r["event"] for r in checks] == ["lost_coverage", "gained_coverage", "not_comparable"]
    assert [r["status"] for r in checks] == ["proposed", "proposed", "unlinked"]
    assert [r["current"]["state"] for r in checks] == ["undetermined", "supported", "undetermined"]
    confirmed, _ = report_review.update(tmp_path / "first", out=tmp_path / "second", expect=pin, confirm_all=True)
    assert confirmed["summary"]["monitored"]["changed"] == 0
    assert confirmed["summary"]["monitored"]["attention"] == 2
    assert confirmed["paragraphs"][0]["attention"] == ["R0001", "R0002"]
    assert confirmed["summary"]["review_paragraphs"] == 1


def test_review_only_then_attach_evidence_and_correct_ambiguous_rule(tmp_path):
    report = text(tmp_path / "note.txt", "gene:A log2FC > 1. We expect the signal to persist.")
    data = text(tmp_path / "de.csv", "gene_id,log2FoldChange\nA,1.2\n")
    other = text(tmp_path / "replication.csv", "gene_id,log2FoldChange\nA,0.9\n")
    one, pin = report_review.create(report, out=tmp_path / "one")
    assert one["checks"][0]["issue"] == "no_local_evidence"
    two, pin = report_review.update(tmp_path / "one", [data, other], out=tmp_path / "two", expect=pin)
    assert two["checks"][0]["issue"] == "ambiguous_source"
    assert two["checks"][0]["candidates"] == ["s1", "s2"]
    rule = {
        "source": "s2",
        "key": "gene_id",
        "row": "A",
        "column": "log2FoldChange",
        "op": "between",
        "value": [0.8, 1.1],
    }
    changes = decide(pin, action("R0002", "accept", "Replication interval", rule=rule))
    result, pin2 = report_review.update(tmp_path / "two", out=tmp_path / "three", decisions=changes)
    assert result["checks"][1]["current"]["state"] == "supported"
    assert result["checks"][1]["decision_pin"] == pin
    assert report_review.verify(tmp_path / "three", expect=pin2) == result
    with pytest.raises(ValueError, match="original order"):
        report_review.update(tmp_path / "three", [data], out=tmp_path / "incomplete")
    assert not (tmp_path / "incomplete").exists()


def test_cli_gates_both_launchers_and_offline_demo(tmp_path, capsys, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("BIOMOUNT_MODE", "open")
    from biomount.__main__ import main as long_main

    assert main(["review", "--demo", "--fail-on", "change", "--json"]) == 0
    first = json.loads(capsys.readouterr().out)
    assert first["summary"]["preview"]["changed"] == 4 and first["summary"]["accepted"] == 0
    assert (
        long_main(
            ["review", "--update", "--expect", first["review_sha256"], "--confirm-all", "--json", "--fail-on", "change"]
        )
        == 1
    )
    checked = json.loads(capsys.readouterr().out)
    assert checked["summary"]["monitored"]["attention"] == 5
    args = ["--verify", "biomount-review-next", "--expect", checked["review_sha256"]]
    for gate in ["change", "attention", "incomplete"]:
        assert main(["report", "review", *args, "--fail-on", gate]) == 1
    assert long_main(["report", "review", *args]) == 0
    assert "Verified private report review" in capsys.readouterr().out
    assert main(["review", "--demo"]) == 2
    assert "fresh" in capsys.readouterr().err
    assert main(["review", "--update", "--confirm-all"]) == 2
    assert main(["review", "--update", "--expect", "0" * 64, "--confirm-all"]) == 2
    assert main(["review", "--verify", "biomount-review-next", "--expect", "f" * 64]) == 2
    assert "Traceback" not in capsys.readouterr().err
    assert not (tmp_path / ".biomount").exists()


def test_no_optional_dependencies_or_network(tmp_path):
    # Exercise the real installed module route without user site or any Python extras.
    cmd = [
        sys.executable,
        "-S",
        "-c",
        (
            "import socket, sys\n"
            "def reject(*args): raise AssertionError('unexpected network access')\n"
            "socket.socket.connect = socket.getaddrinfo = reject\n"
            "from biomount.__main__ import main\n"
            "sys.exit(main(['review', '--demo', '--json']))"
        ),
    ]
    env = dict(os.environ, PYTHONPATH=str(Path(__file__).resolve().parents[1]), PYTHONIOENCODING="utf-8")
    result = subprocess.run(cmd, cwd=tmp_path, env=env, capture_output=True, text=True, check=True, timeout=30)
    assert json.loads(result.stdout)["summary"]["checks"] == 8


def test_named_partial_refresh_preserves_unobserved_sources_and_original_pin(tmp_path, capsys):
    note = text(tmp_path / "draft.md", "gene:A padj < .05.\n\nAlleleID 44 is Pathogenic.")
    gene = text(tmp_path / "a.tsv", "gene_id\tpadj\nA\t0.02\n")
    labels = text(tmp_path / "labels.tsv", "AlleleID\tClinicalSignificance\n44\tPathogenic\n")
    root, after = tmp_path / "initial", tmp_path / "after"
    assert main(["review", str(note), str(gene), str(labels), "--json", "--out", str(root)]) == 0
    original = json.loads(capsys.readouterr().out)
    later = text(tmp_path / "later.tsv", "AlleleID\tClinicalSignificance\n44\tLikely pathogenic\n")
    # Change the original source path after sealing it. Only slot s2 may advance.
    gene.write_bytes(b"not a valid file")
    assert (
        main(
            [
                "review",
                "--update",
                str(root),
                "--replace",
                f"s2={later}",
                "--confirm-all",
                "--expect",
                original["review_sha256"],
                "--out",
                str(after),
                "--json",
                "--fail-on",
                "incomplete",
            ]
        )
        == 1
    )
    new = json.loads(capsys.readouterr().out)
    assert new["carried"] == ["s1"]
    first, second = new["checks"]
    assert first["baseline"] is None and first["current"]["value"] == 0.02
    assert first["event"] == "not_refreshed" and not first["changed"]
    assert second["event"] == "now_false" and second["changed"]
    assert new["summary"]["monitored"]["changed"] == 1
    assert new["sources"]["s1"] == original["sources"]["s1"]
    assert new["sources"]["s2"]["baseline"] == original["sources"]["s2"]["current"]
    assert report_review.verify(after, expect=new["review_sha256"])["carried"] == ["s1"]
    with pytest.raises(ValueError, match="known sources"):
        report_review.update(after, replacements={"s3": later}, out=tmp_path / "bad")
    with pytest.raises(ValueError, match="known sources"):
        report_review.update(after, [later], replacements={"s1": later}, out=tmp_path / "bad")
    replaced = text(tmp_path / "gene.tsv", "gene_id\tpadj\nA\t0.1\n")
    latest, _ = report_review.update(after, [replaced, later], out=tmp_path / "latest")
    assert not latest["carried"] and latest["checks"][0]["event"] == "now_false"
    assert latest["checks"][1]["event"] == "unchanged" and latest["checks"][1]["attention"]


def test_native_bindings_and_private_watch_bind_the_actual_report(tmp_path, capsys):
    from biomount import living_report

    data = text(tmp_path / "data.tsv", "gene_id\tpadj\nA\t0.02\n")
    view_pins = set()
    for i, caption in enumerate(["Study one", "Study two"]):
        note = text(tmp_path / "original.md", f"# {caption}\n\ngene:A padj < .05.")
        draft, root = tmp_path / f"draft-{i}", tmp_path / f"accepted-{i}"
        _, pin = report_review.create(note, [data], out=draft)
        result, _ = report_review.update(draft, out=root, expect=pin, confirm_all=True)
        bindings = json.loads((root / "bindings.json").read_bytes())
        assert bindings["statuses"] == {"R0001": "R0001"}
        view_pins.add(result["session_sha256"])
        lock = root / "biomount.lock"
        view = bm.open_session(lock, expect_lock=result["session_sha256"])
        name, _, obs = living_report._select(view, bindings["values"]["R0001"])
        assert name == "R0001" and obs["actual"] == 0.02
        assert obs["identity"]["_link"] == result["checks"][0]["link_sha256"]
        assert main(["watch", "--locked", str(lock), "--expect-lock", result["session_sha256"], "--radar"]) == 0
        output = capsys.readouterr().out
        assert json.loads(output)["redacted"] and caption not in output and "R0001" not in output
    assert len(view_pins) == 2


def test_custom_label_policy_survives_all_states_and_gaps(tmp_path):
    paper = text(tmp_path / "study.md", "The primary readout meets the study criteria.")
    data = tmp_path / "study.csv"

    def edition(label):
        return text(data, "id,decision\n" + ("X," + label + "\n" if label else ""))

    parent = tmp_path / "first"
    result, original = report_review.create(paper, [edition("yes")], out=parent)
    assert result["summary"]["unlinked"] == 1
    rule = {
        "source": "s1",
        "key": "id",
        "row": "X",
        "column": "decision",
        "op": "labels",
        "value": [["yes", "replicated"], ["no"], ["mixed"]],
    }
    approval = decide(original, action("R0001", "accept", "Study endpoint", rule=rule))
    pin = original
    events = [
        ("replicated", "unchanged", "supported", False),
        ("mixed", "conflicted", "conflicted", True),
        ("pending", "lost_evidence", "undetermined", True),
        ("new label", "unresolved", "undetermined", False),
        ("no", "now_falsified", "falsified", True),
        ("", "lost_coverage", "undetermined", False),
        ("yes", "gained_coverage", "supported", False),
    ]
    for i, (value, event, state, changed) in enumerate(events):
        dest = tmp_path / str(i)
        result, pin = report_review.update(
            parent, [edition(value)], out=dest, expect=pin, decisions=approval if i == 0 else None
        )
        (check,) = result["checks"]
        assert check["rule"] == rule and check["decision_pin"] == original and check["status"] == "accepted"
        assert check["event"] == event and check["current"]["state"] == state
        assert check["changed"] is changed
        assert result["summary"]["monitored"]["value_only"] == int(i in (0, 3))
        html = (dest / "review.html").read_text(encoding="utf-8")
        assert "Custom labels · see predicate" in html
        assert result == report_review.verify(dest, expect=pin)
        parent = dest
