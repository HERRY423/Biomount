"""Exact line/identifier bindings. A review lead never establishes claim truth."""

import json

import pytest

from biomount import brief_cli, execution
from test_watch import installed, isolated


def test_lock_drives_watch_locally_and_rejects_drift(tmp_path, installed, capsys):
    feed, _ = installed
    file = tmp_path / "manuscript.md"
    file.write_text("private study\nVCV000000002 and PMID:123\nVCV000000002\n")
    lock, out = tmp_path / "claims.lock", tmp_path / "audit"
    create = ["claim", "lock", str(file), "--out", str(lock), "--bind", "private-claim", "2",
              "VCV000000002", "private-figure", "--bind", "other", "2", "PMID:123", "fig2"]
    assert brief_cli.main(create) == 0
    pin = json.loads(capsys.readouterr().out)["lock_id"]
    assert pin == execution.digest(json.loads(lock.read_bytes()))
    args = ["watch", str(file), "--claims", str(lock), "--expect", feed, "--expect-lock", pin]
    assert brief_cli.main([*args, "--fail-on", "review", "--text"]) == 1
    assert "1 claims | 1 outputs" in capsys.readouterr().out
    assert brief_cli.main([*args, "--out", str(out), "--show-local-labels"]) == 0
    assert "private" not in capsys.readouterr().out
    result = json.loads((out / "audit.json").read_bytes())
    assert result["dependencies_sha256"] == pin
    linked = [f for f in result["findings"] if f["claims"]]
    assert linked and all(f["record"] == "line-2" and f["claims"] == {"private-claim": "REVIEW"}
                          and f["outputs"] == ["private-figure"] for f in linked)
    assert any(f["record"] == "line-3" and not f["claims"] for f in result["findings"])
    assert brief_cli.main(args) == 0
    assert "private" not in capsys.readouterr().out
    assert brief_cli.main([*args[:-1], "0"*64]) == 2
    file.write_text(file.read_text().replace("private study", "revision"))
    assert brief_cli.main([*args, "--out", str(tmp_path / "refused")]) == 2
    assert not (tmp_path / "refused").exists()
    assert brief_cli.main([*create, "--bind", "bad", "3", "PMID:123", "f"]) == 2


def test_lock_never_falls_back_to_plain_demo_or_vcf(tmp_path):
    for suffix in (["--demo"], ["example.vcf"]):
        with pytest.raises(SystemExit):
            brief_cli.main(["watch", *suffix, "--claims", str(tmp_path / "lock")])


def test_verified_bibliography_lock_tracks_doi_transcripts_and_explicit_pmid(tmp_path, capsys):
    import gzip
    from hashlib import sha256
    from biomount import observatory as obs
    from biomount.advisory_audit import _references
    from examples.observatory.demo import inputs

    pytest.importorskip("pyarrow")
    inputs(tmp_path)
    bundle = tmp_path / "candidate"
    pin = obs.build(tmp_path / "baseline", tmp_path / "current", "2026-12-01", bundle)["release_id"]
    paper = tmp_path / "private.bib.gz"
    source = (b"@article{2026,\n doi={10.0000/DEMO1002},\n  title={NM_000001.1 and ENST00000000001.1},\n"
              b' pmid = "1234", year = 1998,\n}\n% doi:10.0000/demo1001\n@article{second, doi={10.1111/1}}')
    paper.write_bytes(gzip.compress(source))
    checksum = sha256()
    assert list(_references(paper, False, checksum)) == [
        (2, None, ["doi:10.0000/demo1002"]), (3, None, ["ENST00000000001.1", "NM_000001.1"]),
        (4, None, ["PMID:1234"]), (7, None, ["doi:10.1111/1"])]
    assert checksum.digest() == sha256(source).digest()
    lock = tmp_path / "manuscript.lock"
    create = ["claim", "lock", str(paper), "--out", str(lock),
              "--bind", "citation", "2", "DOI:10.0000/DEMO1002", "figure",
              "--bind", "refseq", "3", "NM_000001.1", "table",
              "--bind", "ensembl", "3", "ENST00000000001.1", "appendix",
              "--bind", "article", "4", "PMID:1234", "text"]
    assert brief_cli.main(create) == 0
    digest = json.loads(capsys.readouterr().out)["lock_id"]
    assert json.loads(lock.read_bytes())["bindings"][0]["reference"] == "doi:10.0000/demo1002"
    args = ["watch", str(paper), "--claims", str(lock), "--expect-lock", digest,
            "--observatory", str(bundle), "--allow-sample", "--expect", pin]
    assert brief_cli.main([*args, "--fail-on", "review"]) == 1
    raw = capsys.readouterr().out
    assert all(token not in raw for token in ("demo1002", "ENST", "NM_000001", "private", "citation", "appendix"))
    result = json.loads(raw)
    assert result["dependencies_sha256"] == digest
    assert result["summary"]["claims"] == result["summary"]["outputs"] == 3
    assert result["summary"]["review"] == 2 and result["summary"]["matches"] == 0
    paper.write_bytes(gzip.compress(source.replace(b"1998", b"1999")))
    assert brief_cli.main(args) == 2
    assert "differs from lock" in capsys.readouterr().err


def test_markdown_lock_canonicalizes_doi_without_guessing_a_transcript_version(tmp_path, upstream, capsys):
    from biomount.advisory_audit import _citations

    paper = upstream("PMC4985612.1.txt")
    doi = "doi:10.1056/nejmsr1501341"
    line = next(i for i, text in enumerate(paper.read_text(encoding="utf-8").split("\n"), 1) if doi in _citations(text))
    out = tmp_path / "lock"
    assert brief_cli.main(["claim", "lock", str(paper), "--bind", "source", str(line), doi.upper(), "figure",
                           "--out", str(out)]) == 0
    assert json.loads(out.read_bytes())["bindings"][0]["reference"] == doi
    capsys.readouterr()
    other = tmp_path / "draft.md"
    other.write_text("NM_000001.1 ENST00000000001.1 doi:10.0000/demo1002")
    for bad in ("NM_000001", "ENST00000000001.2", "doi:10.0000/demo", "doi:10.0000/demo1002."):
        assert brief_cli.main(["claim", "lock", str(other), "--bind", "gene", "1", bad, "table",
                               "--out", str(tmp_path / "bad")]) == 2
        assert not (tmp_path / "bad").exists()
