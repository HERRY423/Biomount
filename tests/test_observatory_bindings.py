"""Check watches against frozen claims and pinned manuscript references offline."""

from collections import Counter
import gzip
from hashlib import sha256
import json
import shutil

import pytest

from benchmarks.report_adversarial import hybrid
from biomount import brief_cli, claim_dsl, observatory, snapshots
from biomount.advisory_audit import _references
from biomount.projects import json_bytes
from examples.observatory.demo import inputs


def test_bibliography_uses_value_lines_without_directives_or_citation_keys(tmp_path, capsys):
    paper = tmp_path / "private.bib.gz"
    source = (b"@comment{\n @article{a, doi={10.1111/false}}\n}\n"
              b"@string{month =\n \"PMID:99999\"}\n@article{VCV000018088,\n"
              b" pmid = {\n  12345}, % PMID:8888\n doi =\n \"10.1111/1\",\n"
              b" title = {NM_000001.1}\n}")
    paper.write_bytes(gzip.compress(source))
    digest = sha256()
    assert list(_references(paper, False, digest)) == [
        (8, None, ["PMID:12345"]), (10, None, ["doi:10.1111/1"]), (11, None, ["NM_000001.1"])]
    assert digest.digest() == sha256(source).digest()
    cmd = ["claim", "lock", str(paper), "--bind", "article", "8", "PMID:12345", "figure",
           "--bind", "citation", "10", "doi:10.1111/1", "table", "--out", str(tmp_path / "lock")]
    assert brief_cli.main(cmd) == 0
    assert json.loads(capsys.readouterr().out)["bindings"] == 2
    paper.write_bytes(paper.read_bytes()[:-3])
    assert brief_cli.main(cmd[:-1] + [str(tmp_path / "bad")]) == 2
    assert not (tmp_path / "bad").exists() and "private" not in capsys.readouterr().err


def test_vep_preserves_real_allele_assignments_after_description_prefix(upstream, tmp_path):
    original = upstream("split-vep.2.vcf")
    local = tmp_path / "annotated.vcf"
    local.write_bytes(original.read_bytes().replace(b"Ensembl VEP.", b"Ensembl VEP: imported."))
    counts = Counter()
    rows = list(_references(local, True, sha256(), annotation_counts=counts))
    assert counts == {"CSQ": 18}
    assert rows == list(_references(original, True, sha256()))
    assert all("ENST00000438504" in refs for _, _, refs in rows)


@pytest.fixture
def history(tmp_path):
    """Synthetic notices and MANE links for exercising the archived APP snapshot only."""
    pytest.importorskip("pyarrow")
    inputs(tmp_path)
    a, b, c = [tmp_path / name for name in ("baseline", "current", "next")]
    for folder in (a, b):
        with (folder / "retractions.csv").open("a", encoding="ascii") as out:
            out.write("999,10.1000/fixture,1671712,Correction,2019-03-01\n")
        mane = folder / "mane.txt.gz"
        data = gzip.decompress(mane.read_bytes()).replace(b"ENST00000000001", b"ENST00000346798")
        mane.write_bytes(gzip.compress(data, mtime=0))
    shutil.copytree(b, c)
    first, second = tmp_path / "first", tmp_path / "second"
    old = observatory.build(a, b, "2026-12-01", first)["release_id"]
    new = observatory.build(b, c, "2026-12-08", second)["release_id"]
    return ["--observatory", str(second), "--allow-sample", "--expect", new,
            "--since", "2026-12", "--prior", str(first), old]


def test_history_tracks_exact_frozen_claims_as_review_only(history, tmp_path, capsys):
    root = hybrid(tmp_path)
    rules = tmp_path / "private.claim"
    rules.write_text("claim privateArticle: literature.retraction(pmid=1671712) == false.\n"
                     "claim privateReview: clinvar.review_stars(VCV000018088, gene=APP) >= 2.\n"
                     "claim privateTx: vep.hgvsc(ENST00000346798, "
                     'record=variant/GRCh38/21-25891784-C-T/annotation.json) == "text".\n')
    cmd = ["watch", "--snapshot", str(root), *history, "--rules", str(rules)]
    assert brief_cli.main(cmd + ["--fail-on", "review"]) == 1
    raw = capsys.readouterr().out
    assert not any(name in raw for name in ("private", "VCV000018088", "1671712", "ENST00000346798"))
    result = json.loads(raw)
    assert result["literature_notices"] == {"Correction": 1}
    assert result["summary"]["matches"] == result["summary"]["unchanged"] == 0
    assert result["summary"]["claims"] == 3 and not result["summary"]["unresolved_dependencies"]
    assert {row["observed"] for row in result["findings"]} == {"2026-12-01", "2026-12-08"}
    assert {v for row in result["findings"] for v in row["claims"].values()} == {"REVIEW"}
    compiled = tmp_path / "rules.json"
    compiled.write_bytes(json_bytes(claim_dsl.compile_rules(rules.read_text(), root)))
    assert brief_cli.main(cmd[:-1] + [str(compiled)]) == 0
    assert json.loads(capsys.readouterr().out) == result
    rules.write_text("claim privateClaim: invalid(privateName).")
    assert brief_cli.main(cmd) == 2
    assert "private" not in capsys.readouterr().err


def test_unknown_retraction_does_not_hide_a_notice_or_resolve_a_predicate(history, tmp_path, capsys):
    root = hybrid(tmp_path)
    path = "paper/1671712/record.json"
    data = json.loads((root / path).read_bytes())
    paper, = data["papers"]
    del paper["is_retracted"]
    paper["doi"] = "https://doi.org/10.1000/FIXTURE"
    raw = json_bytes(data)
    (root / path).write_bytes(raw)
    manifest = json.loads((root / "manifest.json").read_bytes())
    del manifest["snapshot_id"]
    manifest["files"][path].update(size=len(raw), sha256=snapshots.digest(raw))
    manifest["snapshot_id"] = snapshots.digest(json_bytes(manifest))
    (root / "manifest.json").write_bytes(json_bytes(manifest))
    root = root.rename(tmp_path / manifest["snapshot_id"])
    rules = tmp_path / "paper.claim"
    rules.write_text("claim privateArticle: literature.retraction(pmid=1671712) == false.")
    cmd = ["watch", str(root), *history, "--rules", str(rules), "--fail-on", "incomplete"]
    assert brief_cli.main(cmd) == 1
    result = json.loads(capsys.readouterr().out)
    assert result["literature_notices"] == {"Correction": 1}
    assert result["summary"]["claims"] == result["summary"]["unresolved_dependencies"] == 1
    lead, = [f for f in result["findings"] if f["claims"]]
    assert lead["field"] == "literature.retraction" and list(lead["claims"].values()) == ["REVIEW"]


def test_rule_file_never_silently_ignored(tmp_path):
    for args in (["--demo"], ["--name", "other"], ["--all"], ["paper.bib"], ["calls.vcf"]):
        with pytest.raises(SystemExit):
            brief_cli.main(["watch", *args, "--rules", str(tmp_path / "rules.json")])


def test_locked_vcv_history_starts_after_the_cited_revision(tmp_path, capsys):
    pytest.importorskip("pyarrow")
    inputs(tmp_path)
    a, b, c = [tmp_path / name for name in ("baseline", "current", "next")]
    shutil.copytree(b, c)
    # Exercise two transitions on the same public record with a synthetic intermediate revision.
    middle = b / "clinvar.xml.gz"
    middle.write_bytes(gzip.compress(gzip.decompress(middle.read_bytes()).replace(b'Version="62"', b'Version="61"', 1)))
    first, second = tmp_path / "first", tmp_path / "second"
    old = observatory.build(a, b, "2026-12-01", first)["release_id"]
    new = observatory.build(b, c, "2026-12-08", second)["release_id"]
    paper, lock = tmp_path / "paper.md", tmp_path / "lock"
    paper.write_text("VCV000018088.61 VCV000018088.62\nVCV000018088.2")
    assert brief_cli.main(["claim", "lock", str(paper), "--out", str(lock),
                           "--bind", "previous", "1", "VCV000018088.61", "table",
                           "--bind", "latest", "1", "VCV000018088.62", "plot"]) == 0
    pin = json.loads(capsys.readouterr().out)["lock_id"]
    private = tmp_path / "review"
    assert brief_cli.main(["watch", str(paper), "--claims", str(lock), "--expect-lock", pin,
                           "--observatory", str(second), "--allow-sample", "--expect", new,
                           "--since", "2026-12", "--prior", str(first), old,
                           "--show-local-labels", "--out", str(private)]) == 0
    assert "previous" not in capsys.readouterr().out
    audit = json.loads((private / "audit.json").read_bytes())
    assert audit["summary"]["already_current"] == 1 and audit["summary"]["review"] == 3
    linked, = [f for f in audit["findings"] if f["record"] == "line-1"]
    assert linked["observed"] == "2026-12-08" and linked["claims"] == {"previous": "REVIEW"}
    assert linked["outputs"] == ["table"] and audit["summary"]["unchanged"] == 0


def test_same_revision_discontinuity_and_withdrawal_still_require_review():
    from biomount.advisory_audit import _after_revision

    def candidate(n, old, new):
        return ({"observed": n, "before": old, "after": new,
                 "versions": {"from": {"release": old}, "to": {"release": new}}}, n)

    entry = candidate(1, "A", "B")
    edits = [candidate(2, "B", "B"), candidate(3, "B", None)]
    assert _after_revision([entry, *edits], "B") == edits
    for chain in ([entry, candidate(2, "C", "D")], [entry, *edits, candidate(4, None, "B")]):
        assert _after_revision(chain, "B") == chain


def test_offline_project_uses_requested_ids_despite_local_misses(history, tmp_path, monkeypatch, capsys):
    from biomount import fetch

    for attr in ("data_dir", "cache_dir"):
        monkeypatch.setattr(observatory.CONFIG, attr, tmp_path / attr)
    monkeypatch.setattr(fetch, "_http", lambda *_: pytest.fail("unexpected network request"))
    project = tmp_path / "private.json"
    spec = {"name": "private", "format": "biomount.project.v1", "assembly": "GRCh38",
            "papers": ["1671712"], "variants": ["21-25891784-C-T"]}
    project.write_bytes(json_bytes(spec))
    rules = tmp_path / "local.claim"
    rules.write_text("claim paper: literature.retraction(pmid=1671712) == false.\n"
                     "claim variant: clinvar.review_stars(VCV000018088, "
                     "record=variant/GRCh38/21-25891784-C-T/annotation.json) >= 2.")
    cmd = ["watch", "--project", str(project), *history, "--rules", str(rules), "--fail-on", "incomplete"]
    assert brief_cli.main(cmd) == 1
    raw = capsys.readouterr().out
    assert not any(k in raw for k in ("private", "1671712", "25891784", "VCV000018088"))
    result = json.loads(raw)
    assert result["summary"]["claims"] == result["summary"]["review"] == 2
    assert result["summary"]["unassessed_records"] == result["summary"]["unresolved_dependencies"] == 2
    assert result["summary"]["matches"] == result["summary"]["unchanged"] == 0
    assert result["normalization"]["literal_links"] == 1
    assert result["literature_notices"] == {"Correction": 1}
    assert {row["reason"] for row in result["findings"]} == {"identifier_only", "coordinate_lead"}
    project.write_bytes(json_bytes(dict(spec, variants=["21-25891784-T-C"])))
    assert brief_cli.main(cmd) == 2
    err = capsys.readouterr().err
    assert "assembly_mismatch_suspected" in err and "25891784" not in err
