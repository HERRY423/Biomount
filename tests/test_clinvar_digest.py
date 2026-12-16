"""Keep the offline digest tied to the specific evidence its prose describes."""

from pathlib import Path
from runpy import run_path
import shutil

import pytest

from biomount import watch

EXAMPLE = Path(__file__).resolve().parents[1] / "examples/clinvar-digest"
digest = run_path(str(EXAMPLE / "build.py"))


def test_changed_panel_cannot_be_signed(tmp_path, monkeypatch):
    history = digest["history"]
    monkeypatch.setattr(history, "read", lambda path: {"month": "2026-10", "selected": []})
    with pytest.raises(ValueError, match="2026-10"):
        digest["panel"](tmp_path, tmp_path)
    assert not list(tmp_path.iterdir())


def test_digest_checks_coverage_and_deduplicates_across_full_texts(tmp_path, monkeypatch):
    def replay(path, **options):
        assert options["expect"] == digest["SAMPLE"] and options["allow_sample"]
        audit = {"observatory": {"scope": "sample", "current_events": True}, "findings": [], "summary": {}}
        if path.suffix == ".txt":
            audit["summary"]["uncovered"] = {"PMC4796320.1": 38, "PMC4985612.1": 33}[path.stem]
        elif path.name == digest["COHORT"]:
            assert options["assembly"] == "GRCh37"
            audit["summary"]["unassessed_records"] = 201
            audit["normalization"] = {"records": 201, "failures": {"uncovered_requires_fasta": 201}}
        else:
            assert path.read_bytes() == digest["CONTROL"] and options["assembly"] == "GRCh38"
            audit["summary"]["review"] = 1
            audit["findings"] = [{"clinvar_changes": ["version_only"], "before": {"vcv": "VCV000018088.62"},
                                  "after": {"vcv": "VCV000018088.63"}}]
        return audit

    scan = digest["scan"]
    monkeypatch.setitem(scan.__globals__, "watch", replay)
    audits, counts = scan(tmp_path, tmp_path)
    assert counts["distinct"] == 68
    assert counts["PMC4796320"] == "38 mentions · 37 distinct identifiers"
    assert counts["PMC4985612"] == "33 mentions · 32 distinct identifiers"
    template = (EXAMPLE / "issue.html.in").read_text(encoding="utf-8")
    page = template.format(**counts, changes="", sources="", missing="", sample=digest["SAMPLE"])
    assert all(f'href="{key}.html"' in page for key in audits)
    assert "201 of 201 GRCh37 indels unassessed" in page
    audits["1000G"]["summary"]["unassessed_records"] = 0
    monkeypatch.setitem(scan.__globals__, "watch", lambda *a, **kw: audits["1000G"])
    with pytest.raises(ValueError, match="1000G"):
        scan(tmp_path, tmp_path)


@pytest.mark.skipif(not shutil.which("ssh-keygen"), reason="OpenSSH unavailable")
def test_only_original_audit_gets_a_practice_signature(tmp_path):
    out = tmp_path / "proof"
    out.mkdir()
    (out / "index.html").write_bytes(b"preview")
    audit = watch(demo=True)
    digest["sign"](out, tmp_path, {"control": audit})
    assert b"Verify practice signature" in (out / "control.html").read_bytes()
    assert b"index.html" in (out / "SHA256SUMS").read_bytes()
    assert (out / "SHA256SUMS.sig").is_file()
    invalid = tmp_path / "invalid"
    invalid.mkdir()
    audit["summary"]["review"] += 1
    with pytest.raises(ValueError, match="watch result"):
        digest["sign"](out, invalid, {"control": audit})
