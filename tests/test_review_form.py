"""The reviewer page only includes the input form's cases in its own order."""

import csv
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys

import pytest

from biomount import adjudication, execution
from biomount.projects import json_bytes

SCRIPT = Path(__file__).resolve().parents[1] / "examples/claim-review/form.py"
IDS = ["VCV000000001", "VCV000000002", "VCV000000003"]


@pytest.fixture
def panel(tmp_path):
    source = tmp_path / "source.tsv"
    cases = []
    with source.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["claim", "gene", "a_accession", "a_class", "a_review", "b_accession", "b_class", "b_review"])
        for i, key in enumerate(IDS, 1):
            gene = "DEMO" + str(i)
            a, b = (key + ".2", key + ".3") if i == 1 else (key + " [2021-02-20]", key + " [2026-05-01]")
            label = "Conflicting interpretations of pathogenicity"
            other = "Conflicting classifications of pathogenicity"
            review = "criteria provided, conflicting classifications"
            writer.writerow([key, gene, a, label, review, b, other if i != 3 else "", review if i != 3 else ""])
            term = {"record": f"gene/{gene}/record.json", "variation_id": i}
            rule = {"id": key, "all": [
                {**term, "field": "clinvar.classification", "op": "==", "value": "conflicting"},
                {**term, "field": "clinvar.review_status", "op": "<", "value": 2}]}
            observations = [{"baseline": {"actual": v, "receipt": "unneeded-input"},
                             "current": {"actual": v, "receipt": "test"} if i != 3 else None}
                            for v in ("conflicting", 1)]
            cases.append({"claim": rule, "observations": observations})
    spec = {"format": "biomount.claim.v2", "claims": [c["claim"] for c in cases]}
    data = {"format": adjudication.FORMAT, "cases": cases, "rules_sha256": execution.digest(spec),
            "snapshots": {"baseline": "b" * 64, "current": "c" * 64}}
    identifier = execution.digest(data)
    (tmp_path / "cases.json").write_bytes(json_bytes(dict(data, panel_id=identifier)))
    for slot, ids in [("first", IDS[::-1]), ("second", IDS), ("arbitrate", IDS[::2])]:
        (tmp_path / (slot + ".tsv")).write_bytes(adjudication._blank(identifier, ids))
    return tmp_path


def build(panel, slot="first", ok=True):
    target = panel / (slot + ".html")
    proc = subprocess.run([sys.executable, "-I", SCRIPT, "--panel", panel, "--form", panel / (slot + ".tsv"),
                           "--out", target], capture_output=True, text=True)
    if not ok:
        assert proc.returncode == 2, proc.stderr
        return
    assert proc.returncode == 0, proc.stderr
    assert sha256(target.read_bytes()).hexdigest() == json.loads(proc.stdout)["html_sha256"]
    html = target.read_text(encoding="utf-8")
    assert "unneeded-input" not in html and "default-src 'none'" in html
    return json.loads(re.search(r'<script id="data" type="application/json">(.*?)</script>', html)[1])


def test_blank_html_and_ordered_arbitration_subset(panel):
    page = build(panel)
    assert [r["id"] for r in page["rows"]] == IDS[::-1]
    assert page["rows"][0]["b"]["accession"] == IDS[2] + " [2026-05-01]"
    assert page["rows"][0]["b"]["classification"] == "" and page["rows"][0]["b"]["stars"] is None
    assert page["rows"][2]["a"]["accession"] == IDS[0] + ".2"
    assert not any(value in json.dumps(page) for value in ("decision", "reviewer", "status", "still_holds"))
    assert [r["id"] for r in build(panel, "second")["rows"]] == IDS
    assert [r["id"] for r in build(panel, "arbitrate")["rows"]] == IDS[::2]
    assert IDS[1] not in (panel / "arbitrate.html").read_text(encoding="utf-8")
    build(panel, ok=False)  # No overwriting an existing file.


@pytest.mark.parametrize("bad", ["other_panel", "filled", "duplicate", "missing", "case_digest", "accession"])
def test_reject_invalid_material(panel, bad):
    path = panel / "first.tsv"
    lines = path.read_bytes().splitlines(keepends=True)
    if bad == "other_panel":
        lines[1] = b"0" * 64 + lines[1][64:]
    elif bad == "filled":
        lines[1] = lines[1].replace(b"\t\t\n", b"\tExample\tnow_false\n")
    elif bad == "duplicate":
        lines[1] = lines[2]
    elif bad == "missing":
        lines.pop()
    elif bad == "case_digest":
        case = panel / "cases.json"
        case.write_bytes(case.read_bytes().replace(b"DEMO1", b"EDIT1"))
    elif bad == "accession":
        source = panel / "source.tsv"
        source.write_bytes(source.read_bytes().replace(b"2026-05-01", b"2026-02-29"))
    path.write_bytes(b"".join(lines))
    build(panel, ok=False)
    assert not (panel / "first.html").exists()


def test_raw_source_cannot_inject_markup(panel):
    source = panel / "source.tsv"
    text = b"</script><script>alert(42)</script>"
    source.write_bytes(source.read_bytes().replace(b"Conflicting interpretations of pathogenicity", text))
    assert build(panel)["rows"][0]["a"]["classification"] == text.decode()
    assert text not in (panel / "first.html").read_bytes()
