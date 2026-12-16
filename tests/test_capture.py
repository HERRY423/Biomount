"""Offline claim drafting from archived records and strictly bounded VFS observations."""

import json
from pathlib import Path
import shutil
import tarfile

import pytest

import biomount as bm
from biomount import capture, claims, policy, snapshots
from biomount.brief_cli import main
from biomount.config import CONFIG
from biomount.local import rna
from biomount.projects import Project, json_bytes
from biomount.readset import ReadSet
from biomount.snapshots import Snapshot, digest

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
GENE = "gene/APP/record.json"
VARIANT = "variant/GRCh38/21-25891784-C-T/annotation.json"
STARS = "/clinvar_variants/rows/0/stars"
CHOSEN = dict(path=GENE, pointer=STARS, claim="review", predicate={"op": ">=", "value": 2})


@pytest.fixture
def snap(tmp_path):
    source = EXAMPLES / "hybrid-discovery"
    ident = (source / "baseline.id").read_text().strip()
    with tarfile.open(source / "baseline.tar.gz") as archive:
        for entry in archive:
            if entry.isfile():
                path = snapshots.safe_path(tmp_path, entry.name)
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(archive.extractfile(entry).read())
    return Snapshot(tmp_path / ident, ident)


def resource(snap, path, fh=1):
    data = snap.read(path)[1]
    return {"fh": fh, "scope": "vfs_bytes", "state": "byte_complete", "size": len(data),
            "ranges": [[0, len(data)]], "released": True, "uri_sha256": digest((snap.prefix + path).encode()),
            "sha256": digest(data)}


def log(*items):
    return {"format": capture.OBSERVED, "scope": "vfs_calls_only", "truncated": False, "dropped_tools": 0,
            "dropped_resources": 0, "resources": list(items), "tools": []}


def export(path, journal):
    data = json_bytes(journal)
    path.write_bytes(data)
    return {"observed": path, "expect_observed": digest(data)}


def test_cli_requires_anchored_selection_and_never_creates_a_receipt(tmp_path, snap, capsys):
    out, source = tmp_path / "draft.json", tmp_path / "paper.md"
    source.write_text("APP VCV000018088. PMID: 1671712")
    args = [str(source), "--snapshot", str(snap.root), "--expect", snap.id, "--out", str(out)]
    assert main(["claim", "draft", *args]) == 0
    assert capsys.readouterr().out.strip() == digest(out.read_bytes())
    scan = json.loads(out.read_bytes())
    pairs = {(m["selection"]["path"], m["selection"]["pointer"]) for m in scan["candidates"]}
    assert pairs == {(GENE, "/gene/symbol"), ("paper/1671712/record.json", "/papers/0/pmid"),
                     (GENE, "/clinvar_variants/rows/0/variation_id"), (VARIANT, "/clinvar_variants/rows/0/variation_id")}
    assert all("predicate" not in item and "claim" not in item for item in scan["candidates"])
    with pytest.raises(FileExistsError):
        capture.command(args)
    journal = export(tmp_path / "log", log(resource(snap, GENE)))
    output = tmp_path / "selection.json"
    args[-1] = str(output)
    args += ["--path", GENE, "--pointer", STARS, "--claim", "review", "--predicate", '{"op":">=","value":2}',
             "--observed", str(journal["observed"]), "--expect-observed", journal["expect_observed"]]
    assert capture.command(args) == 0
    result = json.loads(output.read_bytes())
    assert result["status"] == "draft" and not result["human_endorsed"] and not result["machine_grounded"]
    assert result["human_review_required"] and "citations" not in result
    candidate, = result["candidates"]
    assert candidate["selection"]["payload_sha256"] == digest(json_bytes(2))
    assert candidate["observed"]["handles"] == [1]
    assert candidate["observed"]["observations_sha256"] == journal["expect_observed"]
    assert candidate["v2_term"] == {"field": "clinvar.review_status", "variation_id": 18088,
                                    "record": GENE, "op": ">=", "value": 2}
    assert claims.parse(json_bytes({"format": claims.FORMAT, "claims": [
        {"id": "review", "all": [candidate["v2_term"]]}]}))
    with pytest.raises(ValueError):
        ReadSet(snap, output).verified()
    with pytest.raises(ValueError):
        capture.command([*args, "--expect", "f" * 64])


def test_notebook_scan_ignores_outputs_execution_and_wrong_revisions(snap, tmp_path):
    source = tmp_path / "note.ipynb"
    source.write_bytes(json_bytes({"nbformat": 4, "cells": [
        {"cell_type": "markdown", "source": ["APPX VCV000018088.42 or aaa-APP"]},
        {"cell_type": "code", "source": "raise RuntimeError()", "outputs": ["APP VCV000018088"]}]}))
    assert not capture.draft(snap, source=source)["candidates"]
    with pytest.raises(ValueError, match="identifier"):
        capture.draft(snap, source=source, **CHOSEN)
    source.write_bytes(json_bytes({"nbformat": 4, "cells": [
        {"cell_type": "markdown", "source": ["APP", " VCV000018088"]}]}))
    assert len(capture.draft(snap, source=source)["candidates"]) == 3
    assert capture.draft(snap, source=source, **CHOSEN)["candidates"]


@pytest.mark.parametrize("bad", [
    {"state": "observed_partial"}, {"scope": "open_only"}, {"size": 0}, {"size": True},
    {"ranges": [[0, 2], [1, 3]]}, {"ranges": [[False, 3]]}, {"ranges": []}, {"released": False},
    {"sha256": "0" * 64}, {"uri_sha256": "a" * 64}, {"fh": False}, {"fh": 1}, {"extra": "hidden"},
])
def test_reject_even_one_unrelated_inconsistent_handle(snap, tmp_path, bad):
    entry = resource(snap, VARIANT, 2)
    journal = log(resource(snap, GENE), {**entry, **bad})
    with pytest.raises(ValueError):
        capture.draft(snap, **CHOSEN, **export(tmp_path / "readset", journal))


def test_export_snapshot_and_predicate_guards(snap, tmp_path):
    path = tmp_path / "readset"
    first = resource(snap, GENE)
    for override in ({"format": "future"}, {"dropped_resources": 1}, {"truncated": True},
                     {"dropped_tools": True}, {"tools": [{}]}, {"scope": "client"}, {"resources": []}):
        with pytest.raises(ValueError):
            capture.draft(snap, **CHOSEN, **export(path, {**log(first), **override}))
    journal = export(path, log(first))
    path.write_bytes(json_bytes(log({**first, "fh": 44})))
    with pytest.raises(ValueError, match="export digest"):
        capture.draft(snap, **CHOSEN, **journal)
    for invalid in ({"observed": path}, {"claim": None}, {"pointer": ""}, {"pointer": "/bogus"},
                    {"predicate": None}, {"predicate": {"op": ">", "value": "2"}},
                    {"predicate": {"op": "==", "value": 5}}, {"predicate": {"op": "<", "value": True}}):
        with pytest.raises(ValueError):
            capture.draft(snap, **{**CHOSEN, **invalid})
    with pytest.raises(ValueError, match="duplicate"):
        capture._journal(b'{"scope":"a","scope":"b"}')
    with pytest.raises(ValueError, match="immutable"):
        capture._publish(snap.root / "bad.json", {})
    (snap.root / GENE).write_bytes(b"{}")
    with pytest.raises(ValueError, match="digest"):
        capture.draft(snap, **CHOSEN)


def test_scoped_session_and_rollback(snap, tmp_path):
    path, out = tmp_path / "readset", tmp_path / "session.json"
    export(path, log())
    with bm.session(observed=path, out=out) as run:
        end = export(path, log(resource(snap, GENE)))
        run.artifact(tmp_path / "secret-record").write_bytes(b"private bytes")
    assert run.receipt == json.loads(out.read_bytes())
    assert run.receipt["observations_sha256"] == end["expect_observed"]
    assert run.receipt["artifacts"] == [{"size": 13, "sha256": digest(b"private bytes")}]
    assert b"secret" not in out.read_bytes() and b"private" not in out.read_bytes()
    aborted = tmp_path / "aborted"
    with pytest.raises(ValueError, match="reset"):
        with bm.session(observed=path, out=aborted):
            export(path, log())
    assert not aborted.exists()
    with pytest.raises(RuntimeError):
        with bm.session(out=aborted):
            raise RuntimeError("abort")
    assert not aborted.exists()


def test_keyed_table_uses_file_observation_not_parent(tmp_path, monkeypatch):
    for name, value in {"data_dir": tmp_path / "data", "cache_dir": tmp_path / "cache",
                        "ledger_path": str(tmp_path / "ledger"), "l0_snapshot": None,
                        "hgnc_tsv": None, "clinvar_index": None}.items():
        monkeypatch.setattr(CONFIG, name, value)
    inputs = shutil.copytree(EXAMPLES / "rna", tmp_path / "inputs")
    with policy.mount("offline"):
        rna.install([inputs / "cells.json"], "fixture", "https://example.org/synthetic-rna")
        project = Project.parse({"format": "biomount.project.v1", "name": "demo", "assembly": "GRCh38",
                                 "transcriptomes": ["cells-demo"], "sample_derived": []})
        snap = Snapshot(snapshots.freeze(tmp_path / "store", project=project)["directory"])
        private = Project.parse({"format": "biomount.project.v1", "name": "demo", "assembly": "GRCh38",
                                 "transcriptomes": ["cells-demo"], "sample_derived": ["transcriptomes"]})
        protected = Snapshot(snapshots.freeze(tmp_path / "store", project=private)["directory"])
    table = "transcriptome/cells-demo/differential.tsv"
    key = {"cell_type": "Alpha", "feature_id": "f01"}
    opts = dict(path=table, row=key, column="q_value", claim="selected", predicate={"op": "<", "value": 0.05})
    export_path = tmp_path / "readset"
    parent = table.rpartition("/")[0] + "/record.json"
    with pytest.raises(ValueError, match="selected resource"):
        capture.draft(snap, **opts, **export(export_path, log(resource(snap, parent))))
    paper = tmp_path / "report.md"
    paper.write_text(table + " feature_id=f01 cell_type=Alpha")
    item, = capture.draft(snap, source=paper, **opts, **export(export_path, log(resource(snap, table))))["candidates"]
    assert item["selection"]["selector"]["row"] == key and item["selection"]["family_size"] == 12
    assert item["selection"]["table_sha256"] == snap.files[table]["sha256"]
    assert item["v2_term"]["engine"] == "permutation" and item["v2_term"]["field"] == "rna.differential.q"
    paper.write_text(table + " feature_id=f01 cell_type=Alpha column=q_value")
    scan, = capture.draft(snap, source=paper)["candidates"]
    assert scan == {"kind": "row_mention", "selection": item["selection"]}
    redacted = json_bytes(capture.draft(protected, source=paper, **opts))
    assert b"row_sha256" in redacted and b"v2_term" not in redacted
    for label in (b'"selected"', b'"Alpha"', b'"f01"', b"cells-demo"):
        assert label not in redacted
    paper.write_text(table + " feature_id=f02 cell_type=Alpha")
    with pytest.raises(ValueError, match="identifier"):
        capture.draft(snap, source=paper, **opts)
    with pytest.raises(ValueError):
        capture.draft(snap, **{**opts, "row": {"feature_id": "f01"}})


def test_nextflow_trace_records_cooccurrence_only(snap, tmp_path):
    trace, journal = tmp_path / "trace.txt", tmp_path / "readset"
    header = "task_id\thash\tname\tstatus\texit\tduration\n"
    first = "1\tab/001234\tsecret-task\tCOMPLETED\t0\t1s\n"
    cached = "2\tcd/005678\tother-task\tCACHED\t0\t2s\n"
    export(journal, log())
    with bm.session(trace=trace, observed=journal) as run:
        trace.write_text(header + first + cached)
        export(journal, log(resource(snap, GENE)))
    info = run.receipt["nextflow"]
    assert info["sha256"] == digest(trace.read_bytes()) and info["attribution"] == "unassigned"
    assert [t["status"] for t in info["tasks"]] == ["COMPLETED", "CACHED"]
    assert b"secret" not in json_bytes(run.receipt) and "citations" not in run.receipt
    for body in ("", first + first, first.replace("COMPLETED", "FAILED"), first.split("\t0")[0]):
        trace.write_text(header + body)
        with pytest.raises(ValueError):
            with bm.session(trace=trace):
                pass


def test_unedited_nfcore_retries_and_incomplete_tasks(upstream):
    source = upstream("nf-core-rnaseq-trace.txt")
    with bm.session(trace=source) as run:
        pass
    trace = run.receipt["nextflow"]
    assert trace["sha256"] == digest(source.read_bytes())
    assert len(trace["tasks"]) == 296
    assert trace["counts"] == {"FAILED": 5, "ABORTED": 1, "COMPLETED": 290}
    assert trace["same_name_after_failure"] == 4 and trace["attribution"] == "unassigned"
    assert b"NFCORE" not in json_bytes(run.receipt)


def test_sarek_csv_with_real_failure(upstream):
    source = upstream("wow-sarek-trace.csv")
    with bm.session(trace=source) as run:
        pass
    info = run.receipt["nextflow"]
    assert info["sha256"] == digest(source.read_bytes())
    assert info["counts"] == {"COMPLETED": 121, "FAILED": 1}
    assert len({row["task_sha256"] for row in info["tasks"]}) == 122
    assert info["attribution"] == "unassigned"
    assert b"NFCORE" not in json_bytes(info) and b"/input/data/" not in json_bytes(info)
    with pytest.raises(ValueError, match="observation window"):
        capture._journal(json_bytes(run.receipt))


def test_trace_header_pins_delimiter_for_all_rows(tmp_path):
    header = b"\xef\xbb\xbftask_id,hash,name,status,exit,attempt\r\n"
    row = b'1,ab/001234,"read, one",FAILED,137,1\r\n'
    path = tmp_path / "trace.txt"
    path.write_bytes(header + row + b'1,cd/001235,"read, one",COMPLETED,0,2\r\n')
    info = capture._trace(path)
    assert info["same_name_after_failure"] == 1 and info["sha256"] == digest(path.read_bytes())
    for data in (header, header.replace(b"hash,", b"hash\t") + row,
                 header.replace(b"attempt", b"name") + row, header + row + row,
                 header + row.replace(b",", b"\t"), header + row.replace(b'one"', b"one")):
        path.write_bytes(data)
        with pytest.raises(ValueError):
            capture._trace(path)


def test_trace_beyond_old_limit_and_explicit_attempts(tmp_path):
    path = tmp_path / "long.tsv"
    with path.open("w") as out:
        out.write("task_id\thash\tname\tstatus\texit\tattempt\n")
        for i in range(1, 5001):
            out.write(f"{i}\tab/{i:06x}\tlocal-{i}\tFAILED\t137\t1\n")
            out.write(f"{i}\tcd/{i:06x}\tlocal-{i}\tCOMPLETED\t0\t2\n")
    info = capture._trace(path)
    assert info["counts"] == {"FAILED": 5000, "COMPLETED": 5000}
    assert info["same_name_after_failure"] == 5000
    assert len({x["task_sha256"] for x in info["tasks"]}) == 10000


def test_mixed_pages_reused_tool_and_partial_are_uncited_hints(snap, tmp_path):
    journal = tmp_path / "log"
    window = tmp_path / "window"
    export(journal, log())
    with bm.session(observed=journal, out=window):
        current = {**resource(snap, GENE), "ranges": [[0, 4], [8, 10]], "state": "observed_partial"}
        paged = {"fh": 2, "scope": "paged_bytes", "size": 4194304, "projection_id": "c" * 64,
                 "ranges": [[4096, 8192]], "released": True, "state": "observed_partial"}
        opened = {**paged, "fh": 4, "scope": "open_only", "state": "open", "ranges": []}
        tool = {"fh": 3, "name_sha256": "e" * 64, "input_sha256": "a" * 64,
                "output_sha256": "d" * 64, "status": "json"}
        data = log(current, paged, opened)
        data["tools"] = [tool, tool]
        export(journal, data)
    assert len(json.loads(window.read_bytes())["tools"]) == 2
    draft = capture.draft(snap, observed=window, expect_observed=digest(window.read_bytes()), **CHOSEN)
    assert not draft["machine_grounded"] and "citations" not in draft
    info = draft["candidates"][0]["observed"]
    assert info["scope"] == "observed_partial" and not info["handles"] and info["partial_handles"] == [1]
    with pytest.raises(ValueError, match="observed bytes"):
        capture.draft(snap, **CHOSEN, **export(journal, log(paged)))
    for change in ({"ranges": [[0, 4], [4, 10]]}, {"ranges": [[1, 5000000]]},
                   {"state": "byte_complete"}, {"scope": "open_only"}):
        with pytest.raises(ValueError):
            capture._journal(json_bytes(log({**paged, **change})))


def test_explicit_reviewed_draft_reselected_for_strict_graph_report(snap, tmp_path):
    from biomount import report
    path = tmp_path / "draft.json"
    rules = tmp_path / "rules.json"
    doc = capture.draft(snap, **CHOSEN)
    path.write_bytes(json_bytes(doc))
    args = ["claim", "compile", "--input", str(path), "--baseline", str(snap.root), "--out", str(rules),
            "--expect-draft"]
    assert main([*args, "f" * 64]) == 2
    assert main([*args, digest(path.read_bytes())]) == 0
    compiler = report.ReportCompiler(rules, baseline=snap.root, current=snap.root)
    assert compiler.graph
    proof, files = compiler.render(compiler.table())
    assert proof["coverage"][0]["claim"] == CHOSEN["claim"]
    assert json.loads(files["baseline.reads.json"])["citations"][CHOSEN["claim"]]
    doc["candidates"][0]["v2_term"]["value"] = 100
    path.write_bytes(json_bytes(doc))
    with pytest.raises(ValueError, match="differs"):
        capture.compile_draft(path, snap.root, digest(path.read_bytes()))


def test_session_replays_pinned_ndjson_with_real_nextflow_retries(tmp_path, snap, upstream):
    expected = resource(snap, GENE)
    expected["uri_sha256"] = digest(("bio://" + GENE).encode())
    first = {**expected, "state": "open", "released": False, "ranges": []}
    tool = {"fh": 2, "name_sha256": "1" * 64, "input_sha256": "2" * 64,
            "output_sha256": "3" * 64, "status": "json"}
    lines = [dict(event="start", format=capture.OBSERVED, scope="vfs_calls_only"),
             dict(event="open", resource=first), dict(event="read", fh=1, offset=4, length=first["size"] - 4),
             dict(event="read", fh=1, offset=0, length=8), dict(event="release", fh=1),
             dict(event="tool", tool=tool), dict(event="tool", tool=tool)]

    def encode(items):
        return b"".join(json.dumps(dict(item, seq=i), separators=(",", ":")).encode() + b"\n"
                        for i, item in enumerate(items))

    path = tmp_path / "events.ndjson"
    path.write_bytes(encode(lines[:1]))
    # Byte-accurate gaps on one projection must survive a real workflow
    # handoff even when the VFS returns one byte from each of many pages.
    page = dict(fh=3, projection_id="c" * 64, scope="paged_bytes",
                state="open", size=128 * 65536, released=False, ranges=[])
    lines.append(dict(event="open", resource=page))
    lines.extend(dict(event="read", fh=3, offset=i * 65536, length=1) for i in reversed(range(128)))
    lines.append(dict(event="release", fh=3))
    partial = dict(page, state="observed_partial", ranges=[[i * 65536, i * 65536 + 1] for i in range(128)],
                   released=True)
    with bm.session(observed=path, trace=upstream("nf-core-rnaseq-trace.txt")) as run:
        path.write_bytes(encode(lines))
    assert run.receipt["resources"] == [expected, partial] and run.receipt["tools"] == [tool, tool]
    assert run.receipt["nextflow"]["same_name_after_failure"] == 4
    assert capture._journal(json_bytes(run.receipt))["resources"] == [expected, partial]
    for changes in ({"truncated": True}, {"dropped_resources": 2}, {"start_sha256": None}):
        with pytest.raises(ValueError, match="observation window"):
            capture._journal(json_bytes({**run.receipt, **changes}))
    raw = path.read_bytes()
    draft = capture.draft(snap, observed=path, expect_observed=digest(raw), **CHOSEN)
    assert draft["candidates"][0]["observed"]["handles"] == [1]
    for bad in (raw[:-1], raw.replace(b'"seq":2', b'"seq":4'), encode([*lines, lines[1]]),
                encode([*lines, lines[2]]), encode([*lines, dict(event="truncated")]),
                encode([*lines[:2], dict(event="read", fh=1, offset=0, length=2**64)])):
        with pytest.raises(ValueError):
            capture._journal(bad)


def test_fragment_budgets_count_only_disjoint_ranges_and_preserve_holes(monkeypatch):
    monkeypatch.setattr(capture, "BASE_RANGES", 2)
    monkeypatch.setattr(capture, "SHARED_RANGES", 2)
    monkeypatch.setattr(capture, "HANDLE_RANGES", 4)
    entries = [dict(event="start", format=capture.OBSERVED, scope="vfs_calls_only")]
    for fh in (1, 2):
        entries.append(dict(event="open", resource=dict(fh=fh, projection_id="b" * 64, scope="paged_bytes",
                                                       state="open", size=10, released=False, ranges=[])))

    def read(fh, offset, length=1):
        return dict(event="read", fh=fh, offset=offset, length=length)

    def replay(*more):
        raw = b"".join(json.dumps(dict(e, seq=i), separators=(",", ":")).encode() + b"\n"
                       for i, e in enumerate([*entries, *more]))
        return capture._journal(raw)["resources"]

    entries.extend(read(1, offset) for offset in (8, 4, 0, 2, 0))
    entries.extend([read(2, 0), read(2, 3)])
    assert replay()[0]["ranges"] == [[0, 1], [2, 3], [4, 5], [8, 9]]
    for fh in (1, 2):
        with pytest.raises(ValueError, match="coverage overflow"):
            replay(read(fh, 6))
    first, second = replay(read(1, 1, 7), read(2, 6), read(2, 3))
    assert first["ranges"] == [[0, 9]] and first["state"] == "observed_partial"
    assert second["ranges"] == [[0, 1], [3, 4], [6, 7]]
    assert replay(read(1, 1, 7), read(1, 9))[0]["state"] == "byte_complete"
    monkeypatch.setattr(capture, "SHARED_RANGES", 10)
    with pytest.raises(ValueError, match="coverage overflow"):
        replay(read(1, 6))
