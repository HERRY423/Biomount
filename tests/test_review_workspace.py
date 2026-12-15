"""Read a sealed workspace as a researcher, with and without the Biomount client."""

import csv
import json
import os
from pathlib import Path
import shutil

import pytest

from benchmarks import recheck_vcv
from biomount import server, workflow, workspace
from biomount.__main__ import main
from biomount.discovery import at
from biomount.projects import json_bytes
from biomount.snapshots import digest


@pytest.fixture(scope="module")
def public(tmp_path_factory):
    path = tmp_path_factory.mktemp("public-review")
    pairs = Path(recheck_vcv.__file__).parent / "results/recheck-vcv-pairs.json"
    validation = recheck_vcv.validate(pairs, path)
    assert not validation["discrepancies"]
    output = path / "view"
    ident = workspace.build(path / "frozen" / validation["baseline"],
                            path / "drift/snapshots" / validation["current"], output)
    return workspace.Workspace(output, ident)


def table(view, name):
    return list(csv.DictReader(view.read("review/" + name + ".tsv")[1].decode().splitlines(), delimiter="\t"))


def test_public_changes_context_and_both_references(public):
    report = public.verify(replay=True)
    assert public.manifest["format"] == "biomount.workspace.v2"
    assert public.entrypoint == "review/README.md"
    home = public.read(public.entrypoint)[1].decode()
    assert "17 review tasks" in home and "18 material changes" in home and "81 incomparable items" in home
    assert "vcv-selection-a-" in home and "vcv-selection-b-" in home
    queue = table(public, "queue")
    assert len(queue) == 18 and len({r["task"] for r in queue}) == 17
    assert {r["entity"] for r in queue[:3]} == {"HBB", "MSH2", "APOB"}
    assert {r["status"] for r in queue[:3]} == {"CONTRADICTED"}
    assert {int(r["item"]) for r in queue} == {i for i, item in enumerate(report["items"]) if item["material"]}
    for row in queue:
        item = report["items"][int(row["item"])]
        assert row["evidence"] == item["evidence"] and row["contains_sample_data"] == "false"
        assert row["detail"] in public.views
        for side, column in (("baseline", "before"), ("current", "after")):
            name = row[side + "_record"]
            pointer = row[side + "_pointer"]
            assert row[side + "_scope"] == "field"
            assert row[side + "_snapshot"] == public.snapshots[side].id
            raw = public.read("snapshots/" + side + "/" + name)[1]
            assert digest(raw) == row[side + "_sha256"] == item[side + "_ref"]["sha256"]
            value = json.loads(raw)
            assert str(at(value, pointer)) == row[column]
            path, _, field = pointer.rpartition("/")
            assert at(value, path)["variation_id"] == int(row["variation_id"])
            assert field == {"clinvar.classification": "clnsig_class", "clinvar.review_status": "stars"}[row["evidence"]]
    index = table(public, "by-entity/index")
    assert len(index) == 40
    hbb, = [r for r in index if r["stable_id"] == "HGNC:4827"]
    assert hbb["queued"] == "2"
    page = public.read(hbb["detail"])[1].decode()
    assert "15333" in page and "Pathogenic" in page and "Conflicting classifications" in page
    assert page.count("gene/HBB/record.json") >= 2
    coverage = table(public, "coverage")
    assert len(coverage) == 81 and all(r["coverage"] == "missing_both" for r in coverage)
    assert not table(public, "affected-claims")


def test_workspace_item_selection_and_citation(public, tmp_path, capsys):
    change, = [r for r in table(public, "queue") if r["variation_id"] == "598618"]
    ident = change["item"]
    receipt = tmp_path / "private" / "reads.json"
    common = ["--workspace", str(public.root), "--expect", public.id, "--side", "baseline", "--read-set", str(receipt)]
    select = [*common, "--item", ident]
    assert main(["evidence", "cite", *select, "--claim", "stars"]) != 0
    assert main(["evidence", "read", *select]) == 0
    assert json.loads(capsys.readouterr().out) == 1
    assert main(["evidence", "cite", *select, "--claim", "stars"]) == 0
    assert main(["evidence", "verify-reads", *common]) == 0
    assert capsys.readouterr().out.strip() == digest(receipt.read_bytes())
    if os.name == "posix":
        assert not receipt.stat().st_mode & 0o077
    spec = {"format": workflow.DEPENDENCIES, "steps": [
        {"id": "stars", "depends": [{"claim": "stars", "field": "clinvar.review_status"}]}]}
    plan = workflow.plan(public, spec, receipt)
    observation, = workflow.extract(public, plan, "stars")["observations"]
    assert observation["item"] == int(ident) and observation["value"] == 2
    assert observation["pointer"] == change["current_pointer"]
    other = common.copy()
    other[other.index("baseline")] = "current"
    assert main(["evidence", "verify-reads", *other]) != 0
    other[-1] = str(tmp_path / "other.json")
    assert main(["evidence", "read", *other, "--item", ident]) == 0
    assert json.loads(capsys.readouterr().out) == 2


def test_invalid_selections_never_create_receipts(public, tmp_path):
    receipt = tmp_path / "unwritten.json"
    args = ["evidence", "read", "--workspace", str(public.root), "--read-set", str(receipt)]
    gap = table(public, "coverage")[0]["item"]
    for options in (["--item", "0"], ["--side", "baseline"], ["--side", "current", "--item", "-1"],
                    ["--side", "baseline", "--item", "99999"], ["--side", "baseline", "--item", gap],
                    ["--side", "current", "--item", "167", "--pointer", "/gene"],
                    ["--side", "current", "--item", "167", "--expect", "0"*64]):
        assert main([*args, *options]) != 0
    assert not receipt.exists()
    forbidden = public.root / "review" / "receipts.json"
    assert main(["evidence", "read", "--workspace", str(public.root), "--read-set", str(forbidden),
                 "--side", "current", "--item", "167"]) != 0
    assert not forbidden.exists()


def test_mcp_discovery_is_complete_read_only_and_bound_to_workspace(public):
    def call(method, **params):
        return server.handle(method, params, [None], snapshot=public)
    assert public.prefix + public.entrypoint in call("initialize")["instructions"]
    assert call("tools/list") == {"tools": []}
    page = call("resources/list")
    assert "nextCursor" in page
    entries = page["resources"].copy()
    assert public.entrypoint in {r["name"] for r in entries}
    while "nextCursor" in page:
        page = call("resources/list", cursor=page["nextCursor"])
        entries.extend(page["resources"])
    assert entries == public.list_resources()
    assert len(entries) == len({e["uri"] for e in entries})
    for entry in entries:
        if entry["name"].startswith("review/"):
            payload = call("resources/read", uri=entry["uri"])
            assert payload["ttlMs"] > 0
            content, = payload["contents"]
            assert content["text"].encode() == public.read(entry["name"])[1]
            assert len(content["text"].encode()) == entry["size"]
    for cursor in ("0"*64 + "/256", public.id + "/17", public.id + "/512"):
        with pytest.raises(server.RpcError):
            call("resources/list", cursor=cursor)


def reseal(root, manifest):
    manifest.pop("workspace_id", None)
    (root / "workspace.json").write_bytes(json_bytes({**manifest, "workspace_id": digest(json_bytes(manifest))}))


def test_previous_workspace_format_remains_readable(public, tmp_path):
    root = tmp_path / "legacy"
    shutil.copytree(public.root, root)
    shutil.rmtree(root / "review")
    meta = json.loads((root / "workspace.json").read_bytes())
    meta["format"] = "biomount.workspace.v1"
    meta["files"] = {p: v for p, v in meta["files"].items() if p.startswith("diff/")}
    reseal(root, meta)
    view = workspace.Workspace(root)
    assert view.entrypoint == "workspace.json" and view.verify(replay=True)["summary"]["material"] == 18
    assert not any(p.startswith("review/") for p in view.resources)


@pytest.mark.parametrize("edit", ["value", "missing-page", "extra-page", "unsafe-path"])
def test_review_manifest_and_replay_reject_changes(public, tmp_path, edit):
    root = tmp_path / "edited"
    shutil.copytree(public.root, root)
    files = (meta := json.loads((root / "workspace.json").read_bytes()))["files"]
    page = table(public, "queue")[0]["detail"]
    if edit == "value":
        path = "review/queue.tsv"
        data = (root / path).read_bytes().replace(b"\tVUS\tconflicting\t", b"\tVUS\tP\t", 1)
        (root / path).write_bytes(data)
        with pytest.raises(ValueError, match="digest"):
            workspace.Workspace(root).read(path)
        files[path].update(size=len(data), sha256=digest(data))
    elif edit == "missing-page":
        del files[page]
        (root / page).unlink()
    elif edit == "extra-page":
        extra = "review/by-entity/gene-FAKE.md"
        files[extra] = files[page]
        shutil.copyfile(root / page, root / extra)
    else:
        files["review/by-entity/../unsafe.md"] = files[page]
    reseal(root, meta)
    with pytest.raises(ValueError):
        workspace.Workspace(root, public.id)
    with pytest.raises(ValueError):
        workspace.Workspace(root).verify(replay=True)


def test_replay_respects_sealed_display_language(public, tmp_path, monkeypatch):
    monkeypatch.setenv("BIOMOUNT_LANG", "zh")
    public.verify(replay=True)
    dest = tmp_path / "chinese"
    zh = workspace.Workspace(dest, workspace.build(public.snapshots["baseline"].root,
                                                  public.snapshots["current"].root, dest))
    assert "17 个复核任务" in zh.read(zh.entrypoint)[1].decode()
    assert zh.read("diff/drift.json") == public.read("diff/drift.json")
    assert zh.id != public.id
    monkeypatch.delenv("BIOMOUNT_LANG")
    zh.verify(replay=True)
    public.verify(replay=True)
