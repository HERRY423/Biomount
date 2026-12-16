"""End-to-end activation, recovery, direct/indirect evidence, rollback and tamper tests."""

import csv
import json
import os
from pathlib import Path
import shutil

import pytest

from biomount import impact, local, policy, snapshots, workflow, workspace
from biomount.__main__ import main
from biomount.config import CONFIG
from biomount.local import rna, updates
from biomount.projects import Project
from biomount.readset import ReadSet
from biomount.resources import ResourceNotFound

URL = "https://example.org/synthetic-rna"
SOURCE = Path(__file__).resolve().parents[1] / "examples/rna"
RECORD = "transcriptome/cells-demo/record.json"


@pytest.fixture
def root(tmp_path, monkeypatch):
    for attr in ("l0_snapshot", "hgnc_tsv", "clinvar_index"):
        monkeypatch.setattr(CONFIG, attr, None)
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    monkeypatch.setattr(CONFIG, "cache_dir", tmp_path / "cache")
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "ledger"))
    root = shutil.copytree(SOURCE, tmp_path / "input")
    with policy.mount("offline"):
        yield root
    ledger = tmp_path / "ledger"
    if ledger.exists():
        # A partial gene dossier can request absent optional projections.
        assert all(json.loads(line)["decision"] == "deny" for line in ledger.read_text().splitlines())


def install(root, tag="one", cells="cells"):
    return rna.install([root / "bulk.json", root / (cells + ".json")], tag, URL)


def register(root, **kwargs):
    return impact.register("test", project=root / "project.json", dependencies=root / "dependencies.json", **kwargs)


def events(replay=True, **options):
    return impact.process("test", replay=replay, **options)["events"]


def table(dest, name):
    return list(csv.DictReader((Path(dest) / name).read_text().splitlines(), delimiter="\t"))


def test_activation_catchup_replay_rollback_and_exact_state(root, capsys):
    install(root)
    start = updates.history()[0]
    register(root)
    install(root, "two", "cells-current")
    install(root, "two", "cells-current")
    file = root / "genes.tsv"
    file.write_text("symbol\tname\thgnc_id\tentrez_id\tensembl_gene_id\tprev_symbol\tuniprot_ids\n"
                    "HBB\tHemoglobin beta\tHGNC:4827\t3043\tENSG00000244734\tOLDHB\tP68871\n")
    local._install("hgnc", "one", file, URL, None, False)
    install(root)
    assert impact.process("test")["pending"] == 3
    with pytest.raises(ValueError, match="unprocessed"):
        events()
    status = impact.process("test", sync=True)
    before, other, rollback = events(expect=status["head"])
    assert [r["dataset"] for r in status["events"]] == ["rna-studies", "hgnc", "rna-studies"]
    assert before["actions"] == other["actions"] == {"reuse": 4, "rerun": 2}
    assert other["event_material"] == 0
    assert rollback["actions"] == {"reuse": 6}
    assert any(r["transition"] == "restored" for r in table(rollback["directory"], "steps.tsv"))
    assert all(r["transition"] == "unchanged" for r in table(other["directory"], "steps.tsv"))
    view = workspace.open_view(before["directory"])
    assert "hgnc" not in view.inner.snapshots["current"].manifest["release_lock"]["datasets"]
    assert view.read_uri(view.prefix + "steps.tsv")[1] == (Path(before["directory"]) / "steps.tsv").read_bytes()
    assert view.read("workspace/review/README.md")[1] and view.resource_page(None)["resources"]
    with pytest.raises(ResourceNotFound):
        view.read("../registration.json")
    assert main(["data", "use", "rna-studies", "two"]) == 0
    latest = json.loads(capsys.readouterr().out)["impact"][0]["latest"]
    assert latest["sequence"] == 5 and latest["actions"]["rerun"] == 2
    assert impact.process("test", sync=True)["head"] == latest["impact_id"]
    late = impact.register("late", project=root / "project.json", since=start["event_id"])
    assert len(late["events"]) == 4 and late["events"][0]["current_snapshot"] == before["current_snapshot"]
    with pytest.raises(ValueError, match="head"):
        impact.process("test", expect=status["head"])


def test_external_outputs_readset_and_damaged_parent(root):
    install(root)
    snap = snapshots.Snapshot(snapshots.freeze(root.parent / "store", project=Project.load(root / "project.json"))["directory"])
    reads = ReadSet(snap, root / "reads.json")
    pointer = "/gene_sets/members_sha256"
    reads.deliver(RECORD, len, pointer=pointer)
    reads.cite(RECORD, pointer, "module-one")
    dep = {"format": workflow.DEPENDENCIES, "steps": [
        {"id": "compute", "depends": [{"claim": "module-one", "field": "rna.gene_sets"}], "outputs": ["result.tsv"]},
        {"id": "report", "after": ["compute"], "claims": ["figure-claim"], "outputs": ["figure.svg"]}]}
    path = root / "graph.json"
    path.write_text(json.dumps(dep))
    (root / "result.tsv").write_text("original")
    (root / "figure.svg").write_text("image")
    impact.register("test", snapshot=snap.root, dependencies=path, read_set=reads.path, artifacts_root=root)
    install(root, "two", "cells-current")
    first, = events(replay=False, sync=True, claim="figure-claim")
    assert first["affected_claims"] == 2 and first["affected_outputs"] == 2
    assert first["matches"][0]["roots"] == '["compute"]'
    assert first["matches"][0]["fields"] == '["rna.gene_sets"]'
    assert set(json.loads(first["matches"][0]["outputs"])) == {"result.tsv", "figure.svg"}
    (root / "result.tsv").write_text("modified")
    install(root)
    second = events(replay=False, sync=True, output="figure.svg")[-1]
    assert second["matches"][0]["integrity"] == "verified" and second["matches"][0]["action"] == "review"
    assert second["actions"] == {"review": 2}
    assert json.loads((Path(second["directory"]) / "plan.json").read_bytes())["steps"]["report"]["action"] == "review"
    assert table(second["directory"], "artifacts.tsv")[0]["integrity"] == "modified"
    (root / "result.tsv").unlink()
    install(root, "three")
    third = events(replay=False, sync=True)[-1]
    assert table(third["directory"], "artifacts.tsv")[0]["integrity"] == "missing"
    assert len(events()) == 3
    (Path(first["directory"]) / "claims.tsv").write_text("tampered")
    with pytest.raises(ValueError, match="digest mismatch"):
        events()


def test_privacy_aliases_and_bad_activations(root):
    install(root)
    project = json.loads((root / "project.json").read_bytes())
    project.pop("sample_derived")
    (root / "project.json").write_text(json.dumps(project))
    graph = json.loads((root / "dependencies.json").read_bytes())
    graph["steps"][-1].update(claims=["sensitive-claim"], outputs=["transcriptome/cells-demo/enrichment.tsv"])
    (root / "dependencies.json").write_text(json.dumps(graph))
    register(root)
    with pytest.raises(ValueError, match="already registered"):
        register(root)
    with pytest.raises(ValueError, match="same release"):
        install(root, "one", "cells-current")
    assert len(updates.history()) == 1
    install(root, "two", "cells-current")
    first, = events(replay=False, sync=True, claim="sensitive-claim")
    assert first["matches"] and first["contains_sample_data"]
    raw = "".join(path.read_text() for path in Path(first["directory"]).iterdir() if path.is_file())
    for label in ("cells-demo", "sensitive-claim", "module-one", "Alpha", "cell-pathways", "pathway-plot"):
        assert label not in raw
    event = updates.history()[0]["event_id"]
    (CONFIG.data_dir / "updates" / (event + ".json")).write_text('{"fake":true}')
    with pytest.raises(ValueError, match="digest mismatch"):
        events()


def test_registry_failure_does_not_advance_report_and_recovers(root, monkeypatch):
    install(root)
    register(root)
    install(root, "two")
    install(root, "three", "cells-current")
    with monkeypatch.context() as m:
        def fail(*a, **kw):
            raise OSError("interrupted")
        m.setattr(impact, "_files", fail)
        assert impact.sync_all()[0]["status"] == "pending"
        assert impact.process("test")["pending"] == 2
    receipts = impact.sync_all()
    assert receipts[0]["latest"]["sequence"] == 3
    assert len(events()) == 2
    first, last = events()
    shutil.rmtree(first["directory"])
    with pytest.raises(ValueError, match="missing intermediate"):
        events()


def test_external_path_validation(root):
    install(root)
    graph = json.loads((root / "dependencies.json").read_bytes())
    graph["steps"][0]["outputs"] = ["../outside"]
    (root / "dependencies.json").write_text(json.dumps(graph))
    with pytest.raises(ValueError, match="invalid snapshot path"):
        register(root, artifacts_root=root)
    (root / "link").symlink_to(root / "genes.gtf")
    graph["steps"][0]["outputs"] = ["link"]
    (root / "dependencies.json").write_text(json.dumps(graph))
    with pytest.raises(ValueError, match="contains a link"):
        register(root, artifacts_root=root)


def test_clinvar_projection_updates_project_claim_and_external_result(root):
    def activate(tag, classification):
        source = root / (tag + ".tsv")
        source.write_text("#AlleleID\tVariationID\tGeneSymbol\tAssembly\tChromosome\tPositionVCF\tReferenceAlleleVCF\t"
                          "AlternateAlleleVCF\tClinicalSignificance\tReviewStatus\tNumberSubmitters\tLastEvaluated\n"
                          "1001\t1\tHBB\tGRCh38\t11\t5227002\tT\tA\t" + classification +
                          "\tcriteria provided, single submitter\t1\t2025-01-01\n")
        assert main(["data", "install", "clinvar-variants", "--input", str(source), "--release", tag,
                     "--source-url", URL, "--complete-release"]) == 0
    activate("a", "Uncertain significance")
    project = {"format": "biomount.project.v1", "name": "panel", "assembly": "GRCh38", "genes": ["HBB"],
               "claims": [{"id": "graded", "axis": "pathogenicity", "supports": "up", "evidence": ["gene/HBB/record.json"]}]}
    dep = {"format": workflow.DEPENDENCIES,
           "steps": [{"id": "table", "depends": [{"record": "gene/HBB/record.json", "field": "clinvar.classification"}]},
                     {"id": "figure", "after": ["table"], "outputs": ["chart.svg"], "claims": ["caption"]}]}
    (root / "project.json").write_text(json.dumps(project))
    (root / "dependencies.json").write_text(json.dumps(dep))
    (root / "chart.svg").write_text("<svg/>")
    register(root, artifacts_root=root)
    activate("b", "Likely pathogenic")
    result, = events(claim="graded")
    assert result["affected_claims"] == 2 and result["affected_outputs"] == 1
    assert result["matches"][0]["effect"] == "STRENGTHENED"
    assert result["actions"] == {"rerun": 2}
    assert main(["data", "use", "clinvar-variants", "a"]) == 0
    restored = events(claim="graded")[-1]
    assert restored["matches"][0]["transition"] == "restored"
    assert restored["actions"] == {"reuse": 2}


def test_shared_payloads_stay_inside_subscription_and_replay_after_handoff(root, monkeypatch, capsys):
    from biomount import impact_bundle
    install(root)
    initial = snapshots.Snapshot(snapshots.freeze(root.parent / "store", project=Project.load(root / "project.json"))["directory"])
    impact.register("other", snapshot=initial.root)
    impact.register("test", snapshot=initial.root, dependencies=root / "dependencies.json")
    install(root, "two", "cells-current")
    install(root)
    one, two = events(sync=True)
    tracker = impact._tracker("test")
    chart = "transcriptome/cells-demo/qc.svg"
    original = tracker / "baseline" / chart
    assert not original.samefile(initial.root / chart) and not original.samefile(impact._tracker("other") / "baseline" / chart)
    assert original.stat().st_size >= 4096
    if os.name == "posix":
        assert original.stat().st_mode & 0o222 == 0
        assert all(original.samefile(Path(event["directory"]) / "workspace/snapshots" / side / chart)
                   for event in (one, two) for side in ("current", "baseline"))
    copy = root.parent / "transfer"
    assert main(["impact", "export", "--name", "test", "--out", str(copy)]) == 0
    info = json.loads(capsys.readouterr().out)
    assert info["events"] == 2 and info["artifacts"] == 0
    assert not original.samefile(copy / "baseline" / chart)
    with pytest.raises(ValueError, match="new bundle"):
        impact_bundle.export("test", copy)
    with pytest.raises(ValueError, match="outside"):
        impact_bundle.export("test", tracker / "backup")
    sent = copy.rename(root.parent / "received")
    # A recipient has neither the installed releases nor a writable registry.
    monkeypatch.setattr(updates, "history", lambda: pytest.fail("registry consulted"))
    monkeypatch.setattr(CONFIG, "data_dir", root.parent / "empty")
    assert main(["impact", "verify", "--bundle", str(sent), "--expect", info["bundle_id"]]) == 0
    replay = json.loads(capsys.readouterr().out)
    assert replay["head"] == two["impact_id"] and not replay["pending"]
    assert not CONFIG.data_dir.exists()
    with pytest.raises(ValueError, match="unexpected impact bundle"):
        impact_bundle.verify(sent, expect="0" * 64)
    (sent / "other").symlink_to(original)
    with pytest.raises(ValueError, match="link"):
        impact_bundle.verify(sent)
    (sent / "other").unlink()
    (sent / "rogue").write_bytes(b"")
    with pytest.raises(ValueError, match="inventory"):
        impact_bundle.verify(sent)
    (sent / "rogue").unlink()
    target = sent / "baseline" / chart
    target.chmod(0o600)
    target.write_bytes(b"damaged")
    with pytest.raises(ValueError, match="digest mismatch"):
        impact_bundle.verify(sent)
    assert original.read_bytes() == (initial.root / chart).read_bytes()


def test_artifact_export_is_opt_in_and_requires_exact_bytes(root):
    from biomount import impact_bundle
    install(root)
    baseline = snapshots.Snapshot(snapshots.freeze(root.parent / "store", project=Project.load(root / "project.json"))["directory"])
    reads = ReadSet(baseline, root / "reads.json")
    pointer = "/gene_sets/members_sha256"
    reads.deliver(RECORD, len, pointer=pointer)
    reads.cite(RECORD, pointer, "figure")
    (root / "graph.json").write_text(json.dumps({"format": workflow.DEPENDENCIES, "steps": [
        {"id": "render", "depends": [{"claim": "figure", "field": "rna.gene_sets"}], "outputs": ["fig.svg"]}]}))
    original = root / "fig.svg"
    original.write_text("<svg/>")
    impact.register("test", snapshot=baseline.root, dependencies=root / "graph.json", read_set=reads.path, artifacts_root=root)
    empty = root.parent / "empty"
    assert impact_bundle.export("test", empty)["events"] == 0
    assert not (empty / "artifacts").exists() and (empty / "reads.json").exists()
    assert not any(str(root).encode() in p.read_bytes() for p in empty.rglob("*") if p.is_file())
    install(root, "two", "cells-current")
    dest = root.parent / "transfer"
    with pytest.raises(ValueError, match="unprocessed"):
        impact_bundle.export("test", dest)
    impact.process("test", sync=True)
    info = impact_bundle.export("test", dest, include_artifacts=True)
    assert info["artifacts"] == 1 and (dest / "artifacts/fig.svg").read_bytes() == original.read_bytes()
    original.write_bytes(b"changed")
    with pytest.raises(ValueError, match="external artifact"):
        impact_bundle.export("test", root.parent / "bad", include_artifacts=True)
    assert not (root.parent / "bad").exists()
    original.unlink()
    assert impact_bundle.verify(dest)["artifacts"] == 1
    (dest / "artifacts/fig.svg").write_bytes(b"changed")
    with pytest.raises(ValueError, match="digest mismatch"):
        impact_bundle.verify(dest)


def test_shared_payload_link_fallback_and_damaged_source(tmp_path, monkeypatch):
    import errno
    from biomount.impact_storage import Payloads
    def denied(*args, **kwargs):
        raise OSError(errno.EXDEV, "cross-device")
    payloads = Payloads(tmp_path)
    monkeypatch.setattr(os, "link", denied)
    data = b"evidence" * 1000
    one, two = tmp_path / "one", tmp_path / "two"
    payloads.write(one, data)
    payloads.write(two, data)
    assert not one.samefile(two) and one.read_bytes() == two.read_bytes() == data
    if os.name == "posix":
        two.chmod(0o600)
        two.write_bytes(b"damaged")
        with pytest.raises(ValueError, match="digest mismatch"):
            payloads.write(tmp_path / "three", data)


def test_handoff_replays_event_and_index_in_their_original_languages(root, monkeypatch):
    from biomount import impact_bundle

    monkeypatch.setenv("BIOMOUNT_LANG", "en")
    install(root)
    graph = json.loads((root / "dependencies.json").read_bytes())
    graph["steps"][-1].update(claims=["chart"], outputs=["chart.svg"])
    (root / "dependencies.json").write_text(json.dumps(graph))
    (root / "chart.svg").write_text("example output")
    register(root, artifacts_root=root)
    install(root, "two", "cells-current")
    event, = events(sync=True)
    pages = Path(event["directory"])
    assert (pages / "README.md").read_text().startswith("# Release activation ")
    for kind, label in (("claim", "Study claim"), ("output", "Computed output")):
        page, = (pages / "review" / f"by-{kind}").glob("*.md")
        assert page.read_text().startswith("# " + label)

    # The event and the later bundle export may have different locales.
    monkeypatch.setenv("BIOMOUNT_LANG", "zh")
    dest = root.parent / "mixed"
    receipt = impact_bundle.export("test", dest)
    index = dest / "README.md"
    assert index.read_text(encoding="utf-8").startswith("# 研究证据移交包")
    monkeypatch.setenv("BIOMOUNT_LANG", "en")
    assert impact_bundle.verify(dest, expect=receipt["bundle_id"])["events"][0]["impact_id"] == event["impact_id"]

    # A self-consistent digest cannot substitute an unrelated translated index.
    index.write_text("# Research evidence handoff\n", encoding="utf-8")
    manifest = dest / "bundle.json"
    bundle = json.loads(manifest.read_bytes())
    bundle.pop("id")
    bundle["files"]["README.md"] = snapshots.digest(index.read_bytes())
    manifest.write_text(json.dumps(impact._seal(bundle)))
    with pytest.raises(ValueError, match="bundle index"):
        impact_bundle.verify(dest)
