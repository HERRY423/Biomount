import json
import os
import queue
import sys
import threading
from pathlib import Path
from unittest.mock import Mock

import pytest

from biomount import fetch, mount, policy, server, tool_views
from biomount.config import CONFIG
from biomount.local import vep
from biomount.projects import PROJECT_FORMAT, Project


def test_result_contracts_and_discovery_budget(tmp_path, monkeypatch):
    validator = pytest.importorskip("jsonschema").Draft202012Validator
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path)
    with policy.mount("offline"):
        listing = server.handle("tools/list", {}, [None])
        assert len(json.dumps(listing, separators=(",", ":")).encode()) <= 40 * 1024
        for tool in listing["tools"]:
            validator.check_schema(tool["outputSchema"])
            assert not validator(tool["outputSchema"]).is_valid({})
            assert ("view" in tool["inputSchema"]["properties"]) == (tool["name"] not in tool_views.TEXT_ONLY)
        for name, args in (("gene_search", {"query": "HBB"}), ("gene_lookup", {"gene": "HBB"}),
                           ("variant_normalize", {"variant": "11-5227002-T-A"}),
                           ("variant_annotate", {"variant": "11-5227002-T-A"})):
            check = validator(server.TOOLS[name].schema()["outputSchema"])
            full = server.call_tool(name, args, None)["structuredContent"]
            card = server.call_tool(name, {**args, "view": "compact"}, None)["structuredContent"]
            check.validate(full)
            check.validate(card)
            assert card["next_steps"][0]["arguments"]["view"] == "full"
            assert "provenance" not in card and card["backend"] == full["provenance"]["backend"]
        args = {"query": "HBB", "format": "tsv"}
        text = server.call_tool("gene_search", args, None)
        validator(server.TOOLS["gene_search"].schema()["outputSchema"]).validate(text["structuredContent"])
        assert text["_meta"]["biomount/rawText"] and text["content"][0]["text"] == text["structuredContent"]["text"]
        assert server.call_tool("gene_search", {**args, "view": "compact"}, None)["isError"]


def test_subscription_change_is_scoped_and_unsubscribe_is_idempotent(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path)
    monkeypatch.setattr(CONFIG, "cache_dir", tmp_path)
    monkeypatch.setattr(fetch, "_http", Mock(side_effect=AssertionError("subscription performed HTTP")))
    project = Project.parse({"format": PROJECT_FORMAT, "name": "panel", "assembly": "GRCh38", "genes": ["HBB"], "privacy": "offline"})
    sent = queue.Queue()
    session = server.Subscriptions(project, sent.put)
    status = project.prefix + "status.json"
    record = project.prefix + "gene/HBB/record.json"

    def change(uri, verb="subscribe"):
        return server.handle("resources/" + verb, {"uri": uri}, [None], project=project, subscriptions=session)

    try:
        assert change(status) == change(status) == change(record) == {}
        with pytest.raises(server.RpcError):
            change("bio://index/genes.tsv")
        change(record, "unsubscribe")
        change(record, "unsubscribe")
        (tmp_path / "manifest.json").write_text('{"active":{}}')
        assert sent.get(timeout=3) == {"jsonrpc": "2.0", "method": "notifications/resources/updated", "params": {"uri": status}}
        assert server.handle("resources/read", {"uri": status}, [None], project=project)["ttlMs"] == 0
        change(status, "unsubscribe")
        (tmp_path / "manifest.json").unlink()
        with pytest.raises(queue.Empty):
            sent.get(timeout=.4)
    finally:
        session.close()


def test_prewarm_and_first_query_share_one_worker(tmp_path, monkeypatch):
    gate = threading.Event()
    started = threading.Event()
    spec = {"assembly": "GRCh38", "engine_version": "test"}
    script = tmp_path / "worker.py"
    script.write_text("import json,sys\nprint(json.dumps({'ready':'test'}),flush=True)\n"
                      "for line in sys.stdin: print(json.dumps([{'lines':json.loads(line)}]),flush=True)\n")

    def command(self, warm=False):
        assert warm
        started.set()
        assert gate.wait(3)
        return [sys.executable, "-u", str(script)]

    build = Mock(side_effect=command)
    monkeypatch.setattr(vep.Engine, "command", lambda self, warm=False: build(self, warm))
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path)
    monkeypatch.setattr(vep, "configured", lambda assembly: spec)
    try:
        vep.prewarm(["GRCh38"])
        assert started.wait(1) and vep.worker_status()["GRCh38"]["state"] == "starting"
        vep.prewarm(["GRCh38"])
        engine = vep._engines[str(tmp_path), "GRCh38"]
        job = engine.submit(["one"])
        assert engine.submit(["one"]) is job
        gate.set()
        assert job.result(timeout=3) == [{"lines": ["one"]}]
        assert vep.worker_status()["GRCh38"] == {"state": "ready", "batches": 1}
        assert build.call_count == 1
    finally:
        gate.set()
        vep.stop_workers()


@pytest.mark.parametrize("runtime", ["docker", "podman", "apptainer", "singularity"])
def test_pinned_container_commands(runtime, tmp_path, monkeypatch):
    monkeypatch.setattr(vep.shutil, "which", lambda name: "/bin/" + name)
    image = tmp_path / "VEP offline.sif"
    image.write_bytes(b"local image")
    inspect = Mock(return_value=Mock(stdout="a"*64, returncode=0))
    monkeypatch.setattr(vep.subprocess, "run", inspect)
    sif = runtime in ("singularity", "apptainer")
    spec = vep._select_runtime(runtime, str(image) if sif else "local/vep:115")
    spec.update(assembly="GRCh38", release="115", cache_dir=str(tmp_path / "cache"),
                fasta=str(tmp_path / "ref.fa"), options={})
    Path(spec["fasta"] + ".fai").touch()
    engine = vep.Engine(spec)
    try:
        cmd = engine.command()
        assert cmd[0] == runtime and cmd[cmd.index("--network")+1] == "none"
        bind = "--bind" if sif else "--volume"
        assert all(cmd[i+1].endswith(":ro") for i, arg in enumerate(cmd) if arg == bind)
        assert cmd.count(bind) == 4
        if sif:
            assert spec["image"] == vep._hash(image) and "--containall" in cmd
            monkeypatch.setattr(vep, "_worker_selection", lambda assembly: spec)
            image.write_bytes(b"changed")
            with pytest.raises(ValueError, match="digest"):
                vep.configured("GRCh38", maintenance=True)
        else:
            assert spec["image"] == "sha256:" + "a"*64 and cmd[cmd.index("--pull")+1] == "never"
    finally:
        engine.pool.shutdown()


def test_federation_builds_separate_argv_and_scopes_core_settings(monkeypatch):
    monkeypatch.setenv("BIOMOUNT_PROJECT", "/private/my panel.json")
    args = mount._peer({"name": "peer", "command": ["some-server", "two words", "$(echo x)"]}, {"core"})
    assert args[-3:] == ["some-server", "two words", "$(echo x)"]
    assert "-u" in args and "BIOMOUNT_PROJECT" in args and os.environ["BIOMOUNT_PROJECT"] not in args
    with pytest.raises(ValueError):
        mount._peer({"name": "core", "command": ["duplicate"]}, {"core"})
    args = mount._peer({"name": "lims", "url": "https://lims.example.org/mcp", "bearer_token_env": "LIMS_TOKEN"}, {"core"})
    assert args[-2:] == ["--bearer-token-env", "LIMS_TOKEN"]
