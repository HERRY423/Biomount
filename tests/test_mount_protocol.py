import io
import json
import os
import queue
import sys
import threading
from pathlib import Path
from unittest.mock import Mock

import pytest

from biomount import fetch, ledger, mount, peer_proxy, policy, server, tool_views, tools
from biomount.config import CONFIG
from biomount.local import vep
from biomount.projects import PROJECT_FORMAT, Project


def test_result_contracts_and_discovery_budget(tmp_path, monkeypatch):
    validator = pytest.importorskip("jsonschema").Draft202012Validator
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path)
    with policy.mount("offline"):
        listing = server.handle("tools/list", {}, [None])
        assert len(json.dumps(listing, separators=(",", ":")).encode()) < 22_000
        next_page = server.handle("tools/list", {"cursor": listing["nextCursor"]}, [None])
        assert "nextCursor" not in next_page and len(json.dumps(next_page).encode()) < 22_000
        all_tools = listing["tools"] + next_page["tools"]
        assert sorted(t["name"] for t in all_tools) == sorted(server.TOOLS)
        for tool in all_tools:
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
        assert text["content"][0]["text"] == text["structuredContent"]["text"]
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
    args = mount._peer({"name": "peer", "command": ["some-server", "two words", "$(echo x)"]}, {"core"}).arguments("open", None)
    assert args[-3:] == ["some-server", "two words", "$(echo x)"]
    assert "-u" in args and "BIOMOUNT_PROJECT" in args and os.environ["BIOMOUNT_PROJECT"] not in args
    with pytest.raises(ValueError):
        mount._peer({"name": "core", "command": ["duplicate"]}, {"core"})
    args = mount._peer({"name": "lims", "url": "https://lims.example.org/mcp", "bearer_token_env": "LIMS_TOKEN"}, {"core"}).arguments("open", None)
    assert args[-2:] == ["--bearer-token-env", "LIMS_TOKEN"]

@pytest.mark.parametrize("choice", ["offline", "private", "sample", "environment", "snapshot", "parent"])
def test_restricted_federation_refuses_before_discovery(tmp_path, monkeypatch, choice):
    target = tmp_path / "mount"
    opts = []
    if choice in ("offline", "private"):
        opts = ["--mode", choice]
    elif choice in ("sample", "environment"):
        project = tmp_path / "project.json"
        project.write_text(json.dumps({"format": PROJECT_FORMAT, "name": "panel", "genes": ["HBB"],
                                       "assembly": "GRCh38", "sample_derived": ["genes"]}))
        if choice == "environment":
            monkeypatch.setenv("BIOMOUNT_PROJECT", str(project))
        else:
            opts = ["--project", str(project), "--mode", "open"]
    elif choice == "snapshot":
        monkeypatch.setenv("BIOMOUNT_SNAPSHOT", str(tmp_path / "snapshot"))
    monkeypatch.setattr(mount, "_network_namespace", Mock(side_effect=AssertionError("started a subprocess")))
    with policy.mount("private" if choice == "parent" else "open"), pytest.raises(ValueError, match="unmanaged peer wide"):
        mount.run([str(target), "--with-biomcp", *opts], [])
    assert not target.exists()


def test_peer_transport_and_explicit_exception(tmp_path, monkeypatch, capsys):
    target = tmp_path / "mount"
    monkeypatch.setenv("MCPFS_FUSEFS", "/mock/mcpfs")
    monkeypatch.setattr(mount, "_require_runtime", lambda binary, options: None)
    monkeypatch.setattr(mount, "_network_namespace", lambda: None)
    with pytest.raises(ValueError, match="unshare"):
        mount.run([str(target), "--mode", "offline", "--govern-peers", "--with-biomcp"], [])
    assert not target.exists()
    peer = {"name": "ext", "url": "https://example.org"}
    with pytest.raises(ValueError, match="unmanaged"):
        mount._peer(peer, {"core"}, mode="private")
    with pytest.raises(ValueError, match="stdio"):
        mount._peer(peer, {"core"}, mode="private", govern=True)
    assert mount._peer(peer, {"core"}, mode="private", unsafe=True).arguments("private", None)[-1] == peer["url"]
    assert "host network" in capsys.readouterr().err
    args = mount._peer({"name": "local", "command": ["peer"]}, {"core"}, mode="offline", unsafe=True).arguments("offline", "/bin/unshare")
    assert args[-4:] == ["/bin/unshare", "-Urn", "--", "peer"]


def test_mixed_stack_rejected_before_any_peer_starts(tmp_path, monkeypatch):
    stack = tmp_path / "stack.json"
    stack.write_text(json.dumps({"servers": [{"name": "local", "managed": True, "command": ["peer"]},
                                             {"name": "remote", "url": "https://example.org/mcp"}]}))
    monkeypatch.setattr(mount, "_network_namespace", Mock(side_effect=AssertionError("namespace probed")))
    target = tmp_path / "mount"
    with pytest.raises(ValueError, match="unmanaged peer remote"):
        mount.run([str(target), "--mode", "private", "--stack", str(stack)], [])
    assert not target.exists()


def test_gateway_audits_before_forwarding_and_discards_opaque_input(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "egress.jsonl"))
    proxy = peer_proxy.Gateway("wide", "private")
    proxy.observe("tools/list", {"tools": [{"name": "get"}]})
    proxy.observe("resources/list", {"resources": [{"uri": "local://index"}], "nextCursor": "page-2"})
    assert proxy.prepare("initialize", {"protocolVersion": "2025-11-25", "clientInfo": {"name": "SECRET"}})["clientInfo"]["name"] == "Biomount"
    child = Mock(stdin=io.StringIO(), stdout=io.StringIO('{"id":1,"result":{}}\n'))
    token = "unit-test-marker"
    for method, params in (("tools/call", {"name": "get", "arguments": {"sample_id": token}}),
                           ("tools/call", {"name": token, "arguments": {}}),
                           ("resources/read", {"uri": "local://index/" + token}),
                           ("resources/list", {"cursor": token}), ("prompts/get", {"name": token}),
                           ("notifications/private", {"value": token})):
        assert proxy.exchange({"id": token, "method": method, "params": params}, child)["error"]["code"] == -32003
    assert not child.stdin.getvalue()
    msg = {"id": token, "method": "tools/call", "params": {"name": "get"}}
    assert proxy.exchange(msg, child)["id"] == token
    assert token not in child.stdin.getvalue() and token not in ledger.path().read_text()
    assert proxy.prepare("resources/list", {"cursor": "page-2"}) == {"cursor": "page-2"}
    report = ledger.report(verify=True, variant=token)
    assert (report["allowed"], report["denied"]) == (1, 6)
    assert report["matching_decisions"] == {"allow": 0, "deny": 1}
    monkeypatch.setattr(ledger, "record", Mock(side_effect=OSError("audit unavailable")))
    before = child.stdin.getvalue()
    with pytest.raises(OSError):
        proxy.exchange(msg, child)
    assert child.stdin.getvalue() == before


def test_gateway_reports_unavailable_child_without_traceback(monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "egress.jsonl"))
    monkeypatch.setattr(sys, "stdin", io.StringIO('{"id":1,"method":"ping"}\n'))
    # This stand-in exits before the initial protocol reply.
    assert peer_proxy.main(["offline", "local", "/bin/false", "peer"]) == 1
    assert "disconnected" in capsys.readouterr().err


@pytest.mark.parametrize("rows, expected", [
    ([("first", "", 0, "HIGH"), ("canonical", "", 1, "HIGH"), ("mane", "NM_1", 0, "LOW")], "mane"),
    ([("first", "", "NO", "HIGH"), ("canonical", "", 1, "LOW")], "canonical"),
    ([("first", "", 0, "MODIFIER"), ("high-B", "", 0, "HIGH"), ("high-A", "", 0, "HIGH")], "high-A"),
])
def test_compact_transcript_selection_is_order_independent(rows, expected):
    for order in (rows, list(reversed(rows))):
        tx = [dict(transcript_id=t, mane_select=m, canonical=c, impact=i) for t, m, c, i in order]
        for all_tx in (False, True):
            row = tools._vep_row({"transcript_consequences": tx}, all_tx, "A", None, False)
            if all_tx:
                assert [t["transcript_id"] for t in row["transcripts"]] == [r[0] for r in order]
            card = tool_views.compact("variant_annotate", {"count": 1, "results": [row]}, {"backend": "test"}, None)
            assert card["summary"]["results"][0]["transcript"]["transcript_id"] == expected


@pytest.mark.parametrize("blocked", ["stat", "send"])
def test_subscriptions_release_lock_during_io(tmp_path, monkeypatch, blocked):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path)
    uri = "bio://about/status.json"
    started, resume = threading.Event(), threading.Event()
    def wait():
        started.set()
        assert resume.wait(3)
    def token(kind, project):
        if threading.current_thread().name == "biomount-subscriptions":
            if blocked == "stat":
                wait()
            return "changed"
        return "baseline"
    sent = []
    def send(message):
        if blocked == "send":
            wait()
        sent.append(message)
    monkeypatch.setattr(server, "change_token", token)
    session = server.Subscriptions(None, send)
    try:
        session.change(uri, True)
        assert started.wait(2)
        assert session.lock.acquire(timeout=.25)
        session.lock.release()
        session.change(uri, False)
        session.change(uri, True)
        resume.set()
    finally:
        resume.set()
        session.close()
    assert len(sent) == (1 if blocked == "send" else 0)


def test_sif_negotiates_without_downgrading_and_verifies_worker(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "store")
    cache = tmp_path / "cache/homo_sapiens/1_GRCh38"
    (cache / "1").mkdir(parents=True)
    (cache / "1/1-10.gz").touch()
    (cache / "info.txt").write_text("species\thomo_sapiens\nassembly\tGRCh38\n")
    fasta = tmp_path / "ref.fa"
    fasta.touch()
    (tmp_path / "ref.fa.fai").touch()
    image = tmp_path / "test.sif"
    image.write_bytes(b"fixture")
    monkeypatch.setattr(vep.shutil, "which", lambda name: name)
    attempts = []
    def exercise(spec):
        method = spec["isolation"]
        attempts.append(method)
        if method == "userns":
            raise ValueError("userns forbidden")
        spec["external_interfaces"] = 0
        return "115.2"
    monkeypatch.setattr(vep, "_exercise", exercise)
    args = ("GRCh38", "1", tmp_path / "cache", fasta, str(image), "apptainer")
    assert vep.configure(*args)["network_isolation"] == "fakeroot"
    assert attempts == ["userns", "fakeroot"]
    spec = vep.configured("GRCh38", maintenance=True)
    vep.verify_worker(spec)
    assert attempts[-1] == "fakeroot"
    pointer = CONFIG.data_dir / "vep/GRCh38/active.json"
    saved = pointer.read_bytes()
    def denied(spec):
        attempts.append(spec["isolation"])
        raise ValueError("namespace denied")
    monkeypatch.setattr(vep, "_exercise", denied)
    with pytest.raises(ValueError, match="site-enforced"):
        vep.configure(*args)
    assert attempts[-3:] == ["userns", "fakeroot", "site-net"] and pointer.read_bytes() == saved
    monkeypatch.setattr(vep, "_exercise", exercise)
    assert vep.configure(*args, isolation="node-offline")["attested_node"] == vep.socket.gethostname()
    spec = vep.configured("GRCh38", maintenance=True)
    engine = vep.Engine(spec)
    try:
        assert "--net" not in engine.command()
        monkeypatch.setattr(vep.socket, "gethostname", lambda: "another-node")
        with pytest.raises(ValueError, match="attestation"):
            engine.command()
    finally:
        engine.pool.shutdown()

def test_legacy_sif_measurement_does_not_replace_registered_worker(monkeypatch):
    spec = {"runtime": "apptainer", "assembly": "GRCh38", "sif": "test.sif"}
    monkeypatch.setattr(vep.os, "readlink", lambda path: "host-ns")
    assert vep._check_worker(spec, {"netns": "worker-ns", "external_interfaces": 0}) == 0
    assert "external_interfaces" not in spec and vep._isolation(spec) == "site-net"
    for observed in ({"netns": "host-ns", "external_interfaces": 0}, {"netns": "worker-ns", "external_interfaces": 1}, {}):
        with pytest.raises(fetch.LocalMiss):
            vep._check_worker(spec, observed)

def test_mount_wide_catalog_limits_precede_positional_arguments(tmp_path, monkeypatch):
    target = tmp_path / "mount"
    monkeypatch.setenv("MCPFS_FUSEFS", "/test/mcpfs")
    monkeypatch.setattr(mount, "_require_runtime", lambda binary, options: None)
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path)
    monkeypatch.setattr(mount.os, "execvpe", Mock(side_effect=SystemExit(0)))
    with pytest.raises(ValueError, match="positive"):
        mount.run([str(target), "--max-nodes", "0"], [])
    assert not target.exists()
    with pytest.raises(SystemExit):
        mount.run([str(target), "--catalog-budget-mib", "12", "--max-nodes", "300"], [])
    args = mount.os.execvpe.call_args.args[1]
    assert args[2:8] == ["--catalog-budget-mib", "12", "--max-nodes", "300", "stdio://", str(target)]
