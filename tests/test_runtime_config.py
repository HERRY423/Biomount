"""Isolation checks against synthetic local inputs and a stub transport."""

import asyncio
from concurrent.futures import ThreadPoolExecutor
from dataclasses import FrozenInstanceError, replace
import json
import os
from pathlib import Path
import subprocess
import sys
import threading
from unittest.mock import patch

import pytest

from biomount import fetch, ledger, local, local_knowledge, policy
from biomount.config import CONFIG, RuntimeConfig, current_config, runtime
from biomount.projects import Project


def settings(folder, **kw):
    return RuntimeConfig(data_dir=folder / "data", cache_dir=folder / "cache",
                         ledger_path=str(folder / "audit/events.jsonl"), **kw)


def test_import_defers_env_and_worker_creation(tmp_path):
    env = {k: v for k, v in os.environ.items() if not k.startswith("BIOMOUNT_")}
    env.update(BIOMOUNT_PRIVACY="invalid", BIOMOUNT_WORKERS="0", BIOMOUNT_GENES_FILE=str(tmp_path / "panel"))
    code = """
import os
from pathlib import Path
from biomount import config, fetch, server, resources, policy
assert config._default is None
assert not config._resources.get().items
try:
    policy.current()
except ValueError:
    pass
else:
    raise AssertionError("invalid privacy ignored")
assert config._default is None
os.environ.update(BIOMOUNT_PRIVACY="local", BIOMOUNT_WORKERS="3")
Path(os.environ["BIOMOUNT_GENES_FILE"]).write_text("a,b,A")
assert config.CONFIG.genes == ("A", "B")
assert config.CONFIG.workers == 3 and policy.current().mode == "offline"
assert not config._resources.get().items
os.environ.update(BIOMOUNT_PRIVACY="online", BIOMOUNT_WORKERS="4")
assert config.CONFIG.workers == 3
assert config.RuntimeConfig.from_env().workers == 4
with config.runtime(config.RuntimeConfig(mode="open")):
    assert policy.current().mode == "offline" and policy.current().legacy_local
"""
    subprocess.run([sys.executable, "-c", code], check=True, env=env, timeout=20)


def test_settings_snapshot_validation_and_legacy_assignment(tmp_path):
    values = {"BIOMOUNT_GENES": "one,two,one", "BIOMOUNT_DATA_DIR": str(tmp_path), "BIOMOUNT_WORKERS": "4",
              "BIOMOUNT_LOCAL_HOSTS": " mirror.test ,", "BIOMOUNT_EMAIL": "synthetic@example.org",
              "NCBI_API_KEY": "dummy-value", "BIOMOUNT_LEDGER_KEY": "dummy-ledger"}
    cfg = RuntimeConfig.from_env(values)
    values.clear()
    assert cfg.genes == ("ONE", "TWO") and cfg.local_hosts == {"mirror.test"} and cfg.data_dir == tmp_path
    assert not any(secret in repr(cfg) for secret in (cfg.contact_email, cfg.ncbi_api_key, cfg.ledger_key))
    assert not RuntimeConfig.from_env({}).ncbi_api_key
    with pytest.raises(FrozenInstanceError):
        cfg.workers = 1
    for bad in ({"mode": "invalid"}, {"workers": 0}, {"private": "false"}, {"deadline_s": float("nan")}):
        with pytest.raises(ValueError):
            RuntimeConfig(**bad)
    original = current_config()
    with runtime(cfg) as active:
        assert active is cfg and current_config() is cfg
        with patch.object(CONFIG, "workers", 2):
            assert CONFIG.workers == 2
        assert CONFIG.workers == 4
        CONFIG.workers = 3
        assert current_config().workers == 3 and cfg.workers == 4
    assert current_config() is original


def test_restrictions_survive_scopes_and_failed_entry(tmp_path):
    cfg = settings(tmp_path, mode="private")
    offline = replace(cfg, mode="offline")
    outer = fetch.start_call(None, tool="outer")
    with runtime(cfg):
        with pytest.raises(ValueError, match="BIOMOUNT_ENSEMBL_URL"):
            with runtime(replace(cfg, local_hosts={"not-local.example"}, ensembl_url="https://not-local.example")):
                pytest.fail("new local host accepted under a restricted parent")
        assert current_config() is cfg and policy.current().mode == "private"
        with runtime(offline), policy.mount("open"), runtime(RuntimeConfig()):
            CONFIG.mode = "open"
            assert policy.current().mode == "offline" and CONFIG.restricted
            assert not policy.permits(fetch.Request("http://127.0.0.1/x", "extension"))
        CONFIG.private = True
        assert policy.current().mode == "offline" and policy.current().legacy_local
    assert fetch.current() is outer
    with pytest.raises(ValueError, match="BIOMOUNT_ENSEMBL_URL"):
        with runtime(RuntimeConfig.from_env({"BIOMOUNT_MODE": "private",
                                             "BIOMOUNT_ENSEMBL_URL": "https://rest.ensembl.org"})):
            pytest.fail("explicit nonlocal endpoint accepted")
    assert fetch.current() is outer


def test_project_authorization_cannot_be_inherited_or_reenabled(tmp_path):
    project = Project.parse({"format": "biomount.project.v1", "name": "study", "assembly": "GRCh38",
                             "genes": ["HBB"], "allow_public_ids": True, "sample_derived": []})
    cfg = settings(tmp_path, mode="private")
    with runtime(cfg), policy.mount(project=project):
        assert policy.current().public_ids
        with runtime(cfg):
            assert not policy.current().public_ids
        assert policy.current().public_ids
    with runtime(cfg), policy.mount(project=replace(project, allow_public_ids=False)), policy.mount(project=project):
        assert not policy.current().public_ids


def test_nested_runtime_drops_pinned_inputs_and_restores_call(tmp_path):
    def database(name):
        catalog = tmp_path / (name + ".tsv")
        catalog.write_text("symbol\tname\thgnc_id\tentrez_id\tensembl_gene_id\n"
                           f"SYNTHETIC\t{name}\tHGNC:99999999\t\t\n")
        return settings(tmp_path / name, mode="offline", hgnc_tsv=str(catalog))

    left, right = database("left"), database("right")
    with runtime(left), local.pin_sources([]):
        first = fetch.start_call(None, tool="first")
        assert local_knowledge.lookup("SYNTHETIC")["name"] == "left"
        assert local.pinned() and len(first.sources) == 1
        with pytest.raises(RuntimeError, match="exit"):
            with runtime(right):
                assert not local.pinned() and not fetch.current().sources
                assert fetch.parallel(lambda: local_knowledge.lookup("SYNTHETIC")["name"]) == ["right"]
                assert len(fetch.current().sources) == 1
                raise RuntimeError("exit")
        assert fetch.current() is first and local.pinned() and len(first.sources) == 1
        assert local_knowledge.lookup("SYNTHETIC")["name"] == "left"


def test_async_tasks_do_not_share_compatibility_writes_or_policy(tmp_path):
    async def run(name, mode):
        with runtime(settings(tmp_path / name, mode=mode)):
            CONFIG.genes = [name]
            ctx = fetch.start_call(None, tool=name)
            await asyncio.sleep(0)
            assert fetch.current() is ctx and CONFIG.genes == (name,)
            assert policy.current().mode == mode and CONFIG.data_dir == tmp_path / name / "data"

    async def both():
        await asyncio.gather(run("A", "offline"), run("B", "private"))

    asyncio.run(both())


def test_same_http_query_in_two_concurrent_runtimes(tmp_path, monkeypatch):
    barrier = threading.Barrier(2, timeout=8)
    request = fetch.Request("https://test.invalid/no-network", "test")

    def transport(req):
        barrier.wait()
        assert policy.current().mode == "open"
        policy.check(req, sending=True)
        return json.dumps({"group": fetch.current().tool}).encode()

    def visit(name, count):
        cfg = settings(tmp_path / name, workers=count, ledger_key="dummy-" + name)
        with runtime(cfg):
            assert not fetch.UPSTREAMS.status()
            fetch.start_call(None, tool=name)
            assert fetch.fetch(request) == {"group": name}
            assert fetch.fetch(request) == {"group": name}
            assert [s["from_cache"] for s in fetch.current().sources] == [False, True]
            stat = fetch.UPSTREAMS.status()["test"]
            assert stat["samples"] == 1 and stat["workers"] == count - 3
            assert ledger.report(verify=True)["allowed"] == 1
            assert not Path(str(ledger.path()) + ".key").exists()
        with runtime(replace(cfg, ledger_key="wrong-key")):
            with pytest.raises(ValueError, match="checkpoint"):
                ledger.report(verify=True)

    monkeypatch.setattr(fetch, "_http", transport)
    with ThreadPoolExecutor(max_workers=2) as pool:
        a = pool.submit(visit, "A", 4)
        b = pool.submit(visit, "B", 5)
        a.result(timeout=15)
        b.result(timeout=15)


def test_pending_worker_keeps_original_context_after_exit(tmp_path, monkeypatch):
    ready, finish = threading.Event(), threading.Event()
    cfg = settings(tmp_path / "a")
    req = fetch.Request("https://test.invalid/pending", "test")

    def transport(request):
        ready.set()
        assert finish.wait(8)
        assert current_config() is cfg and policy.current().mode == "open"
        assert fetch.current().tool == "a"
        return b'{"result":42}'

    monkeypatch.setattr(fetch, "_http", transport)
    with runtime(cfg):
        fetch.start_call(None, tool="a")
        task = fetch.submit(req)
        assert ready.wait(8)
    with runtime(settings(tmp_path / "b", mode="offline")):
        finish.set()
        task.result(timeout=8)
        assert not fetch.current().sources
        assert not CONFIG.cache_dir.exists()
    with runtime(cfg):
        assert fetch.cache().stats()["entries"] == 1
        assert fetch.fetch(req) == {"result": 42}
        assert fetch.current().sources[0]["from_cache"]


def test_ncbi_template_resolves_only_current_credentials(tmp_path):
    cfg = settings(tmp_path, ncbi_api_key="dummy-left", contact_email="left@example.invalid")
    with runtime(cfg):
        req = fetch.Request(fetch.ncbi("einfo.fcgi", db="pubmed"), "NCBI PubMed")
        assert "dummy-left" in req.wire_url()
        assert not req.secrets
        with runtime(replace(cfg, ncbi_api_key="dummy-right", contact_email="")):
            assert "dummy-right" in req.wire_url()
            assert "dummy-left" not in req.wire_url() and "email=" not in req.wire_url()
        assert "dummy-left" in req.wire_url()


def test_peer_and_local_worker_keep_bound_policy(tmp_path, monkeypatch):
    from biomount import peer_public
    from biomount.local.vep import Engine

    cfg = settings(tmp_path, mode="offline")
    seen = []

    def record(*args):
        seen.append((current_config(), policy.current().mode))

    monkeypatch.setattr(peer_public.ThreadingHTTPServer, "process_request_thread", record)
    with runtime(cfg), peer_public._BrokerServer(("127.0.0.1", 0), peer_public._Handler, bind_and_activate=False) as broker:
        with ThreadPoolExecutor(1) as pool:
            pool.submit(broker.process_request_thread, None, None).result(timeout=5)
        engine = Engine({})
        with engine.pool:
            monkeypatch.setattr(engine, "exchange", record)
            engine.submit(["synthetic"]).result(timeout=5)
    assert seen == [(cfg, "offline"), (cfg, "offline")]


def test_closed_scope_releases_pools_cache_and_superseded_resources(tmp_path):
    import sqlite3
    from contextvars import copy_context
    from biomount.config import _resources

    with pytest.raises(ValueError, match="leave scope"):
        with runtime(settings(tmp_path)):
            copied = copy_context()
            pools = list(fetch.UPSTREAMS._current().pools.values())
            assert fetch.parallel(lambda: 42) == [42]
            pools.append(_resources.get().items["tasks"][1])
            first = fetch.cache()
            CONFIG.cache_dir = tmp_path / "replacement"
            second = fetch.cache()
            raise ValueError("leave scope")
    for cache in (first, second):
        with pytest.raises(sqlite3.ProgrammingError, match="closed"):
            cache.stats()
    for pool in pools:
        with pytest.raises(RuntimeError):
            pool.submit(lambda: None)
    with pytest.raises(RuntimeError, match="runtime has closed"):
        copied.run(fetch.cache)


def test_last_worker_can_start_nested_work_and_cancel_queued_job(tmp_path, monkeypatch):
    import sqlite3
    from biomount.config import submit_runtime

    started, finish, released = threading.Event(), threading.Event(), threading.Event()
    first = fetch.Request("https://test.invalid/busy", "test")
    queued = fetch.Request("https://test.invalid/queued", "test")

    def transport(request):
        started.set()
        assert finish.wait(5)
        assert fetch.parallel(lambda: fetch.cache().stats()["entries"]) == [0]
        return b'{}'

    monkeypatch.setattr(fetch, "_http", transport)
    try:
        with runtime(settings(tmp_path, workers=4)):
            cache = fetch.cache()
            task = fetch.submit(first)
            assert started.wait(5)
            pending = fetch.submit(queued)
            assert pending.cancel()
            assert all(k[0] is not cache or k[2] != queued.key for k in fetch._inflight)
            assert fetch.UPSTREAMS.status()["test"]["queued"] == 0
            with ThreadPoolExecutor(1) as closed:
                pass
            with pytest.raises(RuntimeError):
                submit_runtime(closed, lambda: None)
            task.add_done_callback(lambda _: released.set())
        assert cache.stats()["entries"] == 0
    finally:
        finish.set()
    task.result(timeout=5)
    assert released.wait(5)
    with pytest.raises(sqlite3.ProgrammingError, match="closed"):
        cache.stats()


def test_scoped_vep_registry_never_stops_parent(tmp_path, monkeypatch):
    from biomount.local import vep
    stopped = threading.Event()
    cfg = settings(tmp_path)
    spec = {"assembly": "GRCh38"}
    with runtime(cfg):
        outer = vep._engine(spec)
        with runtime(cfg):
            inner = vep._engine(spec)
            monkeypatch.setattr(inner, "stop", stopped.set)
            assert inner is not outer
        assert stopped.wait(5)
        assert vep._engine(spec) is outer
        with pytest.raises(RuntimeError):
            inner.pool.submit(lambda: None)
    with pytest.raises(RuntimeError):
        outer.pool.submit(lambda: None)


def test_mount_uses_explicit_settings_without_leaking_to_peer(tmp_path, monkeypatch):
    from biomount import mount
    monkeypatch.setenv("BIOMOUNT_PROJECT", "/wrong/project")
    monkeypatch.setenv("BIOMOUNT_GENES_FILE", "/wrong/panel")
    monkeypatch.setenv("MCPFS_FUSEFS", "/test/mcpfs")
    monkeypatch.setattr(mount, "_require_runtime", lambda binary, options: None)
    cfg = settings(tmp_path, genes=("APP",), ledger_key="local-abc", ncbi_api_key="local-def",
                   workers=7, deadline_s=2.5)
    with runtime(cfg), patch.object(mount.os, "execvpe", side_effect=SystemExit) as launch:
        with pytest.raises(SystemExit):
            mount.run([str(tmp_path / "m"), "--extra-server", "demo", "peer"], [])
    _, cmd, env = launch.call_args.args
    assert RuntimeConfig.from_env(env) == cfg
    assert "local-abc" not in cmd and "local-def" not in cmd
    assert "NCBI_API_KEY" in cmd and "BIOMOUNT_LEDGER_KEY" in cmd
    assert "BIOMOUNT_GENES_FILE" not in env and "BIOMOUNT_PROJECT" not in env
