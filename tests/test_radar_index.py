"""The optional startup experiment must exercise a real fresh index lookup."""

from hashlib import sha256
from http.client import HTTPConnection
import json
from pathlib import Path
import subprocess
from urllib.parse import urljoin, urlsplit
from zipfile import ZipFile

import pytest

from benchmarks import radar_index, radar_startup


@pytest.fixture
def wheel(tmp_path):
    path = tmp_path / "biomount-0.4.1-py3-none-any.whl"
    with ZipFile(path, "w") as z:
        z.writestr("biomount-0.4.1.dist-info/METADATA", "Name: biomount\n")
    return path


def request(url, method="GET"):
    u = urlsplit(url)
    conn = HTTPConnection("127.0.0.1", u.port, timeout=3)
    try:
        conn.request(method, u.path)
        r = conn.getresponse()
        return r.status, r.read()
    finally:
        conn.close()


def test_local_index_is_closed_and_does_not_forward_configuration(monkeypatch, tmp_path, wheel):
    monkeypatch.setenv("UV_EXTRA_INDEX_URL", "https://unused.invalid/")
    monkeypatch.setenv("UV_INDEX", "https://other.invalid/")
    monkeypatch.setenv("PYTHONPATH", str(tmp_path))
    with radar_index.index(radar_index._files(wheel), 0) as (url, log):
        env = radar_index.environment(str(tmp_path), url)
        assert not {"UV_INDEX", "UV_EXTRA_INDEX_URL", "PYTHONPATH"}.intersection(env)
        assert env["UV_INDEX_URL"] == url and env["UV_PYTHON_DOWNLOADS"] == "never"
        assert env["UV_NO_CACHE"] == env["UV_NO_CONFIG"] == "1"
        with pytest.raises(ValueError, match="loopback"):
            radar_index.environment(str(tmp_path), url.replace("127.0.0.1", "example.org"))
        for u in ("/", "wrong-package/", "../files/other", "/simple/biomount/"):
            assert request(urljoin(url, u))[0] == 404
        status, page = request(url + "biomount/")
        assert status == 200 and sha256(wheel.read_bytes()).hexdigest().encode() in page
        obj = urljoin(url, "../files/" + wheel.name)
        assert request(obj, "HEAD") == (200, b"")
        assert request(obj + ".metadata") == (200, b"Name: biomount\n")
        assert request(obj) == (200, wheel.read_bytes())
    assert [k for _, k, _ in log].count("unexpected") == 4


@pytest.mark.parametrize("fault", ["cache", "wrong output", None])
def test_each_launch_requires_a_new_wheel_and_the_same_report(tmp_path, wheel, monkeypatch, fault):
    used = set()

    def run(cmd, *, env, **kwargs):
        assert cmd == ["uvx", "biomount", "radar"]
        assert Path(env["HOME"]).is_dir() and env["HOME"] not in used
        used.add(env["HOME"])
        u = env["UV_INDEX_URL"]
        request(u + "biomount/")
        if fault != "cache":
            request(urljoin(u, "../files/" + wheel.name))
        return subprocess.CompletedProcess(cmd, 0, stdout=b"wrong" if fault == "wrong output" else b"ok")

    monkeypatch.setattr(subprocess, "run", run)
    args = wheel, tmp_path, ["radar"], b"ok", [0, 50], 2, radar_startup.stats
    if fault:
        with pytest.raises(ValueError, match="one complete wheel"):
            radar_index.launches(*args)
    else:
        result = radar_index.launches(*args)
        assert [r["mbps"] for r in result["runs"]] == [0, 50, 50, 0]
        assert set(result["rates"]) == {"0", "50"}
    assert not any(Path(h).exists() for h in used)


@pytest.mark.parametrize("fault", ["version", "open", "package", "cache", "hint", "value", "missing", None])
def test_registry_launch_is_bound_to_local_package_and_read_only_result(tmp_path, wheel, monkeypatch, fault):
    server = json.loads((Path(__file__).resolve().parents[1] / "distribution/server.json").read_bytes())
    package, = server["packages"]
    server["version"] = package["version"] = "0.4.1"
    if fault == "version":
        package["version"] = "0.4.2"
    if fault == "open":
        package["packageArguments"][0]["value"] = "open"
    if fault == "package":
        package["runtimeHint"] = "other"
    doc = tmp_path / "server.json"
    doc.write_text(json.dumps(server), encoding="utf-8")
    homes = []

    def run(cmd, *, input, env, cwd, **kwargs):
        assert cwd == env["HOME"] and env["UV_PYTHON_DOWNLOADS"] == "never"
        assert cmd == ["uvx", "biomount@0.4.1", "--mode", "offline", "serve"]
        homes.append(Path(cwd))
        requests = [json.loads(line) for line in input.splitlines()]
        assert [r["method"] for r in requests] == [
            "initialize", "notifications/initialized", "tools/list", "tools/call", "tools/call"]
        assert "id" not in requests[1]
        url = env["UV_INDEX_URL"]
        request(url + "biomount/")
        if fault != "cache":
            request(urljoin(url, "../files/" + wheel.name))
        hints = dict(readOnlyHint=True, destructiveHint=False, idempotentHint=True, openWorldHint=fault == "hint")
        replies = {
            0: dict(protocolVersion="2025-11-25", serverInfo=dict(name="biomount", version="0.4.1")),
            2: dict(tools=[dict(name=n, annotations=hints, outputSchema={"type": "object"})
                           for n in ("schema_search", "epistemic_exec")]),
            3: dict(structuredContent=dict(results=[dict(schema=dict(name="gene_lookup"))])),
            4: dict(structuredContent=dict(results=[dict(entrez_id=1 if fault == "value" else 3043)])),
        }
        if fault == "missing":
            del replies[3]
        raw = "\n".join(json.dumps(dict(id=k, jsonrpc="2.0", result=v)) for k, v in replies.items())
        return subprocess.CompletedProcess(cmd, 0, stdout=raw.encode())

    monkeypatch.setattr(subprocess, "run", run)
    if fault:
        with pytest.raises(ValueError):
            radar_index.registry_launch(wheel, doc)
    else:
        x = radar_index.registry_launch(wheel, doc)
        assert x["entrez_id"] == 3043 and x["server_sha256"] == sha256(doc.read_bytes()).hexdigest()
    assert len(homes) == (0 if fault in ("version", "open", "package") else 1)
    assert not any(home.exists() for home in homes)


def test_delay_is_applied_to_each_real_response(monkeypatch, wheel):
    from time import monotonic
    from types import SimpleNamespace

    waits = []
    monkeypatch.setattr(radar_index, "time", SimpleNamespace(sleep=waits.append, monotonic=monotonic))
    files = radar_index._files(wheel)
    with radar_index.index(files, 0, 120) as (url, log):
        request(url + "biomount/")
        obj = urljoin(url, "../files/" + wheel.name)
        request(obj, "HEAD")
        request(obj + ".metadata")
        request(obj)
    assert waits == [.12] * 4
    assert radar_index._verified_download(files, wheel, log)
    assert sum(n for _, _, n in log) == sum(len(data) for _, data in files.values())


@pytest.mark.parametrize("bad", [-1, 2001, True, 1.2])
def test_bad_delay_cannot_start_the_local_index(bad):
    with pytest.raises(ValueError, match="per response"), radar_index.index({}, 25, bad):
        pytest.fail("unexpected index")


def test_first_screen_requires_all_three_sources_and_full_counts():
    text = (
        b"Evidence radar  2026-12-18  |  261 findings  |  140 urgent  |  94/503 blocks\n"
        b"48 classification availability  34 conflict to tier  105 new conflict  "
        b"15 other change  22 raw and adjusted missing  2 renamed  1 retraction  34 tier shift\n"
        b"236/1056 literal alleles matched\n960/982 tested\n"
        b"#1 L1  retraction\nhttps://doi.org/10.1002/jcp.24594\n#2 L11  new conflict\n"
        b"#3 L2  raw and adjusted missing\n251 more findings."
    )
    radar_startup.check_text(text)
    for fragment in (b"#1 L1", b"jcp.24594", b"#2 L11", b"105", b"#3 L2", b"251"):
        with pytest.raises(ValueError, match="first page"):
            radar_startup.check_text(text.replace(fragment, b"_"))
    assert radar_startup.stats([1, 4_999_999_999, 5_000_000_000])["under_five_seconds"] == 2
