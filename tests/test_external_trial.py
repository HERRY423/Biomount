"""Protocol tests with local fixtures. No model calls."""

from hashlib import sha256
import json
from types import SimpleNamespace

import pytest

from benchmarks.bioclaimbench import external_trial as driver, method_cases, provider_adapter, trials, v2


def options(root, code):
    adapter = root / "adapter.py"
    adapter.write_text(code, encoding="utf-8")
    return SimpleNamespace(adapter=adapter, adapter_sha256=driver.file_hash(adapter), model="fixture",
                           engine="test", revision="r1", timeout=5, repeats=2, inputs=root, out=root / "traces")


def test_preflight_binds_both_packet_streams_model_and_budget(tmp_path, monkeypatch, capsys):
    args = options(tmp_path, """
import json, os, sys, hashlib
packet=sys.stdin.buffer.read().removesuffix(b'\\n')
assert hashlib.sha256(packet).hexdigest()==os.environ["BM_TRIAL_PACKET_SHA256"]
print(json.dumps(dict(raw="invalid",revision="r1",input_tokens=100,output_tokens=5)))
""")
    items = method_cases.cases(12)[:2]
    monkeypatch.setattr(method_cases, "cases", lambda seed: items)
    for arm in trials.ARMS:
        v2.export(items, tmp_path / (arm + ".jsonl"), arm)
    args.plan = True
    with monkeypatch.context() as mp:
        mp.setattr(driver, "invoke", lambda *a: pytest.fail("preflight executed adapter"))
        driver.run(args)
    p = json.loads(capsys.readouterr().out)
    assert not args.out.exists() and p["max_adapter_calls"] == 8
    for arm in trials.ARMS:
        assert p["streams"][arm]["sha256"] == driver.file_hash(tmp_path / (arm + ".jsonl"))
    args.plan, args.expect_plan = False, p["plan_sha256"]
    for change in ({"repeats": 3}, {"revision": "r2"}, {"timeout": 6}, {"model": "other"}):
        with pytest.raises(ValueError, match="different trial plan"):
            driver.run(SimpleNamespace(**{**vars(args), **change}))
        assert not args.out.exists()
    driver.run(args)
    review = trials.compare(args.out, 12)
    assert review["plan_sha256"] == args.expect_plan
    assert review["raw"]["total_tokens"] == review["assisted"]["total_tokens"] == 420


def test_adapter_can_abort_permanent_errors(tmp_path):
    args = options(tmp_path, "raise SystemExit(78)")
    with pytest.raises(ValueError, match="stopped the trial"):
        driver.invoke(args, b"{}")


@pytest.mark.parametrize("provider,endpoint", [
    ("openai", "/v1/responses"), ("anthropic", "/v1/messages"),
    ("gemini", "/v1beta/models/test:generateContent"), ("deepseek", "/chat/completions"),
])
def test_provider_single_call_no_session_and_total_usage(provider, endpoint, monkeypatch):
    calls = []
    answer = '{"invalid":true}'
    service = provider_adapter
    packet = driver.canonical(v2.packet(method_cases.cases(13)[0][0], "assisted"))
    key = "TEST_KEY_FOR_FAKE_SERVICE"
    monkeypatch.setenv("BM_BENCH_" + provider.upper() + "_KEY", key)
    monkeypatch.delenv("BM_TRIAL_PACKET_SHA256", raising=False)
    current = {
        "openai": dict(model="r1", output=[dict(type="reasoning"), dict(type="message",
                       content=[dict(type="output_text", text=answer)])],
                       usage=dict(input_tokens=100, output_tokens=60, output_tokens_details={"reasoning_tokens": 30})),
        "anthropic": dict(model="r1", content=[dict(type="thinking"), dict(type="text", text=answer)],
                          usage=dict(input_tokens=50, cache_creation_input_tokens=20, cache_read_input_tokens=30,
                                     output_tokens=60)),
        "gemini": dict(modelVersion="r1", candidates=[dict(content=dict(parts=[dict(text="skip", thought=True),
                                                                                dict(text=answer)]))],
                       usageMetadata=dict(promptTokenCount=100, candidatesTokenCount=10,
                                          thoughtsTokenCount=50, totalTokenCount=160)),
        "deepseek": dict(model="r1", choices=[dict(message=dict(content=answer, reasoning_content="skip"))],
                         usage=dict(prompt_tokens=100, completion_tokens=60, total_tokens=160)),
    }[provider]

    class Connection:
        status = 200

        def __init__(self, host, timeout):
            assert host == service.HOSTS[provider] and timeout == 90

        def request(self, method, path, body, headers):
            assert method == "POST" and path == endpoint
            assert key.encode() not in body and key not in path
            if provider == "gemini":
                assert headers["x-goog-api-key"] == key
            else:
                assert headers["Authorization"] == "Bearer " + key
            doc = json.loads(body)
            if provider == "openai":
                assert doc["store"] is False
                text = doc["input"]
            elif provider == "gemini":
                text = doc["contents"][0]["parts"][0]["text"]
            else:
                text = doc["messages"][0]["content"]
            assert text.encode() == packet and not set(doc) & {"tools", "previous_response_id"}
            calls.append(provider)

        def getresponse(self):
            return self

        def read(self, limit):
            assert limit == service.RESPONSE_LIMIT + 1
            return driver.canonical(current)

        def close(self):
            calls.append("closed")

    monkeypatch.setattr(service, "HTTPSConnection", Connection)
    with pytest.raises(ValueError):
        service.complete(provider + ":test", "r1", packet)
    monkeypatch.setenv("BM_TRIAL_PACKET_SHA256", sha256(packet).hexdigest())
    for model in ("unknown:test", provider + ":a/b", provider + ":test?key=a"):
        with pytest.raises(ValueError):
            service.complete(model, "r1", packet)
    assert not calls
    assert service.complete(provider + ":test", "r1", packet) == dict(
        raw=answer, revision="r1", input_tokens=100, output_tokens=60)
    assert calls == [provider, "closed"]
    with pytest.raises(ValueError):
        service.response(provider, current, "different")
    Connection.status = 302
    with pytest.raises(ValueError):
        service.complete(provider + ":test", "r1", packet)
    assert calls == [provider, "closed"] * 2


def test_provider_never_invents_missing_usage():
    doc = dict(model="test", output=[])
    assert provider_adapter.response("openai", doc, "test") == dict(
        raw="", revision="test", input_tokens=None, output_tokens=None)
    for bad in (dict(input_tokens=True), dict(input_tokens=-1), dict(input_tokens=3, output_tokens=4, total_tokens=6)):
        with pytest.raises(ValueError):
            provider_adapter.response("openai", dict(doc, usage=bad), "test")


def test_standalone_executable_and_raw_verification(tmp_path, monkeypatch):
    args = options(tmp_path, """
import json, sys
assert sys.flags.isolated and sys.argv[1:] == ["fixture", "r1"]
task = json.load(sys.stdin)
assert "answer" not in task and "group" not in task
record = dict(id=task["id"], value=0, verdict="abstain", witness=[])
print(json.dumps(dict(raw=json.dumps(record) if "kernel" in task else "invalid", revision="r1",
                      input_tokens=None, output_tokens=None)))
""")
    items = method_cases.cases(12)[:2]
    monkeypatch.setattr(method_cases, "cases", lambda seed: items)
    for arm in trials.ARMS:
        v2.export(items, tmp_path / (arm + ".jsonl"), arm)
    driver.run(args)
    summary = trials.compare(args.out, 12)
    assert summary["raw"]["failure_counts"] == {"invalid_output": 4}
    assert summary["raw"]["explicit_abstentions"] == 0
    assert summary["assisted"]["explicit_abstentions"] == 4
    assert summary["assisted"]["total_tokens"] is None and summary["assisted"]["usage_coverage"]["n"] == 0
    assert summary["assisted"]["grounded"]["n"] == summary["raw"]["grounded"]["n"] == 0
    path = args.out / "raw-0.jsonl"
    rows = list(v2.read(path))
    for index, change in [(0, {"config": dict(rows[0]["config"], runner="anything")}),
                          (1, {"error": "adapter_error"}), (1, {"error": None}),
                          (1, {"answer": dict(rows[1]["answer"], value=1)})]:
        edited = rows.copy()
        edited[index] = dict(edited[index], **change)
        path.write_bytes(b"".join(v2.encoded(row) + b"\n" for row in edited))
        with pytest.raises(ValueError):
            trials.compare(args.out, 12)
    with pytest.raises(FileExistsError):
        driver.run(args)
    args.adapter.write_bytes(b"")
    with pytest.raises(ValueError, match="digest"):
        driver.invoke(args, b"{}")
    raw = tmp_path / "raw.jsonl"
    raw.write_bytes(b"".join(raw.read_bytes().splitlines(keepends=True)[::-1]))
    with pytest.raises(ValueError, match="unpaired"):
        driver.packets(tmp_path)


@pytest.mark.parametrize("code,expected", [
    ("print('x' * 300000)", "adapter_oversize"),
    ("raise SystemExit(2)", "adapter_error"),
    ("print('{}')", "invalid_envelope"),
    ("import time; time.sleep(5)", "adapter_timeout"),
])
def test_host_transport_failures_are_accounted_for(tmp_path, code, expected):
    args = options(tmp_path, code)
    if expected == "adapter_timeout":
        args.timeout = 1
    assert driver.invoke(args, b"{}") == ("", None, None, expected)


def test_protocol_requires_revision_counters_and_only_local_witnesses():
    doc = dict(revision="r1", raw="{}", input_tokens=21, output_tokens=2)
    assert driver.envelope(v2.encoded(doc), "r1") == ("{}", 21, 2, None)
    for change in (dict(revision="r2"), dict(input_tokens=True), dict(output_tokens=-1), dict(secret="")):
        assert driver.envelope(v2.encoded(dict(doc, **change)), "r1")[-1] == "invalid_envelope"
    task = dict(id="a", rows=[dict(row="r")])
    answer = dict(driver.abstain(task), verdict="supported", witness=["r"])
    for raw in ('{"value":0,"value":1}', 'null', '{"id":NaN}', '[[]]' * 2000,
                *(driver.canonical(dict(answer, **update)).decode() for update in
                  [dict(value=True), dict(id="b"), dict(witness=["z"]), dict(witness=["r", "r"]),
                   dict(verdict="abstain")])):
        assert driver.parse(task, raw) == (driver.abstain(task), "invalid_output")
    assert driver.parse(task, v2.encoded(answer).decode()) == (answer, None)
