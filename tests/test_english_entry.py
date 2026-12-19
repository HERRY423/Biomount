"""Exercise the first commands and the English paths reachable from the README."""

from base64 import b64decode
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from urllib.parse import unquote, urlsplit

import pytest

from biomount import claim_dsl, claim_signing, watch_demo
from scripts import check_surface, signed_demo

ROOT = Path(__file__).resolve().parents[1]
README = (ROOT / "README.md").read_text(encoding="utf-8")
HAN = re.compile(r"[\u3400-\u9fff]")
SWITCH = re.compile(r"\[中文[^\]]*\]\((?:docs/)?zh/manual\.md(?:#[^)]*)?\)")


def test_no_silent_language_switch_or_broken_local_links():
    pending = [ROOT / "README.md"]
    seen = set()
    while pending:
        page = pending.pop()
        if page in seen:
            continue
        seen.add(page)
        raw = page.read_text(encoding="utf-8")
        assert not HAN.search(SWITCH.sub("", raw)), page
        raw = re.sub(r"(```|~~~).*?\1", "", raw, flags=re.S)
        for label, url in re.findall(r"\[([^\]]*)\]\(([^)]+)\)", raw):
            ref = urlsplit(url)
            if ref.scheme or ref.netloc:
                continue
            target = (page.parent / unquote(ref.path)).resolve() if ref.path else page
            assert target.is_relative_to(ROOT) and target.exists(), (page, url)
            if target.is_dir():
                target = target / "README.md"
            if target.suffix not in (".md", ".html", ".cff") or not target.is_file():
                continue
            if ref.fragment and target.suffix == ".md":
                headers = re.findall(r"^#+ (.+?)$", target.read_text(encoding="utf-8"), re.M)
                anchors = {re.sub(r"[^\w -]", "", h.lower()).replace(" ", "-") for h in headers}
                assert unquote(ref.fragment) in anchors, (page, url)
            if target == ROOT / "docs/zh/manual.md":
                assert "中文" in label or "Chinese" in label
            elif "(Chinese)" in label:
                assert HAN.search(target.read_text(encoding="utf-8")), (page, url)
            elif target.suffix == ".md":
                pending.append(target)
            else:
                assert not HAN.search(target.read_text(encoding="utf-8")), (page, url)
    for name in ("quickstart", "verified-handoff", "demo/README", "report-compiler-v2", "sdk", "mcp-agent", "claim-language"):
        assert ROOT / f"docs/{name}.md" in seen


def _run(tmp_path, args, stdin="", *, entry="biomount"):
    env = dict(os.environ, PYTHONPATH=str(ROOT), BIOMOUNT_DATA_DIR=str(tmp_path / "data"),
               BIOMOUNT_CACHE_DIR=str(tmp_path / "cache"), BIOMOUNT_MODE="offline", PYTHONIOENCODING="utf-8")
    env.pop("BIOMOUNT_LANG", None)
    return subprocess.run([sys.executable, "-m", entry, *args], cwd=tmp_path, env=env, input=stdin,
                          capture_output=True, encoding="utf-8", timeout=60, check=True).stdout


def test_first_checkout_command(tmp_path):
    first = re.search(r"```sh\n(.*?)\n```", README, re.S)[1]
    assert first == "python -m biomount watch --demo --text --html review.html"
    output = _run(tmp_path, first.split()[3:])
    assert "3 matches" in output and "4 uncovered" in output
    page = (tmp_path / "review.html").read_text(encoding="utf-8")
    assert "Historical exercise" in page and "No artifact signature" in page
    assert not HAN.search(page + output)


def test_quickstart_rules_match_the_replayed_study():
    guide = (ROOT / "docs/quickstart.md").read_text(encoding="utf-8")
    source = re.search(r"<<'RULES'\n(.*?)\nRULES", guide, re.S)[1]
    from biomount import claims
    rules = claims.predicates(claim_dsl.compile_rules(source))
    pinned = json.loads((ROOT / "examples/public-drift/decision-rules.json").read_bytes())
    assert list(rules.values()) == [rule["all"] for rule in pinned["claims"]]
    status, = (row for row in watch_demo.run()["findings"]
               if row["field"] == "clinvar.review_status" and row["state"] == "match")
    assert (status["before"], status["after"]) == (1, 2)
    for (name, terms), expected in zip(rules.items(), ("now_false", "still_holds")):
        condition, = terms
        assert status["record"] == condition["record"]
        assert f"VCV{condition['variation_id']:09d}" in status["keys"]
        assert f"| `{name}` | `{expected}` |" in guide


def test_mcp_setup_returns_promised_record(tmp_path):
    assert "docs/mcp-agent.md#connect-an-mcp-client" in README
    guide = (ROOT / "docs/mcp-agent.md").read_text(encoding="utf-8")
    config = json.loads(re.search(r"```json\n(.*?)\n```", guide, re.S)[1])["mcpServers"]["biomount"]
    assert config == {"command": "bm", "args": ["--mode", "offline", "serve"]}
    assert "claude mcp add --transport stdio biomount -- bm --mode offline serve" in guide
    messages = [
        {"id": 1, "method": "initialize", "params": {"protocolVersion": "2025-11-25", "capabilities": {},
                                                     "clientInfo": {"name": "readme", "version": "1"}}},
        {"method": "notifications/initialized"},
        {"id": 2, "method": "tools/call",
         "params": json.loads(re.findall(r"```json\n(.*?)\n```", guide, re.S)[1])},
    ]
    incoming = "".join(json.dumps(dict(m, jsonrpc="2.0")) + "\n" for m in messages)
    response = _run(tmp_path, config["args"], incoming, entry="biomount.brief_cli")
    result = {m["id"]: m["result"] for m in map(json.loads, response.splitlines())}[2]["structuredContent"]
    record, = result["results"]
    assert record["symbol"] == "HBB" and record["entrez_id"] == 3043


def test_signed_example_is_offline_and_reproducible(tmp_path):
    folder = ROOT / "docs/demo"
    raw = (folder / "review.html").read_bytes()
    assert sha256(raw).hexdigest() in (folder / "README.md").read_text(encoding="utf-8")
    assert b"PRIVATE KEY" not in raw and b"connect-src 'none'" in raw and b'id="practice"' in raw
    archive = json.loads(re.search(rb'<div hidden id="archive">(.*?)</div>', raw)[1])
    body = b64decode(archive["files"]["audit.json"], validate=True)
    sig = b64decode(archive["files"]["audit.sig"], validate=True)
    key = archive["practice_key"]
    assert re.fullmatch(r"ssh-ed25519 [a-zA-Z0-9+/]{68} biomount-practice", key)
    doc = json.loads(body)
    # An older signing run can pin a different scanner version. All outcomes,
    # coverage, provenance and records must still match the bundled exercise.
    replay = watch_demo.run()
    assert dict(replay, software_sha256=doc["software_sha256"], audit_id=doc["audit_id"]) == doc
    assert signed_demo.render(doc, key, sig) == raw
    if not shutil.which("ssh-keygen"):
        pytest.skip("OpenSSH is needed to verify the detached signature")
    trust = tmp_path / "signers"
    trust.write_text(f"{signed_demo.PRINCIPAL} {key}\n", encoding="ascii")
    claim_signing.verify("watch", body, signed_demo.PRINCIPAL, trust, sig)
    with pytest.raises(ValueError):
        claim_signing.verify("watch", body + b" ", signed_demo.PRINCIPAL, trust, sig)


def test_review_notes_stay_out_of_user_documentation():
    docs = ROOT / "docs"
    for path in docs.glob("*.md"):
        assert not path.name.startswith(("round4-", "strategy-", "blue-ocean", "positioning-pilot", "product-pillars"))
        assert not HAN.search(SWITCH.sub("", path.read_text(encoding="utf-8"))), path
    # Moving the Chinese manuals and review notes must preserve their links.
    for folder in ("internal", "zh"):
        for page in (docs / folder).glob("*.md"):
            for url in re.findall(r"\]\(([^)]+)\)", page.read_text(encoding="utf-8")):
                ref = urlsplit(url)
                if ref.scheme or ref.netloc:
                    continue
                target = (page.parent / unquote(ref.path)).resolve()
                assert target.is_relative_to(ROOT) and target.exists(), (page, url)


def test_only_unchanged_historical_prose_can_move(monkeypatch, tmp_path):
    old, new = "docs/strategy.md", "docs/internal/strategy.md"
    baseline = "原有审阅记录及复核方法 [link](quickstart.md#first)"
    moved = baseline.replace("quickstart.md", "../quickstart.md")
    path = tmp_path / new
    path.parent.mkdir(parents=True)
    path.write_text(moved, encoding="utf-8")
    monkeypatch.setattr(check_surface, "ROOT", tmp_path)
    monkeypatch.setattr(check_surface, "git", lambda *_: baseline.encode())
    check_surface.check_new_docs("base", {old}, [new])
    for original, files, content in (
        (set(), [new], moved),
        ({old}, [old, new], moved),
        ({old}, [new], moved.replace("#first", "#another")),
        ({old}, [new], moved + " new content"),
    ):
        path.write_text(content, encoding="utf-8")
        with pytest.raises(SystemExit, match="Keep new documentation in English"):
            check_surface.check_new_docs("base", original, files)
