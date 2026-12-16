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

from biomount import claim_signing, watch_demo
from scripts import signed_demo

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
    for name in ("quickstart", "verified-handoff", "demo/README", "report-compiler-v2", "sdk"):
        assert ROOT / f"docs/{name}.md" in seen


def _run(tmp_path, args, stdin=""):
    env = dict(os.environ, PYTHONPATH=str(ROOT), BIOMOUNT_DATA_DIR=str(tmp_path / "data"),
               BIOMOUNT_CACHE_DIR=str(tmp_path / "cache"), BIOMOUNT_MODE="offline", PYTHONIOENCODING="utf-8")
    env.pop("BIOMOUNT_LANG", None)
    return subprocess.run([sys.executable, "-m", "biomount", *args], cwd=tmp_path, env=env, input=stdin,
                          capture_output=True, encoding="utf-8", timeout=60, check=True).stdout


def test_first_checkout_command(tmp_path):
    first = re.search(r"```sh\n(.*?)\n```", README, re.S)[1]
    assert first == "python -m biomount watch --demo --text --html review.html"
    output = _run(tmp_path, first.split()[3:])
    assert "3 matches" in output and "4 uncovered" in output
    page = (tmp_path / "review.html").read_text(encoding="utf-8")
    assert "Historical exercise" in page and "No artifact signature" in page
    assert not HAN.search(page + output)


def test_mcp_setup_returns_promised_record(tmp_path):
    config = json.loads(re.search(r"```json\n(.*?)\n```", README, re.S)[1])["mcpServers"]["biomount"]
    assert config == {"command": "biomount", "args": ["--mode", "offline", "serve"]}
    assert "claude mcp add --transport stdio biomount -- biomount --mode offline serve" in README
    messages = [
        {"id": 1, "method": "initialize", "params": {"protocolVersion": "2025-11-25", "capabilities": {},
                                                     "clientInfo": {"name": "readme", "version": "1"}}},
        {"method": "notifications/initialized"},
        {"id": 2, "method": "tools/call", "params": {"name": "gene_lookup", "arguments": {"gene": "HBB"}}},
    ]
    response = _run(tmp_path, config["args"], "".join(json.dumps(dict(m, jsonrpc="2.0")) + "\n" for m in messages))
    result = {m["id"]: m["result"] for m in map(json.loads, response.splitlines())}[2]["structuredContent"]
    assert result["symbol"] == "HBB" and result["entrez_id"] == 3043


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
