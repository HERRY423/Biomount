"""Keep optional analysis and network integrations off the verification path."""

import json
import os
from pathlib import Path
import subprocess
import sys

from benchmarks.report_adversarial import hybrid
from biomount import workspace

ROOT = Path(__file__).resolve().parents[1]


def _run(tmp_path, code, *args):
    env = {k: v for k, v in os.environ.items() if not k.startswith("BIOMOUNT_")}
    env.update(BIOMOUNT_MODE="offline", BIOMOUNT_DATA_DIR=str(tmp_path / "data"),
               BIOMOUNT_CACHE_DIR=str(tmp_path / "cache"))
    subprocess.run([sys.executable, "-c", code, *args], cwd=ROOT, env=env, check=True, timeout=45)


def test_watch_claim_and_workspace_without_analysis_backends(tmp_path):
    source = hybrid(tmp_path)
    comparison = tmp_path / "comparison"
    workspace.build(source, source, comparison)
    rules = tmp_path / "review.claim"
    rules.write_text("claim reviewed: clinvar.review_stars(VCV000018088, gene=APP) >= 2.", encoding="utf-8")
    _run(tmp_path, """
import sys
from types import SimpleNamespace
from biomount.brief_cli import main
assert main(["watch", "--demo", "--text"]) == 0
assert main(["data", "list"]) == 0
assert "biomount.local.literature" not in sys.modules
view, rules, out = sys.argv[1:]
assert main(["claim", "--workspace", view, "--rules", rules, "--out", out]) == 0
from biomount import server, verification_tools
scope = verification_tools.open_workspace(SimpleNamespace(workspace=view, report_rules=rules, watch_observatory=None))
def call(name, **args):
    return server.handle("tools/call", dict(name=name, arguments=args), [None], snapshot=scope)["structuredContent"]
assert call("evaluate_claims")["summary"]["still_holds"] == 1
assert call("verify_report", template=call("report_template")["template"])["report_id"]
blocked = ("rna", "spatial", "local.rna", "local.spatial", "local.tenx", "local.inciteful_capture",
           "experimental", "peer_", "sandbox", "badges", "literature_queries")
unwanted = [m for m in sys.modules if m.startswith("biomount.") and m[9:].startswith(blocked)]
assert not unwanted, unwanted
""", comparison, rules, tmp_path / "proof")


def test_literature_contract_delays_adapter_until_paper_lookup(tmp_path, upstream):
    paper = json.loads(upstream("crossref-glia1.json").read_bytes())["message"]["items"][0]["DOI"]
    _run(tmp_path, """
import sys
from biomount import tools
def schema(name):
    return tools.TOOLS[name].schema()["inputSchema"]["properties"]
formats = schema("literature_export")["format"]["enum"]
views = schema("literature_network")["analysis"]["enum"]
assert "biomount.local.literature" not in sys.modules
doi = sys.argv[1]
assert tools._paper_arg("https://doi.org/" + doi.upper()) == doi
from biomount.local import literature
assert formats == list(literature.MIME)
assert views == list(literature.VIEWS)
""", paper)
