"""An install must replay historical expectations before writing a rule graph."""

from hashlib import sha256
import json
from pathlib import Path
import shutil

import pytest

from biomount import claim_packs, claim_v3, evaluate_claims, study
from biomount.brief_cli import main
from biomount.projects import json_bytes

PACKS = Path(__file__).resolve().parents[1] / "packs"
NAME = "clinvar/review-stars"
PIN = "e9301dd731a861947c3fd210c94ec732858ce977c4fd5a9795fec53d826050da"


@pytest.fixture
def registry(tmp_path):
    return Path(shutil.copytree(PACKS, tmp_path / "packs")) / "registry.json"


def test_cli_lint_install_and_replay(registry, tmp_path, capsys):
    args = [NAME, "--sha256", PIN, "--registry", str(registry)]
    assert main(["pack", "lint", *args]) == 0
    linted = json.loads(capsys.readouterr().out)
    assert linted["replayed"] == {"below-two": "now_false", "at-least-one": "still_holds"}
    study.init_pair(tmp_path / "pair")
    rules = tmp_path / "rules.json"
    install = ["pack", "install", *args, "--fixture", str(tmp_path / "pair"), "--out", str(rules)]
    assert main(install) == 0
    assert json.loads(capsys.readouterr().out) == {**linted, "installed": True}
    assert claim_v3.parse(rules.read_bytes())["format"] == claim_v3.FORMAT
    assert sha256(rules.read_bytes()).hexdigest() == linted["rules_sha256"]
    doc = evaluate_claims(rules, baseline=tmp_path / "pair/baseline", current=tmp_path / "pair/current")
    assert {c["id"]: c["status"] for c in doc["claims"]} == linted["replayed"]
    assert main(install) == 2
    assert sha256(rules.read_bytes()).hexdigest() == linted["rules_sha256"]
    (tmp_path / "pair/current/intruder").write_text("unlisted")
    with pytest.raises(ValueError, match="unlisted"):
        claim_packs.check(NAME, registry, fixture=tmp_path / "pair")


def test_independent_pin_and_deprecation(registry, tmp_path):
    data = json.loads(registry.read_bytes())
    with pytest.raises(ValueError, match="digest"):
        claim_packs.check(NAME, registry, sha256="f" * 64)
    data[NAME]["deprecated"] = True
    registry.write_bytes(json_bytes(data))
    assert claim_packs.check(NAME, registry)["deprecated"]
    with pytest.raises(ValueError, match="deprecated"):
        claim_packs.check(NAME, registry, out=tmp_path / "rules")
    assert not (tmp_path / "rules").exists()


@pytest.mark.parametrize("change", ["pin", "expected", "field", "maintainer", "cycle", "alias", "v2",
                                   "snapshot", "version", "script"])
def test_even_local_packs_are_untrusted(registry, tmp_path, change):
    path = registry.parent / NAME / "1.0.0.json"
    pack = json.loads(path.read_bytes())
    data = json.loads(registry.read_bytes())
    if change == "expected":
        pack["expected"]["below-two"] = "still_holds"
    elif change == "field":
        pack["fields"].append("clinvar.classification")
    elif change == "maintainer":
        pack["maintainers"].append(pack["maintainers"][0].lower())
    elif change == "cycle":
        pack["graph"]["nodes"]["low"] = {"not": "low"}
    elif change == "alias":
        data["../review-stars"] = data[NAME]
    elif change == "v2":
        pack["graph"]["format"] = "biomount.claim.v2"
    elif change == "snapshot":
        pack["snapshots"].reverse()
    elif change == "version":
        pack["version"] = "0.1.0"
    elif change == "script":
        pack["script"] = "ignored?"
    raw = json_bytes(pack)
    path.write_bytes(raw)
    if change != "pin":
        data[NAME]["sha256"] = sha256(raw).hexdigest()
    registry.write_bytes(json_bytes(data))
    with pytest.raises(ValueError):
        claim_packs.check(NAME, registry, out=tmp_path / "rules")
    assert not (tmp_path / "rules").exists()


def test_reject_duplicate_registry_entries(registry):
    registry.write_bytes(b'{"a/b": {}, "a/b": {}}')
    with pytest.raises(ValueError, match="duplicate"):
        claim_packs.check(NAME, registry)
