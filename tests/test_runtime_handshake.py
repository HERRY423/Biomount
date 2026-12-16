"""An external checkout or unexpected binary cannot silently turn off a requested feature."""

import json
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

import pytest

from biomount import mount


@pytest.mark.parametrize("field,value", [
    ("protocol", 2), ("protocol", True), ("upstream", "main"), ("binary", "mcpfs"),
    ("features", [*mount._BASE, "control", "dynamic", "observation", "verified_backing"]),
    ("features", []), ("features", list(mount._BASE)), ("features", "all"), ("features", [{}]),
])
def test_probe_requires_selected_capabilities(monkeypatch, tmp_path, field, value):
    opts = SimpleNamespace(dynamic=True, observe=True, ctl_sock="/private/a", backing_socket="/private/b")
    doc = {"binary": "mcpfs-fusefs", "upstream": mount._RUNTIME_PIN, "protocol": 1,
           "features": [*mount._BASE, "observation", "verified_backing", "dynamic", "control",
                        "verified_lru", "typed_templates", "audit_stream", "control_bearer", "control_backpressure",
                        "multi_backing"]}

    def probe(command, **kw):
        assert command == ["/private/host", "--capabilities-json"]
        assert set(kw["env"]) == {"PATH", "LANG"}
        assert kw["timeout"] <= 10
        return SimpleNamespace(returncode=0, stdout=json.dumps(doc).encode())

    monkeypatch.setattr(subprocess, "run", probe)
    mount._require_runtime("/private/host", opts)
    opts.named_core = True
    with pytest.raises(ValueError, match="incompatible"):
        mount._require_runtime("/private/host", opts)
    doc["features"].append("named_core")
    mount._require_runtime("/private/host", opts)
    doc["features"].remove("multi_backing")
    with pytest.raises(ValueError, match="incompatible"):
        mount._require_runtime("/private/host", opts)
    doc["features"].append("multi_backing")
    doc[field] = value
    with pytest.raises(ValueError, match="incompatible"):
        mount._require_runtime("/private/host", opts)


def test_old_binary_refused_before_creation(tmp_path, monkeypatch):
    monkeypatch.setenv("MCPFS_FUSEFS", sys.executable)
    monkeypatch.delenv("BIOMOUNT_PROJECT", raising=False)
    monkeypatch.delenv("BIOMOUNT_SNAPSHOT", raising=False)
    target = tmp_path / "not-created"
    with pytest.raises(ValueError, match="incompatible"):
        mount.run([str(target), "--observe"], [])
    assert not target.exists()


@pytest.mark.skipif(sys.platform != "linux", reason="Linux runtime")
def test_installer_rejects_unreviewed_source(tmp_path):
    installer = Path(__file__).resolve().parents[1] / "scripts/install_mcpfs.sh"
    result = subprocess.run(["/bin/bash", installer], cwd=tmp_path, env={"MCPFS_REF": "main"}, capture_output=True)
    assert result.returncode == 2 and b"cannot override" in result.stderr and not list(tmp_path.iterdir())
