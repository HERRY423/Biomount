"""Review candidate channels offline without installing an input wheel or running a formula."""

import subprocess
import sys

import pytest

from scripts import distribution, stage_channels as channels
from test_distribution import VERSION, make_dist


@pytest.fixture
def candidate(tmp_path):
    release = tmp_path / "release"
    digest = distribution.build(release, VERSION, make_dist(tmp_path / "in"))["manifest_sha256"]
    return release, tmp_path / "channels", digest


def test_channels_bind_release_and_base(candidate, tmp_path):
    release, root, pin = candidate
    report = channels.stage(release, root, VERSION, pin)
    assert channels.stage(release, root, VERSION, pin, verify=True) == {**report, "replayed": True}
    assert (root / "release.sha256").read_text().strip() == pin
    assert report["channels_manifest_sha256"] == distribution.sha256((root / "SHA256SUMS").read_bytes())
    source, wheel = (release / "dist" / name for name in distribution.paths(VERSION))
    formula = (root / channels.FORMULA).read_text()
    assert source.name in formula and distribution.sha256(source.read_bytes()) in formula
    assert "virtualenv_install_with_resources" in formula and "VCV000598618" in formula
    docker = (root / channels.DOCKERFILE).read_text()
    assert docker.splitlines()[0] == (distribution.ROOT / "tests/native-ci/Dockerfile").read_text().splitlines()[0]
    assert (root / "biocontainers" / wheel.name).read_bytes() == wheel.read_bytes()
    assert distribution.sha256(wheel.read_bytes()) in docker
    assert "--no-index --no-deps" in docker and "USER 65532:65532" in docker
    assert "ENTRYPOINT" not in docker and "COPY ." not in docker
    cmd = [sys.executable, str(distribution.ROOT / "scripts/stage_channels.py"), str(release),
           "--version", VERSION, "--expect", pin]
    other = tmp_path / "second"
    subprocess.run([*cmd, "--out", str(other)], check=True, cwd=tmp_path)
    subprocess.run([*cmd, "--verify", str(other)], check=True, cwd=tmp_path)
    assert (other / "SHA256SUMS").read_bytes() == (root / "SHA256SUMS").read_bytes()


def test_wrong_or_replaced_input_cannot_stage(candidate, monkeypatch):
    release, root, pin = candidate
    for bad in (None, "f" * 64):
        with pytest.raises(ValueError, match="trusted"):
            channels.stage(release, root, VERSION, bad)
    with pytest.raises(ValueError, match="destination"):
        channels.stage(release, release / "nested", VERSION, pin)
    verify = distribution.verify

    def change(*args):
        verified = verify(*args)
        (release / "dist" / distribution.paths(VERSION)[1]).write_bytes(b"replacement")
        return verified

    monkeypatch.setattr(distribution, "verify", change)
    with pytest.raises(ValueError, match="wheel changed"):
        channels.stage(release, root, VERSION, pin)
    assert not root.exists()


def test_reject_relabelled_hidden_and_modified_outputs(candidate):
    release, root, pin = candidate
    channels.stage(release, root, VERSION, pin)
    with pytest.raises(ValueError, match="destination"):
        channels.stage(release, root, VERSION, pin)
    (root / ".hidden").mkdir()
    with pytest.raises(ValueError, match="unexpected"):
        channels.stage(release, root, VERSION, pin, verify=True)
    (root / ".hidden").rmdir()
    (root / channels.FORMULA).write_bytes(b"unreviewed bytes")
    names = [path.relative_to(root).as_posix() for path in root.rglob("*")
             if path.is_file() and path.name != "SHA256SUMS"]
    (root / "SHA256SUMS").write_bytes(distribution.manifest(root, names))
    with pytest.raises(ValueError, match="differ"):
        channels.stage(release, root, VERSION, pin, verify=True)
