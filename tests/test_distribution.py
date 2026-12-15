"""No index, network, packaging tools or publication credentials needed."""

from io import BytesIO
import json
import tarfile
import zipfile

import pytest

from scripts import distribution as release

VERSION = "1.0.0"


def make_dist(folder, *, marker=release.NAME, module_version=VERSION, project_version=VERSION):
    folder.mkdir()
    sdist, wheel = release.paths(VERSION)
    prefix = "biomount-" + VERSION
    metadata = f"Name: biomount\nVersion: {VERSION}\n\n<!-- mcp-name: {marker} -->\n".encode()
    module = f'__version__ = "{module_version}"\n'.encode()
    with tarfile.open(folder / sdist, "w:gz") as source:
        project = f'[project]\nversion = "{project_version}"\n'.encode()
        for name, content in (("PKG-INFO", metadata), ("biomount/__init__.py", module), ("pyproject.toml", project)):
            info = tarfile.TarInfo(prefix + "/" + name)
            info.size = len(content)
            source.addfile(info, BytesIO(content))
    with zipfile.ZipFile(folder / wheel, "w") as binary:
        binary.writestr(f"{prefix}.dist-info/METADATA", metadata)
        binary.writestr("biomount/__init__.py", module)
        binary.writestr(f"{prefix}.dist-info/entry_points.txt",
                        "[console_scripts]\nbm = biomount.brief_cli:main\nbiomount = biomount.__main__:main\n"
                        "biomountd = biomount.daemon:main\n")
    return folder


def test_release_binds_both_channels_to_original_packages(tmp_path):
    dist = make_dist(tmp_path / "dist")
    out = tmp_path / "channels"
    built = release.build(out, VERSION, dist)
    assert release.verify(out, VERSION, built["manifest_sha256"]) == built
    server = json.loads((out / "server.json").read_bytes())
    package, = server["packages"]
    assert package["version"] == VERSION == server["version"]
    assert package["packageArguments"] == [
        {"type": "named", "name": "--mode", "value": "offline"}, {"type": "positional", "value": "serve"}]
    source = dist / "biomount-1.0.0.tar.gz"
    recipe = (out / release.RECIPE).read_text()
    assert release.sha256(source.read_bytes()) in recipe
    assert "noarch: python" in recipe and "@VERSION@" not in recipe
    for name, value in release.SCRIPTS.items():
        assert f"{name} = {value}" in recipe
    assert (out / "dist" / source.name).read_bytes() == source.read_bytes()
    with pytest.raises(ValueError, match="trusted digest"):
        release.verify(out, VERSION, "0" * 64)
    with pytest.raises(ValueError, match="destination"):
        release.build(out, VERSION, dist)
    (out / "server.json").write_text("{}")
    with pytest.raises(ValueError, match="checksum"):
        release.verify(out, VERSION)
    # A self-consistent replacement checksum cannot authorize new registry metadata.
    files = [p.relative_to(out).as_posix() for p in out.rglob("*") if p.is_file() and p.name != "SHA256SUMS"]
    (out / "SHA256SUMS").write_bytes(release.manifest(out, files))
    with pytest.raises(ValueError, match="server.json"):
        release.verify(out, VERSION)


@pytest.mark.parametrize("args,reason", [
    ({"module_version": "0.3.0.dev0"}, "runtime version"),
    ({"project_version": "0.3.0.dev0"}, "project version"),
    ({"marker": "io.github.other/biomount"}, "ownership marker"),
])
def test_reject_mislabelled_artifacts_before_install(tmp_path, args, reason):
    with pytest.raises(ValueError, match=reason):
        release.build(tmp_path / "out", VERSION, make_dist(tmp_path / "dist", **args))
    assert not (tmp_path / "out").exists()


def test_version_and_source_guards(tmp_path):
    for invalid in ("1.0", "../1.0.0", "01.0.0", "0.3.0.dev0"):
        with pytest.raises(ValueError, match="stable"):
            release.build(tmp_path / "out", invalid)
    dist = make_dist(tmp_path / "dist")
    (dist / "unexpected.whl").write_bytes(b"")
    with pytest.raises(ValueError, match="exactly"):
        release.build(tmp_path / "out", VERSION, dist)
    readme = (release.ROOT / "README.md").read_text(encoding="utf-8")
    assert readme.count(f"<!-- mcp-name: {release.NAME} -->") == 1


def test_export_standalone_action_pins_exact_reviewed_wheel(tmp_path):
    dist = tmp_path / "dist"
    make_dist(dist)
    root = tmp_path / "candidate"
    report = release.build(root, VERSION, dist)
    target = tmp_path / "standalone"
    result = release.stage_action(root, target, VERSION, report["manifest_sha256"])
    assert result["wheel_sha256"] == release.sha256((dist / release.paths(VERSION)[1]).read_bytes())
    assert (target / "wheel.sha256").read_text().strip() == result["wheel_sha256"]
    assert f'VERSION = "{VERSION}"' in (target / "run.py").read_text()
    assert set(p.name for p in target.iterdir()) == {"README.md", "action.yml", "LICENSE", "run.py", "wheel.sha256"}
    with pytest.raises(ValueError):
        release.stage_action(root, tmp_path / "wrong", VERSION, "a" * 64)
    with pytest.raises(ValueError):
        release.stage_action(root, target, VERSION)
