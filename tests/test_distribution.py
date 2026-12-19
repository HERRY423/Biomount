"""No index, network, packaging tools or publication credentials needed."""

from io import BytesIO
import json
import tarfile
import zipfile

import pytest

from scripts import distribution as release

VERSION = "1.0.0"


def test_packaged_radar_binds_runtime_pins_data_and_license():
    def read(path):
        return (release.ROOT / path).read_bytes()
    release.check_radar(read)
    for name in ["radar.idx", "radar.json", "radar.blocks", "trusted_root.json",
                 "test-datasets-LICENSE", "deseq2.results.tsv", "nf-core-diagnostics.tsv", "nf-core-family.txt"]:
        with pytest.raises(ValueError):
            release.check_radar(lambda path: read(path) + (b" " if path.endswith(name) else b""))


def test_all_packaged_examples_and_licenses_are_pinned():
    def read(path):
        return (release.ROOT / path).read_bytes()
    release.check_controls(read)
    for file in (release.ROOT / "biomount/data/pack-controls").iterdir():
        with pytest.raises(ValueError):
            release.check_controls(lambda path: read(path) + (b" " if path.endswith("/" + file.name) else b""))


def test_parser_change_requires_a_changed_sample_test(tmp_path, monkeypatch):
    from scripts import check_surface as guard

    parser = "biomount/reference.py"
    test = "tests/test_input.py"
    old_test = b'def test_input(upstream):\n    assert upstream("old").is_file()\n'
    files = [parser, test]
    prior = {parser: b"old", test: old_test}

    def git(op, *args):
        if op == "show":
            return prior[args[0].split(":", 1)[1]]
        return "\n".join(files).encode()

    monkeypatch.setattr(guard, "git", git)
    monkeypatch.setattr(guard, "ROOT", tmp_path)
    for name in files:
        (tmp_path / name).parent.mkdir()
    (tmp_path / parser).write_bytes(b"changed")
    for unchanged in (old_test, old_test + b"# upstream('new')\n", old_test + b"def test_other(): pass\n",
                      old_test.replace(b"test_input", b"test_renamed"),
                      old_test.replace(b"    assert", b'    """Reworded."""\n    assert')):
        (tmp_path / test).write_bytes(unchanged)
        with pytest.raises(SystemExit, match="upstream sample"):
            guard.compare("base", files)
    # Moving an existing test to a new file should not count as new evidence.
    copied = "tests/test_renamed.py"
    (tmp_path / copied).write_bytes(old_test)
    with pytest.raises(SystemExit, match="upstream sample"):
        guard.compare("base", [*files, copied])
    for adapter in ("biomount/local/pubmed.py", "biomount/_catalog/assemblies.py",
                    "biomount/_feeds/new_provider.py", "scripts/new_adapter.py",
                    "biomount/local/vep_worker.pl", "scripts/parsers/next.py"):
        path = tmp_path / adapter
        path.parent.mkdir(exist_ok=True, parents=True)
        path.write_bytes(b"reader")
        with pytest.raises(SystemExit, match="upstream sample"):
            guard.compare("base", [test, adapter])
    (tmp_path / test).write_bytes(old_test.replace(b"old", b"new"))
    guard.compare("base", files)


def test_fixture_coverage_checks_each_test_and_digest():
    from xml.etree import ElementTree as xml
    from scripts import check_surface as guard

    def case(name, sha):
        node = xml.Element("testcase", classname="tests.test_input", name=name)
        xml.SubElement(xml.SubElement(node, "properties"), "property", name="upstream_sha256", value=sha)
        return node

    tests = ["tests/test_input.py::test_vcf", "tests/test_input.py::test_trace"]
    a, b = "ab" * 32, "cd" * 32
    one, two = case("test_vcf[A]", a), case("test_trace", b)
    guard.verify_cases(tests, [one, case("test_vcf[B]", a), two], {a, b})
    for cases in ([one, case("test_vcf[B]", b)], [one, case("test_trace", a)],
                  [one, case("test_trace", "unknown")]):
        with pytest.raises(SystemExit):
            guard.verify_cases(tests, cases, {a, b})
    xml.SubElement(two, "skipped")
    with pytest.raises(SystemExit):
        guard.verify_cases(tests, [one, two], {a, b})


def test_local_build_normalizes_owner_mode_and_time_without_changing_payload(tmp_path):
    sdist, wheel = release.paths(VERSION)
    data = b"the same file\n"
    archives = []
    for uid, mode in ((1, 0o600), (2, 0o644)):
        dist = tmp_path / str(uid)
        dist.mkdir()
        with tarfile.open(dist / sdist, "w:gz") as tar:
            f = tarfile.TarInfo("package/module.py")
            f.uid, f.mode, f.mtime, f.size = uid, mode, uid + 1, len(data)
            tar.addfile(f, BytesIO(data))
        with zipfile.ZipFile(dist / wheel, "w") as binary:
            entry = zipfile.ZipInfo("module.py", (2020 + uid, 1, 1, 0, 0, 0))
            entry.external_attr = mode << 16
            binary.writestr(entry, data)
        release._stable_headers(tmp_path, dist, VERSION, 315532800)
        with tarfile.open(dist / sdist) as tar, zipfile.ZipFile(dist / wheel) as binary:
            assert tar.extractfile("package/module.py").read() == binary.read("module.py") == data
        archives.append(release.manifest(dist, [sdist, wheel]))
    assert archives[0] == archives[1]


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
    for flags, receipt in [("", "long-window.json"), (" --clinvar-from 2026-11", "month.json")]:
        assert f"bm --mode offline radar --demo{flags} --out {receipt}" in recipe
        assert f"biomount --mode offline radar --demo{flags} --check {receipt}" in recipe
    assert "bm --mode offline pack list" in recipe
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
