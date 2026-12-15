"""Build or verify one local Biomount release set, without publishing anything."""

import argparse
import configparser
from email.parser import BytesParser
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
TEMPLATES = ROOT / "distribution"
NAME = "io.github.HERRY423/biomount"
SCRIPTS = {"biomount": "biomount.__main__:main", "bm": "biomount.brief_cli:main"}
RECIPE = "recipes/biomount/meta.yaml"


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def paths(version):
    if not re.fullmatch(r"(?:0|[1-9][0-9]*)(?:\.(?:0|[1-9][0-9]*)){2}", version):
        raise ValueError("expected a stable X.Y.Z version")
    return f"biomount-{version}.tar.gz", f"biomount-{version}-py3-none-any.whl"


def channels(version, source_digest):
    server = json.loads((TEMPLATES / "server.json").read_bytes())
    package, = server["packages"]
    if (server["name"] != NAME or package["identifier"] != "biomount" or package["registryType"] != "pypi"
            or package["transport"] != {"type": "stdio"} or server["version"] != package["version"]):
        raise ValueError("inconsistent MCP Registry metadata")
    server["version"] = package["version"] = version
    recipe = (TEMPLATES / "bioconda/meta.yaml.in").read_text(encoding="utf-8")
    recipe = recipe.replace("@VERSION@", version).replace("@SDIST_SHA256@", source_digest)
    if source_digest not in recipe or version not in recipe:
        raise ValueError("Bioconda recipe must pin the sdist digest and version")
    return {"server.json": (json.dumps(server, indent=2) + "\n").encode(), RECIPE: recipe.encode()}


def check_metadata(raw, version):
    metadata = BytesParser().parsebytes(raw)
    if metadata["Name"] != "biomount" or metadata["Version"] != version:
        raise ValueError("incorrect Python package name or version")
    if f"<!-- mcp-name: {NAME} -->" not in metadata.get_payload(decode=True).decode().splitlines():
        raise ValueError("missing MCP ownership marker in the PyPI description")


def check_packages(source, wheel, version):
    """Inspect local artifacts as data. Do not extract or import an incoming release."""
    prefix = f"biomount-{version}"
    with zipfile.ZipFile(wheel) as binary, tarfile.open(source, "r:gz") as archive:
        check_metadata(binary.read(f"{prefix}.dist-info/METADATA"), version)
        check_metadata(archive.extractfile(f"{prefix}/PKG-INFO").read(), version)
        project = archive.extractfile(f"{prefix}/pyproject.toml").read().decode()
        if f'version = "{version}"' not in project.splitlines():
            raise ValueError("sdist project version mismatch")
        entry = configparser.ConfigParser(interpolation=None)
        entry.read_string(binary.read(f"{prefix}.dist-info/entry_points.txt").decode())
        if dict(entry["console_scripts"]) != SCRIPTS:
            raise ValueError("unexpected wheel entry points")
        # Compare all runtime files, including packaged non-Python assets.
        runtime = {p for p in binary.namelist() if p.startswith("biomount/") and not p.endswith("/")}
        members = {m.name[len(prefix)+1:]: m for m in archive if m.name.startswith(prefix + "/biomount/")
                   and m.isfile()}
        if runtime != set(members) or any(
                binary.read(p) != archive.extractfile(members[p]).read() for p in runtime):
            raise ValueError("wheel and sdist contain different runtime files")
        if f'__version__ = "{version}"' not in binary.read("biomount/__init__.py").decode().splitlines():
            raise ValueError("runtime version mismatch")


def manifest(folder, files):
    return "".join(f"{sha256((folder / name).read_bytes())}  {name}\n" for name in sorted(files)).encode()


def verify(folder, version, expected=None):
    sdist, wheel = paths(version)
    files = {"dist/" + sdist, "dist/" + wheel, RECIPE, "server.json"}
    actual = set()
    for path in folder.rglob("*"):
        if path.is_symlink() or not (path.is_dir() or path.is_file()):
            raise ValueError("expected regular distribution files")
        if path.is_file():
            actual.add(path.relative_to(folder).as_posix())
    if folder.is_symlink() or actual != files | {"SHA256SUMS"}:
        raise ValueError("missing, linked or unexpected distribution files")
    sums = (folder / "SHA256SUMS").read_bytes()
    if expected is not None and expected != sha256(sums):
        raise ValueError("release manifest differs from trusted digest")
    if sums != manifest(folder, files):
        raise ValueError("distribution checksum mismatch")
    source = folder / "dist" / sdist
    for name, data in channels(version, sha256(source.read_bytes())).items():
        if (folder / name).read_bytes() != data:
            raise ValueError(f"release metadata differs from expected {name}")
    check_packages(source, folder / "dist" / wheel, version)
    return {"version": version, "manifest_sha256": sha256(sums), "directory": str(folder.resolve())}


def build_python(work, dist, version):
    """Change both version declarations in a disposable source copy only."""
    source = work / "source"
    source.mkdir()
    for name in ("LICENSE", "NOTICE", "README.md", "pyproject.toml"):
        shutil.copyfile(ROOT / name, source / name)
    shutil.copytree(ROOT / "biomount", source / "biomount", ignore=shutil.ignore_patterns("__pycache__", ".*"))
    original = set()
    for name, key in (("pyproject.toml", "version"), ("biomount/__init__.py", "__version__")):
        path = source / name
        text = path.read_text(encoding="utf-8")
        match, = re.finditer(rf'^{key} = "([^"]+)"$', text, re.MULTILINE)
        original.add(match.group(1))
        path.write_text(text[:match.start(1)] + version + text[match.end(1):], encoding="utf-8")
    if len(original) != 1:
        raise ValueError("source versions differ")
    env = {**os.environ, "PIP_NO_INDEX": "1", "PIP_DISABLE_PIP_VERSION_CHECK": "1"}
    subprocess.run([sys.executable, "-m", "build", "--no-isolation", "--outdir", dist],
                   cwd=source, env=env, check=True, stdout=sys.stderr)
    subprocess.run([sys.executable, "-m", "twine", "check", "--strict", *sorted(dist.iterdir())],
                   cwd=source, env=env, check=True, stdout=sys.stderr)


def build(out, version, from_dist=None):
    sdist, wheel = paths(version)
    if out.exists() or out.is_symlink():
        raise ValueError("choose a new destination for the release")
    target = out.resolve()
    if ROOT / "biomount" in target.parents:
        raise ValueError("build outside the Python package tree")
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
        folder = Path(tmp) / "release"
        dist = folder / "dist"
        dist.mkdir(parents=True)
        if from_dist is None:
            build_python(Path(tmp), dist, version)
        else:
            if {f.name for f in from_dist.iterdir()} != {sdist, wheel}:
                raise ValueError("expected exactly the tagged sdist and wheel")
            for name in (sdist, wheel):
                if (from_dist / name).is_symlink() or not (from_dist / name).is_file():
                    raise ValueError("expected regular distribution files")
                shutil.copyfile(from_dist / name, dist / name)
        metadata = channels(version, sha256((dist / sdist).read_bytes()))
        for name, data in metadata.items():
            (folder / name).parent.mkdir(parents=True, exist_ok=True)
            (folder / name).write_bytes(data)
        files = {"dist/" + sdist, "dist/" + wheel, *metadata}
        (folder / "SHA256SUMS").write_bytes(manifest(folder, files))
        report = verify(folder, version)
        folder.rename(target)
        return {**report, "directory": str(target)}


def stage_action(folder, out, version, expected=None):
    """Export a self-contained action bound to the same reviewed wheel."""
    report = verify(folder, version, expected)
    action = ROOT / ".github/actions/biomount-watch"
    pin = sha256((folder / "dist" / paths(version)[1]).read_bytes())
    if out.exists() or out.is_symlink():
        raise ValueError("choose a new action directory")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp)
        for name in ("action.yml", "README.md"):
            shutil.copyfile(action / name, stage / name)
        shutil.copyfile(ROOT / "LICENSE", stage / "LICENSE")
        script = (action / "run.py").read_text(encoding="utf-8")
        script, n = re.subn(r'^VERSION = "[^"]+"$', f'VERSION = "{version}"', script, flags=re.M)
        if n != 1:
            raise ValueError("no unique action version")
        (stage / "run.py").write_text(script, encoding="utf-8")
        (stage / "wheel.sha256").write_text(pin + "\n", encoding="ascii")
        stage.rename(out)
    return {**report, "action": str(out.resolve()), "wheel_sha256": pin}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    create = sub.add_parser("build")
    create.add_argument("--out", type=Path, required=True)
    create.add_argument("--from-dist", type=Path, help="reuse an exact, already built sdist/wheel pair")
    check = sub.add_parser("verify")
    check.add_argument("directory", type=Path)
    check.add_argument("--expect", help="SHA-256 of SHA256SUMS from an independent source")
    action = sub.add_parser("action")
    action.add_argument("directory", type=Path)
    action.add_argument("--out", type=Path, required=True)
    action.add_argument("--expect", help="trusted release manifest digest")
    for command in (create, check, action):
        command.add_argument("--version", required=True)
    args = parser.parse_args()
    try:
        if args.action == "action":
            result = stage_action(args.directory, args.out, args.version, args.expect)
        elif args.action == "build":
            result = build(args.out, args.version, args.from_dist)
        else:
            result = verify(args.directory, args.version, args.expect)
    except (OSError, ValueError, KeyError, AttributeError, tarfile.TarError, zipfile.BadZipFile,
            configparser.Error, subprocess.CalledProcessError) as error:
        parser.error(str(error))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
