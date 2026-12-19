"""Build or verify one local Biomount release set, without publishing anything."""

import argparse
import configparser
from email.parser import BytesParser
import gzip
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
import time
import zipfile

ROOT = Path(__file__).resolve().parents[1]
TEMPLATES = ROOT / "distribution"
NAME = "io.github.HERRY423/biomount"
SCRIPTS = {"biomount": "biomount.__main__:main", "bm": "biomount.brief_cli:main",
           "biomountd": "biomount.daemon:main"}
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


def check_radar(read):
    """Bind data to client constants without importing any code from the distribution."""
    assets = "biomount/data/radar/"
    code = read("biomount/_feeds/delta_shards.py").decode()
    for constant, name in (("BUNDLED_PIN", "radar.json"), ("TRUST_ROOT", "trusted_root.json"),
                           ("DEMO_TABLE", "treatment_mCherry_hND6_.deseq2.results.tsv"),
                           ("DEMO_DIAGNOSTICS", "nf-core-diagnostics.tsv"), ("DEMO_FAMILY", "nf-core-family.txt")):
        pins = re.findall(rf'^{constant} = "([0-9a-f]{{64}})"$', code, re.M)
        if pins != [sha256(read(assets + name))]:
            raise ValueError("packaged radar differs from runtime pin for " + name)
    if sha256(read(assets + "test-datasets-LICENSE")) != "1fa2a62f20d23902c7aad04f3d728fbfc9d153df472e8f2ef163322a8c5557c8":
        raise ValueError("missing or changed nf-core attribution")
    meta = json.loads(read(assets + "radar.json"))
    blocks, index = read(assets + "radar.blocks"), read(assets + "radar.idx")
    cursor = count = 0
    for pos, size, items, pin in meta["blocks"]:
        if pos != cursor or size <= 0 or items <= 0 or sha256(blocks[pos:pos + size]) != pin:
            raise ValueError("corrupt packaged radar block")
        cursor += size
        count += items
    if (cursor != len(blocks) or count != meta["keys"] or not count or len(index) != 8 * count
            or sha256(index) != meta["index_sha256"] or meta["codec"] != "bz2"
            or set(meta["coverage"]) != {"clinvar", "mane", "retractions", "civic", "hgnc"}):
        raise ValueError("packaged radar does not match its manifest")


def check_controls(read):
    """Check native example data and attribution, including the reduced source rows."""
    root = "biomount/data/pack-controls/"
    code = read("biomount/_services/native_packs.py").decode()
    raw = read(root + "sources.json")
    if re.findall(r'^CONTROL_PIN = "([0-9a-f]{64})"$', code, re.M) != [sha256(raw)]:
        raise ValueError("packaged example manifest differs from runtime pin")
    sources = json.loads(raw)
    if not isinstance(sources, dict) or not sources:
        raise ValueError("missing packaged examples")
    for name, info in sources.items():
        if (not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9._-]*", name) or not isinstance(info, dict)
                or "license" in info and info["license"] not in sources
                or sha256(read(root + name)) != info.get("sha256")):
            raise ValueError("unverified packaged example or license")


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
        # Setuptools maps the source registry under biomount.packs in wheels.
        members.update({"biomount/" + m.name[len(prefix)+1:]: m for m in archive
                        if m.name.startswith(prefix + "/packs/") and m.isfile()})
        # Iterate in archive order so the gzip stream need not repeatedly
        # decompress the public radar blocks for each small Python module.
        if runtime != set(members) or any(
                binary.read(p) != archive.extractfile(m).read() for p, m in members.items()):
            raise ValueError("wheel and sdist contain different runtime files")
        if "biomount/_services/claim_packs.py" in runtime:
            registry = json.loads(binary.read("biomount/packs/registry.json"))
            for name, item in registry.items():
                if item["sha256"] != sha256(binary.read(f"biomount/packs/{name}/{item['version']}.json")):
                    raise ValueError("pack absent or inconsistent in distribution")
        if "biomount/_feeds/radar.py" in runtime:
            check_radar(binary.read)
            check_controls(binary.read)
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


def _stable_headers(work, dist, version, epoch):
    """Normalize locally built, unsigned archives. Preserve every file byte and wheel RECORD."""
    sdist, wheel = paths(version)
    with tarfile.open(dist / sdist) as original, (work / sdist).open("xb") as output, \
            gzip.GzipFile(filename="", mode="wb", fileobj=output, mtime=epoch) as gz, \
            tarfile.open(fileobj=gz, mode="w", format=tarfile.PAX_FORMAT) as archive:
        for item in sorted(original, key=lambda p: p.name):
            if not (item.isdir() or item.isfile()):
                raise ValueError("unexpected source entry")
            entry = tarfile.TarInfo(item.name)
            entry.type, entry.size, entry.mtime = item.type, item.size, epoch
            entry.mode = 0o755 if item.isdir() else 0o644
            archive.addfile(entry, original.extractfile(item) if item.isfile() else None)
    with zipfile.ZipFile(dist / wheel) as original, zipfile.ZipFile(work / wheel, "x") as archive:
        for item in original.infolist():
            if item.is_dir() or ".data/scripts/" in item.filename:
                raise ValueError("expected only files and console entry points in the Python wheel")
            entry = zipfile.ZipInfo(item.filename, time.gmtime(epoch)[:6])
            entry.create_system = 3
            entry.external_attr = 0o100644 << 16
            archive.writestr(entry, original.read(item), compress_type=zipfile.ZIP_DEFLATED)
    for name in (sdist, wheel):
        (work / name).replace(dist / name)


def build_python(work, dist, version):
    """Change both version declarations in a disposable source copy only."""
    source = work / "source"
    source.mkdir()
    for name in ("LICENSE", "NOTICE", "README.md", "pyproject.toml"):
        shutil.copyfile(ROOT / name, source / name)
    shutil.copytree(ROOT / "biomount", source / "biomount", ignore=shutil.ignore_patterns("__pycache__", ".*"))
    shutil.copytree(ROOT / "packs", source / "packs", ignore=shutil.ignore_patterns(".*", "*.yml"))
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
    epoch = int(env.setdefault("SOURCE_DATE_EPOCH", "315532800"))
    if not 315532800 <= epoch <= 0xffffffff:
        raise ValueError("SOURCE_DATE_EPOCH must fit both gzip and ZIP dates")
    subprocess.run([sys.executable, "-m", "build", "--no-isolation", "--outdir", dist],
                   cwd=source, env=env, check=True, stdout=sys.stderr)
    _stable_headers(work, dist, version, epoch)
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


def _runtime_notices(target, source, host):
    """Ship the upstream Apache notice and the applicable dependency license files."""
    result = subprocess.check_output(["cargo", "metadata", "--locked", "--offline", "--format-version=1",
                                      "--filter-platform", host], cwd=source)
    target.mkdir(parents=True)
    for name in ("LICENSE", "NOTICE", "UPSTREAM.md", "Cargo.lock"):
        shutil.copyfile(source / name, target / name)
    lines = ["crate\tversion\tlicense\tsource\n"]
    for dep in sorted(json.loads(result)["packages"], key=lambda item: item["id"]):
        if dep["source"] is None:
            continue
        if not dep["source"].startswith("registry+https://github.com/rust-lang/crates.io-index"):
            raise ValueError("review unrecognized runtime dependency source")
        name, version = dep["name"], dep["version"]
        lines.append(f"{name}\t{version}\t{dep['license']}\thttps://crates.io/crates/{name}/{version}\n")
        files = [f for f in Path(dep["manifest_path"]).parent.iterdir()
                 if f.is_file() and not f.is_symlink()
                 and f.name.upper().startswith(("LICENSE", "COPYING", "COPYRIGHT", "NOTICE"))]
        if not files:
            if "Apache-2.0" not in (dep["license"] or ""):
                raise ValueError(f"missing license for {name}")
            files = [source / "LICENSE"]
        dest = target / f"{name}-{version}"
        dest.mkdir()
        for f in files:
            shutil.copyfile(f, dest / f.name)
    (target / "dependencies.tsv").write_text("".join(lines), encoding="utf-8")


def _runtime_elf(path, machine):
    """Check each helper separately. auditwheel may skip ELFs of another architecture."""
    with path.open("rb") as f:
        header = f.read(20)
    expected = {"x86_64": 62, "aarch64": 183}.get(machine)
    if header[:4] != b"\x7fELF" or (expected and (
            header[4:6] != b"\x02\x01" or int.from_bytes(header[18:20], "little") != expected)):
        raise ValueError(f"unexpected ELF architecture for {path.name}")
    raw = subprocess.check_output(["readelf", "-dW", path], text=True, env=dict(os.environ, LC_ALL="C"))
    needed = re.findall(r"\(NEEDED\)\s+Shared library: \[([^\]]+)\]", raw)
    if not needed or any(Path(n).name.startswith(("libssl.", "libcrypto.", "libfuse")) for n in needed):
        raise ValueError(f"unexpected shared libraries for {path.name}: {needed}")


def _manylinux(wheel, bundle, prefix, arch, env):
    """Require a clean PEP 600 audit without relocating executables or bundling libraries."""
    if arch not in {"x86_64", "aarch64"}:
        raise ValueError("manylinux builds require native x86_64 or aarch64")
    policy = "manylinux_2_28_" + arch
    subprocess.run([sys.executable, "-m", "auditwheel", "repair", "--plat", policy, "--only-plat",
                    "--patcher", "none", "-w", bundle, wheel], check=True, env=env, stdout=sys.stderr)
    tag = "py3-none-" + policy
    checked = bundle / f"{prefix}-{tag}.whl"
    if set(bundle.iterdir()) != {checked}:
        raise ValueError("unexpected auditwheel output")
    with zipfile.ZipFile(wheel) as source, zipfile.ZipFile(checked) as result:
        # RECORD and WHEEL must change to bind the new platform. Nothing else may change.
        names = [i.filename for i in result.infolist() if not i.is_dir()]
        if sorted(names) != sorted(i.filename for i in source.infolist() if not i.is_dir()):
            raise ValueError("auditwheel changed the runtime file set")
        info = prefix + ".dist-info/"
        metadata = BytesParser().parsebytes(result.read(info + "WHEEL"))
        if metadata.get_all("Tag") != [tag] or metadata["Root-Is-Purelib"] != "false":
            raise ValueError("incorrect manylinux wheel metadata")
        if any(source.read(n) != result.read(n) for n in names if n not in (info + "WHEEL", info + "RECORD")):
            raise ValueError("auditwheel changed the runtime payload")
    return checked, tag


def runtime(binaries, out, version, *, manylinux=False):
    """Package trusted local Linux builds separately from the pure Python release."""
    import platform

    paths(version)
    if out.exists() or out.is_symlink():
        raise ValueError("choose a new runtime output directory")
    host = subprocess.check_output(["rustc", "-vV"], text=True).split("host: ")[1].splitlines()[0]
    if sys.platform != "linux" or host != f"{platform.machine()}-unknown-linux-gnu":
        raise ValueError("build on the target GNU/Linux machine")
    tag = "py3-none-linux_" + platform.machine()
    prefix = f"biomount_mcpfs-{version}"
    info = f"{prefix}.dist-info"
    configs = {}
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        root = Path(tmp)
        payload, bundle = root / "payload", root / "output"
        bundle.mkdir()
        scripts = payload / f"{prefix}.data/scripts"
        scripts.mkdir(parents=True)
        for binary in ("mcpfs", "mcpfs-fusefs", "mcpfs-virtiofs"):
            path = scripts / binary
            shutil.copyfile(binaries / binary, path)
            _runtime_elf(path, platform.machine())
            path.chmod(0o755)
            doc = json.loads(subprocess.check_output([path.resolve(), "--capabilities-json"], timeout=10,
                                                    env={"PATH": os.defpath, "LANG": "C"}))
            required = {"audit_stream", "typed_templates", "control_bearer", "control_backpressure",
                        "verified_lru", "verified_backing", "fs_verity_cache"}
            if (doc["binary"] != binary or type(doc["protocol"]) is not int or doc["protocol"] != 1
                    or doc["upstream"] != "48b359f59fb58b7d679594d42dadaa205fd2e62c"
                    or not required.issubset(doc["features"])):
                raise ValueError("incompatible runtime binary")
            configs[binary] = {**doc, "sha256": sha256(path.read_bytes())}
        metadata = payload / info
        licenses = metadata / "licenses"
        _runtime_notices(licenses, ROOT / "rust/mcpfs", host)
        (metadata / "METADATA").write_text(
            "Metadata-Version: 2.4\nName: biomount-mcpfs\nVersion: " + version +
            "\nLicense-Expression: Apache-2.0\nLicense-File: LICENSE\nLicense-File: NOTICE\n"
            "Summary: Linux mcpfs command-line binaries for Biomount\nRequires-Python: >=3.9\n"
            "Description-Content-Type: text/plain\n\n"
            "Install on a compatible GNU/Linux host. See bundled notices.\n")
        (metadata / "WHEEL").write_text(
            f"Wheel-Version: 1.0\nGenerator: Biomount\nRoot-Is-Purelib: false\nTag: {tag}\n")
        (licenses / "capabilities.json").write_text(json.dumps(configs, indent=2) + "\n")
        # wheel stores Unix permissions, so normalize a builder's private umask.
        for path in metadata.rglob("*"):
            if path.is_file():
                path.chmod(0o644)
        env = dict(os.environ, SOURCE_DATE_EPOCH="946684800")
        packed = root if manylinux else bundle
        subprocess.run([sys.executable, "-m", "wheel", "pack", payload, "-d", packed],
                       check=True, env=env, stdout=sys.stderr)
        wheel = packed / f"{prefix}-{tag}.whl"
        if manylinux:
            wheel, tag = _manylinux(wheel, bundle, prefix, platform.machine(), env)
        with zipfile.ZipFile(wheel) as archive:
            for name, doc in configs.items():
                path = f"{prefix}.data/scripts/{name}"
                if sha256(archive.read(path)) != doc["sha256"] or not (archive.getinfo(path).external_attr >> 16 & 0o111):
                    raise ValueError("runtime wheel lost executable content")
        tar = bundle / f"{prefix}-{tag.split('-')[-1]}.tar.gz"
        with tar.open("xb") as raw, gzip.GzipFile("", "wb", fileobj=raw, mtime=0) as gz, \
                tarfile.open(fileobj=gz, mode="w") as archive:
            for folder, label in ((scripts, "bin"), (licenses, "licenses")):
                for path in sorted(folder.rglob("*")):
                    if path.is_file():
                        entry = tarfile.TarInfo(f"{prefix}/{label}/{path.relative_to(folder)}")
                        entry.size = path.stat().st_size
                        entry.mode = 0o755 if label == "bin" else 0o644
                        with path.open("rb") as data:
                            archive.addfile(entry, data)
        hashes = manifest(bundle, (wheel.name, tar.name))
        (bundle / "SHA256SUMS").write_bytes(hashes)
        bundle.rename(out)
    return {"manifest_sha256": sha256(hashes), "host": host, "wheel_tag": tag, "executables": configs}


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
    native = sub.add_parser("runtime", help="stage locally built Linux binaries and the companion wheel")
    native.add_argument("--binaries", type=Path, required=True)
    native.add_argument("--out", type=Path, required=True)
    native.add_argument("--manylinux", action="store_true",
                        help="require auditwheel validation for manylinux_2_28 on the native architecture")
    for command in (create, check, action, native):
        command.add_argument("--version", required=True)
    args = parser.parse_args()
    try:
        if args.action == "runtime":
            result = runtime(args.binaries, args.out, args.version, manylinux=args.manylinux)
        elif args.action == "action":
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
