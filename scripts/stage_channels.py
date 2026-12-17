"""Stage or replay Homebrew and local BioContainers build inputs from a pinned release."""

import argparse
import configparser
import json
from pathlib import Path
import tarfile
import tempfile
import zipfile

if __package__:
    from . import distribution as release
else:
    import distribution as release

BASE = "python:3.12-slim-trixie@sha256:5b5fe805d367f8f5a359ded6ab2652b7f9a206453ee6ee789c0045ba6ec15016"
FORMULA = "Formula/biomount.rb"
DOCKERFILE = "biocontainers/Dockerfile"


def _files(folder, version, expected):
    source, wheel = release.paths(version)
    if not expected:
        raise ValueError("provide the trusted SHA-256 of the release manifest")
    release.verify(folder, version, expected)
    # Bind the exact bytes being staged even if an input changes after verification.
    sums = (folder / "SHA256SUMS").read_bytes()
    if release.sha256(sums) != expected:
        raise ValueError("release manifest changed")
    pins = {name: pin for pin, name in (line.split("  ") for line in sums.decode().splitlines())}
    source_pin, wheel_pin = (pins["dist/" + name] for name in (source, wheel))
    payload = (folder / "dist" / wheel).read_bytes()
    if release.sha256(payload) != wheel_pin:
        raise ValueError("wheel changed after verification")
    formula = f'''class Biomount < Formula
  include Language::Python::Virtualenv

  desc "Verify research claims against frozen biological evidence"
  homepage "https://github.com/HERRY423/Biomount"
  url "https://files.pythonhosted.org/packages/source/b/biomount/{source}"
  sha256 "{source_pin}"
  license "Apache-2.0"

  depends_on "python-setuptools" => :build
  depends_on "python@3.12"

  def install
    virtualenv_install_with_resources
  end

  test do
    assert_match "VCV000598618", shell_output("#{{bin}}/bm --mode offline watch --demo --text")
    assert_match "bm", shell_output("#{{bin}}/biomount --help")
  end
end
'''
    dockerfile = f'''FROM {BASE}
LABEL org.opencontainers.image.title="Biomount"
LABEL org.opencontainers.image.source="https://github.com/HERRY423/Biomount"
LABEL org.opencontainers.image.version="{version}"
LABEL org.opencontainers.image.licenses="Apache-2.0"
LABEL org.opencontainers.image.description="Check research claims against frozen biological evidence"
ENV PIP_DISABLE_PIP_VERSION_CHECK=1 PYTHONDONTWRITEBYTECODE=1 HOME=/work
COPY {wheel} /tmp/{wheel}
RUN echo "{wheel_pin}  /tmp/{wheel}" | sha256sum -c - && \\
    python -m pip install --no-index --no-deps --no-cache-dir --no-compile /tmp/{wheel} && \\
    mkdir -m 0700 /work && chown 65532:65532 /work
WORKDIR /work
USER 65532:65532
RUN ["bm", "--mode", "offline", "watch", "--demo", "--text"]
CMD ["bm", "--help"]
'''
    files = {FORMULA: formula.encode(), DOCKERFILE: dockerfile.encode(),
             "biocontainers/" + wheel: payload, "release.sha256": (expected + "\n").encode()}
    files["SHA256SUMS"] = "".join(
        f"{release.sha256(data)}  {name}\n" for name, data in sorted(files.items())).encode()
    return files


def _check(root, files):
    dirs = {Path(name).parent.as_posix() for name in files} - {"."}
    if root.is_symlink() or not root.is_dir():
        raise ValueError("expected a local channel directory")
    found = set()
    for path in root.rglob("*"):
        name = path.relative_to(root).as_posix()
        if path.is_symlink() or name not in dirs | files.keys():
            raise ValueError("unexpected or linked channel file")
        if name not in dirs and (not path.is_file() or path.stat().st_size != len(files[name])
                                 or path.read_bytes() != files[name]):
            raise ValueError(f"channel bytes differ from verified release for {name}")
        found.add(name)
    if found != dirs | files.keys():
        raise ValueError("incomplete channel tree")


def stage(folder, destination, version, expected, *, verify=False):
    files = _files(folder, version, expected)
    if verify:
        _check(destination, files)
    else:
        if (destination.exists() or destination.is_symlink()
                or folder.resolve() in destination.resolve().parents):
            raise ValueError("choose a new destination outside the release")
        destination.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=destination.parent) as tmp:
            root = Path(tmp) / "channels"
            for name, data in files.items():
                path = root / name
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(data)
            _check(root, files)
            root.rename(destination)
    return {"version": version, "release_manifest_sha256": expected, "replayed": verify,
            "channels_manifest_sha256": release.sha256(files["SHA256SUMS"]),
            "directory": str(destination.resolve())}


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("release", type=Path)
    parser.add_argument("--version", required=True)
    parser.add_argument("--expect", required=True, help="trusted SHA-256 of release/SHA256SUMS")
    target = parser.add_mutually_exclusive_group(required=True)
    target.add_argument("--out", type=Path, help="new channel directory")
    target.add_argument("--verify", type=Path, help="compare existing channel files byte for byte")
    args = parser.parse_args()
    try:
        result = stage(args.release, args.out or args.verify, args.version, args.expect, verify=bool(args.verify))
    except (OSError, ValueError, KeyError, AttributeError, tarfile.TarError, zipfile.BadZipFile,
            configparser.Error) as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
