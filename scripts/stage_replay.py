"""Build a review-only Python zipapp from an approved Biomount wheel."""

import argparse
from io import BytesIO
import json
from pathlib import Path, PurePosixPath
import zipfile

if __package__:
    from . import distribution
else:
    import distribution

SOURCES = distribution.ROOT / "distribution"


def build(wheel):
    # Never extract an incoming package. Read only the reviewed paths and license notices.
    members = (SOURCES / "replay-files.txt").read_text(encoding="ascii").splitlines()
    if members != sorted(set(members)) or not members:
        raise ValueError("expected an ordered, distinct verifier allowlist")
    files = {"__main__.py": (SOURCES / "replay_main.py").read_bytes()}
    with zipfile.ZipFile(wheel) as archive:
        names = archive.namelist()
        if len(names) != len(set(names)):
            raise ValueError("duplicate package member")
        for item in members:
            parts = PurePosixPath(item)
            if (parts.is_absolute() or ".." in parts.parts or "\\" in item or parts.as_posix() != item
                    or parts.suffix not in (".tsv", ".py", ".md")):
                raise ValueError("unexpected verifier path")
            name = "biomount/" + item
            if name not in names or archive.getinfo(name).file_size > 4 << 20:
                raise ValueError(f"missing or oversized verifier file {item}")
            files[name] = archive.read(name)
        for item in ("LICENSE", "NOTICE"):
            name, = [name for name in names if name.endswith(".dist-info/licenses/" + item)]
            files[item] = archive.read(name)
    # Empty roots allow provenance enumeration with no executable experiments.
    data = BytesIO()
    with zipfile.ZipFile(data, "w") as out:
        for folder in ("_analysis", "experimental"):
            out.writestr(zipfile.ZipInfo(f"biomount/{folder}/"), b"")
        for name, raw in sorted(files.items()):
            out.writestr(zipfile.ZipInfo(name), raw, compress_type=zipfile.ZIP_DEFLATED)
    return data.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("release", type=Path)
    parser.add_argument("--version", required=True)
    parser.add_argument("--expect", required=True, help="independently pinned release manifest SHA-256")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    distribution.verify(args.release, args.version, args.expect)
    source = args.release / "dist" / distribution.paths(args.version)[1]
    if args.release.resolve() in args.out.resolve().parents:
        parser.error("keep the verifier separate from the input release")
    wheel = source.read_bytes()
    entry = f"{distribution.sha256(wheel)}  dist/{source.name}"
    raw = (args.release / "SHA256SUMS").read_bytes()
    if distribution.sha256(raw) != args.expect or entry not in raw.decode().splitlines():
        parser.error("wheel changed after verification")
    payload = build(BytesIO(wheel))
    with args.out.open("xb") as stream:
        stream.write(payload)
    print(json.dumps({"wheel_sha256": distribution.sha256(wheel), "verifier_sha256": distribution.sha256(payload),
                      "bytes": len(payload)}))


if __name__ == "__main__":
    main()
