"""Build a local-version experimental wheel from exactly the reviewed Biomount 0.4.1 sdist.

Use Python 3.12 with the offline build requirements installed. No files under
the original checkout or in the input release directory are changed.
"""

import argparse
import bz2
from hashlib import sha256
import json
import os
from pathlib import Path
from struct import Struct
import subprocess
import sys
from tarfile import open as archive
from tempfile import TemporaryDirectory
from zipfile import ZipFile
import zlib

SOURCE = "1fab7c13198a5702fd61276193a25e038c519f1f79f023cf9d1fe8db2d9b6adb"
WHEEL = "6cd4bffcf7b2f495cae058979e290d909cc7d3654e9b77e182aaca7dd3546005"
CATALOG = "21dcd7be522da8e29e1d21d906d1ce4d3740d86ac288546a2cc16540605db715"
READER = "e2dddf577bb75998a60745c66b7573476a2284423f67818544e22f304b09b0b4"
VERSION = "0.4.1+columns.2"
# Fixed after comparing the paper control field by field. Only three physical release
# fields changed. The claims, inputs, policies, coverage and notice links were identical.
ORIGINAL_RECEIPT = "df6fa85ded20c9ffa044adf804ad457094f50e167d59b6f07423d0041521d9ad"
COLUMNS_RECEIPT = "f771d4c106d4e313246479aadc773d543e44a36e43a93242d19ebe7cc01ed821"
COLUMNS_MANIFEST = "310357af648c7110426979d3873e37f0c2a9f7f27f56aaf704506185a30798f5"
ROW = Struct("<IIH")
KEY = Struct(">Q")


def check(ok, why):
    if not ok:
        raise ValueError(why)


def digest(data):
    return sha256(data).hexdigest()


def stripe(data, width):
    check(len(data) % width == 0, "truncated row")
    return b"".join(data[j::width] for j in range(width))


def pack(raw, keys, start, count):
    rows = json.loads(bz2.decompress(raw))
    check(len(rows) == count, "wrong page size")
    slots = {}
    cells = bytearray()
    for pos, (name, events) in enumerate(rows):
        code, = KEY.unpack_from(keys, (start + pos) * 8)
        # Fall back for whole mixed pages and every key requiring a fingerprint.
        if len(events) != 1 or events[0]["source"] != "clinvar" or code >= 1 << 63:
            return raw
        event = events[0]
        check(sorted(event) == ["after", "allele_id", "before", "hgnc", "id", "kind", "source"],
              "unrecognized clinical event")
        allele, variation = int(event["allele_id"]), int(event["id"][3:])
        check(0 < allele < 2**32 and 0 < variation < 2**32 and str(allele) == event["allele_id"]
              and f"VCV{variation:09d}" == event["id"], "unexpected identifier")
        if code >= 1 << 62:
            check(name.split("|")[-1] == event["id"] and code % (1 << 40) == variation, "wrong VCV key")
            variation = 0
        slot = tuple(event[k] for k in ("after", "before", "kind", "hgnc"))
        cells.extend(ROW.pack(allele, variation, slots.setdefault(slot, len(slots))))
    dictionary = json.dumps(list(slots), separators=(",", ":")).encode()
    return b"BM1" + zlib.compress(dictionary + b"\n" + stripe(bytes(cells), ROW.size), 9)


def convert(folder):
    root = folder / "biomount/data/radar"
    old = (root / "radar.json").read_bytes()
    check(digest(old) == CATALOG, "wrong source catalog")
    meta = json.loads(old)
    idx = (root / "radar.idx").read_bytes()
    check(digest(idx) == meta["index_sha256"], "wrong index")
    dense = stripe(idx, KEY.size)
    blocks, changed, count, total = [], 0, 0, 0
    data = bytearray()
    with (root / "radar.blocks").open("rb") as source:
        for offset, n, items, pin in meta["blocks"]:
            check(source.tell() == offset, "wrong input offset")
            original = source.read(n)
            check(digest(original) == pin, "wrong page")
            new = pack(original, idx, count, items)
            blocks.append([len(data), len(new), items, digest(new)])
            if new != original:
                changed += 1
                total += items
            data.extend(new)
            count += items
        check(not source.read(1) and count == meta["keys"] == 514534 and len(idx) == count * 8,
              "incomplete input")
    meta.update(index_sha256=digest(dense), codec="columns-v1", blocks=blocks)
    encoded = (json.dumps(meta, ensure_ascii=False, sort_keys=True, indent=2) + "\n").encode()
    (root / "radar.blocks").write_bytes(data)
    (root / "radar.idx").write_bytes(dense)
    (root / "radar.json").write_bytes(encoded)
    return dict(original=CATALOG, manifest=digest(encoded), canonical_index=digest(idx), stored_index=digest(dense),
                blocks=len(blocks), changed=changed, rows=count, changed_rows=total, payload_bytes=len(data))


def replace(path, old, new):
    blob = path.read_bytes()
    check(blob.count(old.encode()) == 1, "unexpected build input " + path.name)
    path.write_bytes(blob.replace(old.encode(), new.encode()))


def build(dist, output):
    sd, base = dist / "biomount-0.4.1.tar.gz", dist / "biomount-0.4.1-py3-none-any.whl"
    patch = Path(__file__).resolve().with_name("reader.patch")
    check(digest(sd.read_bytes()) == SOURCE and digest(base.read_bytes()) == WHEEL
          and digest(patch.read_bytes()) == READER, "unrecognized inputs")
    check(not output.exists(), "choose a new output directory")
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        with archive(sd) as a:
            a.extractall(work, filter="data")
        repo = work / "biomount-0.4.1"
        stage = work / "layout"
        subprocess.run(["git", "apply", "--whitespace=error-all", str(patch)], cwd=repo, check=True)
        report = convert(repo)
        check(report["manifest"] == COLUMNS_MANIFEST, "layout differs, review compiler and zlib version")
        replace(repo / "biomount/_feeds/delta_shards.py", CATALOG, COLUMNS_MANIFEST)
        replace(repo / "biomount/_services/native_packs.py", ORIGINAL_RECEIPT, COLUMNS_RECEIPT)
        replace(repo / "biomount/__init__.py", '__version__ = "0.4.1"', f'__version__ = "{VERSION}"')
        replace(repo / "pyproject.toml", 'version = "0.4.1"', f'version = "{VERSION}"')
        env = dict(os.environ, SOURCE_DATE_EPOCH="315532800", PIP_NO_INDEX="1", PIP_DISABLE_PIP_VERSION_CHECK="1")
        subprocess.run([sys.executable, "-I", "-B", "-m", "build", "--wheel", "--no-isolation",
                        "--outdir", str(stage)], cwd=repo, stdout=sys.stderr, env=env, check=True)
        wheel, = stage.glob("*.whl")
        check(wheel.name == f"biomount-{VERSION}-py3-none-any.whl", "unexpected version")
        with ZipFile(base) as before, ZipFile(wheel) as after:
            def read(z):
                return {k: z.read(k) for k in z.namelist() if k.startswith("biomount/")}
            original, revised = read(before), read(after)
            check(original.keys() == revised.keys(), "unexpected package contents")
            updates = sorted(k for k in original if original[k] != revised[k])
            check(updates == ["biomount/__init__.py", "biomount/_feeds/delta_shards.py",
                              "biomount/_services/native_packs.py",
                              "biomount/data/radar/radar.blocks", "biomount/data/radar/radar.idx",
                              "biomount/data/radar/radar.json"], "unexpected changes")
            check(after.testzip() is None, "broken wheel")
        report.update(sha256=digest(wheel.read_bytes()), version=VERSION, wheel_bytes=wheel.stat().st_size,
                      original_bytes=base.stat().st_size, modified=updates, zlib=zlib.ZLIB_RUNTIME_VERSION)
        output.mkdir()
        (output / wheel.name).write_bytes(wheel.read_bytes())
        print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("dist", type=Path)
    cli.add_argument("out", type=Path)
    args = cli.parse_args()
    build(args.dist.resolve(), args.out.resolve())
