"""Compare the installed local column wheel with the original wheel, without a second compact decoder."""

from argparse import ArgumentParser
import bz2
from hashlib import sha256
import json
from pathlib import Path
from struct import Struct
from zipfile import ZipFile

BASELINE = "6cd4bffcf7b2f495cae058979e290d909cc7d3654e9b77e182aaca7dd3546005"
EXPERIMENT = "310357af648c7110426979d3873e37f0c2a9f7f27f56aaf704506185a30798f5"
KEY = Struct(">Q")


def check(ok, error):
    if not ok:
        raise ValueError(error)


def digest(data):
    return sha256(data).hexdigest()


def inspect(wheel, native=None):
    from biomount import delta_shards as ds

    check(digest(wheel.read_bytes()) == BASELINE, "unexpected reference wheel")
    prefix = "biomount/data/radar/"
    with ZipFile(wheel) as z:
        src = json.loads(z.read(prefix + "radar.json"))
        index = z.read(prefix + "radar.idx")
        blocks = z.read(prefix + "radar.blocks")
    check(src["codec"] == "bz2" and digest(index) == src["index_sha256"], "wrong reference index")
    blob = (ds.BUNDLED / "radar.json").read_bytes()
    check(digest(blob) == EXPERIMENT, "select the installed experimental wheel")
    dest = json.loads(blob)
    for k in ("observed", "inputs", "coverage", "keys"):
        check(src[k] == dest[k], "different source window")
    ordered, n, events, matching = sha256(), 0, 0, 0
    with ds.Shards(native=native) as reader:
        check(reader.buf[:] == index and reader.codec == "columns-v1", "index bytes changed")
        check(len(src["blocks"]) == len(reader.blocks), "different page count")
        for page, (offset, size, count, pin) in enumerate(src["blocks"]):
            raw = blocks[offset:offset + size]
            check(digest(raw) == pin and count == reader.blocks[page][2], "reference page mismatch")
            original = json.loads(bz2.decompress(raw))
            candidate = [[key, details] for key, details in reader._read(page)]
            check(original == candidate and len(original) == count, f"different full rows on page {page}")
            normalized = json.dumps(candidate, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode()
            check(normalized == json.dumps(original, ensure_ascii=False, sort_keys=True,
                                           separators=(",", ":")).encode(), "different field type")
            ordered.update(normalized + b"\n")
            matching += int(pin == reader.blocks[page][3])
            # Also exercise the bounded, sparse path, including first and last records.
            wanted = {0, count - 1, count // 2}
            check(list(reader._read(page, wanted)) == [tuple(original[i]) for i in sorted(wanted)],
                  f"different requested rows on page {page}")
            for key, detail in original:
                value, = KEY.unpack_from(index, 8 * n)
                check(reader.find(reader.buf, ds.ordered(key)) == n and value == ds.ordered(key),
                      "missing or displaced lookup")
                n += 1
                events += len(detail)
    check(n == src["keys"] == 514534, "different coverage")
    return dict(keys=n, event_entries=events, pages=len(src["blocks"]), same_payload=matching,
                index_sha256=digest(index), ordered_pages_sha256=ordered.hexdigest(),
                reference=BASELINE, candidate_catalog=EXPERIMENT,
                logical_and_sparse_reads="exact", original_index="byte-identical after decode")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("wheel", type=Path)
    p.add_argument("--native", type=Path, help="optional trusted library path")
    opts = p.parse_args()
    print(json.dumps(inspect(opts.wheel, opts.native), sort_keys=True, indent=2))
