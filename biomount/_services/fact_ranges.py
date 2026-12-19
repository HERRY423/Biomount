"""Request bounded, authenticated ranges through a host-only byte reader."""

from collections import OrderedDict
from threading import Lock

from . import columnar_blocks as tree, portable_facts


def validate(payload):
    p = payload["pointer"]
    if (not isinstance(p, dict) or set(p) != {"source", "table", "offset", "length"}
            or p["source"] not in {s["sha256"] for s in payload["sources"]}):
        raise ValueError("range pointer must identify a signed source")
    meta = p["table"]
    if (not isinstance(meta, dict) or set(meta) != {"sha256", "bytes", "merkle_root"}
            or not portable_facts._id(meta["sha256"]) or not portable_facts._id(meta["merkle_root"])
            or type(meta["bytes"]) is not int or type(p["offset"]) is not int or type(p["length"]) is not int
            or not 0 <= p["offset"] < p["offset"] + p["length"] <= meta["bytes"] < 2**53
            or p["length"] > 1 << 20):
        raise ValueError("invalid bounded range")
    return p


class _Reader(tree.VerifiedFile):
    """Reuse the local Merkle verifier. The issuer never selects a network address."""

    def __init__(self, meta, fetch):
        self._data, self._proof = "data", "proof"
        self._size = meta["bytes"]
        self._levels = list(tree._layout(self._size))
        self._root = bytes.fromhex(meta["merkle_root"])
        self._cache = OrderedDict()
        self._cache_lock = Lock()
        self._read = fetch
        self._pin = meta["sha256"]
        self.reset()

    def _fetch(self, stream, offset, length):
        chunk = self._read(self._pin, stream, offset, length)
        if type(chunk) is not bytes or len(chunk) != length:
            raise ValueError("range response length mismatch")
        return chunk


def read(payload, anchors, fetch):
    """The host independently pins source -> file descriptor, including any Parquet projection."""
    p = validate(payload)
    table = p["table"]
    if anchors.get(p["source"]) != table:
        raise ValueError("no matching independent range commitment")
    with _Reader(table, fetch) as reader:
        return reader.read_at(p["offset"], p["length"])
