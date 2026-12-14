"""Authenticate random reads of a pinned Parquet file before handing bytes to Arrow.

V2 stores leaf digests first, then each successive level of page digests.
Every level is packed without padding. File size fixes every page boundary.
"""

from collections import OrderedDict
from hashlib import sha256
from io import RawIOBase
import os

BLOCK = 64 * 1024
PAGE = 4096
HASH = 32
FANOUT = PAGE // HASH


def _layout(size):
    if type(size) is not int or not 0 < size < 2**63:
        raise ValueError("invalid Parquet byte count")
    count = (size + BLOCK - 1) // BLOCK
    offset = 0
    while True:
        yield offset, count * HASH
        if count <= FANOUT:
            break
        offset += count * HASH
        count = (count + FANOUT - 1) // FANOUT


def _digest(tag, data):
    h = sha256(tag)
    h.update(data)
    return h.digest()


def build(path, proof):
    """Compute both the ordinary SHA-256 and tree in one streaming data pass."""
    full = sha256()
    size = path.stat().st_size
    levels = list(_layout(size))
    with path.open("rb") as stream, proof.open("x+b") as index:
        for block in iter(lambda: stream.read(BLOCK), b""):
            full.update(block)
            index.write(_digest(b"\x00", block))
        if stream.tell() != size:
            raise ValueError("Parquet changed while indexing")
        for offset, length in levels:
            if length <= PAGE:
                index.seek(offset)
                root = _digest(b"\x01", index.read(length))
                break
            for start in range(0, length, PAGE):
                index.seek(offset + start)
                page = index.read(min(PAGE, length - start))
                index.seek(0, os.SEEK_END)
                index.write(_digest(b"\x01", page))
    return {"sha256": full.hexdigest(), "bytes": size, "merkle_root": root.hex()}


class VerifiedFile(RawIOBase):
    """Read-only, seekable adapter over two already-open unbuffered files."""

    def __init__(self, data, proof, table):
        self._data = data
        self._proof = proof
        self._size = table["bytes"]
        self._levels = list(_layout(self._size))
        self._root = bytes.fromhex(table["merkle_root"])
        if (len(self._root) != HASH or os.fstat(data.fileno()).st_size != self._size
                or os.fstat(proof.fileno()).st_size != sum(self._levels[-1])):
            raise ValueError("Parquet digest or Merkle file size mismatch")
        self._pos = 0
        self._cache = OrderedDict()
        self.reset()

    def reset(self):
        # Retain only immutable, verified bytes within one operation.
        self._cache.clear()
        self.data_bytes = self.proof_bytes = 0

    def _checked(self, stream, offset, length, expected):
        key = (stream, offset)
        if key in self._cache:
            self._cache.move_to_end(key)
            return self._cache[key]
        stream.seek(offset)
        data = stream.read(length)
        if stream is self._data:
            self.data_bytes += len(data)
            tag = b"\x00"
        else:
            self.proof_bytes += len(data)
            tag = b"\x01"
        if len(data) != length or _digest(tag, data) != expected:
            raise ValueError("Parquet digest mismatch in data block or Merkle proof")
        self._cache[key] = data
        if len(self._cache) > 64:
            self._cache.popitem(last=False)
        return data

    def _block(self, number):
        expected = self._root
        for level in reversed(range(len(self._levels))):
            offset, length = self._levels[level]
            page, slot = divmod(number // FANOUT**level, FANOUT)
            start = page * PAGE
            nodes = self._checked(self._proof, offset + start, min(PAGE, length - start), expected)
            expected = nodes[slot * HASH:(slot + 1) * HASH]
        offset = number * BLOCK
        return self._checked(self._data, offset, min(BLOCK, self._size - offset), expected)

    def check_all(self, expected):
        full = sha256()
        for offset in range(0, self._size, BLOCK):
            full.update(self._block(offset // BLOCK))
        if full.hexdigest() != expected:
            raise ValueError("Parquet digest mismatch")
        self.reset()

    def tell(self):
        return self._pos

    def readable(self):
        return True

    def seekable(self):
        return True

    def seek(self, offset, whence=os.SEEK_SET):
        base = {os.SEEK_SET: 0, os.SEEK_CUR: self._pos, os.SEEK_END: self._size}.get(whence)
        if base is None or base + offset < 0:
            raise ValueError("invalid Parquet offset")
        self._pos = base + offset
        return self._pos

    def read(self, size=-1):
        end = self._size if size is None or size < 0 else min(self._size, self._pos + size)
        parts = []
        while self._pos < end:
            number, start = divmod(self._pos, BLOCK)
            chunk = self._block(number)[start:start + end - self._pos]
            parts.append(chunk)
            self._pos += len(chunk)
        return b"".join(parts)
