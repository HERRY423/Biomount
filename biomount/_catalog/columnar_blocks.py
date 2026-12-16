"""Authenticate random reads of a pinned Parquet file before handing bytes to Arrow.

V2 stores leaf digests first, then each successive level of page digests.
Every level is packed without padding. File size fixes every page boundary.
"""

from collections import OrderedDict
from hashlib import sha256
from io import RawIOBase
import os
from threading import Lock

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
    """Read-only adapter over two already-open, pinned unbuffered descriptors.

    Use either the serial Arrow cursor or concurrent read_at calls. The owner
    drains all callers before reset or close.
    """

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
        self._cache_lock = Lock()
        self._seek_lock = Lock()
        self.reset()

    def reset(self):
        # Arrow may reuse verified pages within a single serial operation.
        self._cache.clear()
        self.data_bytes = self.proof_bytes = 0

    def _fetch(self, stream, offset, length):
        if hasattr(os, "pread"):
            return os.pread(stream.fileno(), length, offset)
        # Windows has no pread. Only serialize the short seek/read pair.
        with self._seek_lock:
            stream.seek(offset)
            return stream.read(length)

    def _checked(self, stream, offset, length, expected, fresh):
        key = stream, offset, expected, fresh
        if not fresh:
            # The serial Arrow cursor has a per-query cache.
            with self._cache_lock:
                if key in self._cache:
                    self._cache.move_to_end(key)
                    return self._cache[key]
        # Every independent RPC observes the current bytes. Size and timestamps
        # cannot authenticate a mutable file, even on a cache hit.
        data = self._fetch(stream, offset, length)
        with self._cache_lock:
            if stream is self._data:
                self.data_bytes += len(data)
            else:
                self.proof_bytes += len(data)
            if fresh and data == self._cache.get(key):
                self._cache.move_to_end(key)
                return data
        tag = b"\x00" if stream is self._data else b"\x01"
        if len(data) != length or _digest(tag, data) != expected:
            raise ValueError("Parquet digest mismatch in data block or Merkle proof")
        with self._cache_lock:
            self._cache[key] = data
            self._cache.move_to_end(key)
            if len(self._cache) > 64:
                self._cache.popitem(last=False)
        return data

    def _block(self, number, proofs=None):
        expected = self._root
        for level in reversed(range(len(self._levels))):
            offset, length = self._levels[level]
            page, slot = divmod(number // FANOUT**level, FANOUT)
            start = page * PAGE
            key = offset + start, expected
            nodes = proofs.get(key) if proofs is not None else None
            if nodes is None:
                nodes = self._checked(self._proof, offset + start, min(PAGE, length - start),
                                      expected, proofs is not None)
                if proofs is not None:
                    proofs[key] = nodes
            expected = nodes[slot * HASH:(slot + 1) * HASH]
        offset = number * BLOCK
        return self._checked(self._data, offset, min(BLOCK, self._size - offset), expected, proofs is not None)

    def read_at(self, offset, size):
        """Authenticate a bounded RPC range without moving the shared cursor."""
        if (self.closed or type(offset) is not int or type(size) is not int
                or not 0 <= offset < 2**63 or not 0 <= size <= 1 << 20):
            raise ValueError("closed reader or invalid page range")
        end = min(offset + size, self._size)
        parts, proofs = [], {}
        while offset < end:
            number, start = divmod(offset, BLOCK)
            chunk = self._block(number, proofs)[start:start + end - offset]
            parts.append(chunk)
            offset += len(chunk)
        return b"".join(parts)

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
