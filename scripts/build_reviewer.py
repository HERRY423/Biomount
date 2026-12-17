"""Build a standalone viewer only after testing the same kernel in four runtimes."""

import argparse
import ctypes
import hashlib
import itertools
import operator
from pathlib import Path
import subprocess
import sys
import tempfile
from base64 import b64encode

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from biomount import bcr, claim_v3, policy, study


def reference(op, a, b):
    if op < 6:
        return int((operator.eq, operator.ne, operator.lt, operator.le, operator.gt, operator.ge)[op](a, b))
    if max(a, b) > 2:
        return 255
    if op == 9:
        return 2 if 2 in (a, b) else b if a else 3
    symbols = [False, True, None]
    result = claim_v3.kleene(("all", "any", "not")[op-6], [symbols[a], symbols[b]])
    return symbols.index(result)


def build(wasm, engine, native, output):
    viewer = ROOT / "integrations/reviewer"
    triples = list(itertools.product(range(10), range(5), range(5)))
    expected = bytes(reference(*t) for t in triples)
    lib = ctypes.CDLL(str(native.resolve()))
    lib.bm_decide.argtypes = [ctypes.c_uint32] * 3
    lib.bm_decide.restype = ctypes.c_uint32
    if bytes(lib.bm_decide(*t) for t in triples) != expected:
        raise ValueError("Python FFI mismatch")
    if subprocess.check_output([engine.resolve(), "--decisions"]) != expected:
        raise ValueError("Rust CLI mismatch")
    with policy.mount("offline"), tempfile.TemporaryDirectory() as folder:
        pair, crate = Path(folder) / "study", Path(folder) / "receipt"
        study.init_pair(pair)
        args = ["--baseline", pair / "baseline", "--current", pair / "current", "--rules", pair / "review.claim"]
        if bcr.main([*map(str, args), "--out", str(crate)]):
            raise ValueError("BCR example failed")
        pin = hashlib.sha256((crate / "statement.json").read_bytes()).hexdigest()
        if subprocess.check_output(["node", viewer / "check.cjs", wasm, crate, pin]) != expected:
            raise ValueError("WASM mismatch")
    html = (viewer / "index.html").read_text(encoding="utf-8").replace(
        "/* REPLAY */", (viewer / "replay.js").read_text(encoding="utf-8")
    ).replace("WASM_BYTES", b64encode(wasm.read_bytes()).decode())
    with output.open("x", encoding="utf-8", newline="\n") as f:
        f.write(html)
    print(f"{len(expected)} matching decision bytes, SHA-256 {hashlib.sha256(expected).hexdigest()}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("wasm", "engine", "native", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    build(**vars(parser.parse_args()))
