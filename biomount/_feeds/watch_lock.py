"""Bind local manuscript identifiers to review labels, never to inferred assertions."""

import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import zlib

from . import execution
from .advisory_audit import MENTION, _TRANSCRIPT, _citations, _references
from .capture import _publish
from .claims import _unique
from .readset import claim_id

FORMAT = "biomount.manuscript-lock.v1"
MAX_SIZE = 4 << 20


class Bindings:
    def __init__(self, spec):
        if (not isinstance(spec, dict) or set(spec) != {"format", "manuscript_sha256", "bindings"}
                or spec["format"] != FORMAT or not isinstance(spec["bindings"], list)
                or not 1 <= len(spec["bindings"]) <= 10000):
            raise ValueError("expected a nonempty manuscript lock")
        self.expected = spec["manuscript_sha256"]
        self.mapped = defaultdict(set)
        for row in spec["bindings"]:
            if not isinstance(row, dict) or set(row) != {"line", "reference", "claim", "output"}:
                raise ValueError("invalid manuscript binding")
            line, ref = row["line"], row["reference"]
            if (type(line) is not int or line <= 0 or not isinstance(ref, str)
                    or not ref.isprintable() or " " in ref
                    or not (MENTION.fullmatch(ref) or _TRANSCRIPT.fullmatch(ref)
                            or (ref.startswith("doi:") and list(_citations(ref)) == [ref]))):
                raise ValueError("expected a positive line number and an exact stable identifier")
            pair = claim_id(row["claim"]), claim_id(row["output"])
            if pair in self.mapped[line, ref]:
                raise ValueError("duplicate manuscript binding")
            self.mapped[line, ref].add(pair)
        self.missing = set(self.mapped)
        self.digest = execution.digest(spec)

    def on_reference(self, number, ref):
        self.missing.discard((number, ref))
        return self.mapped.get((number, ref), ())

    def finish(self, checksum):
        if self.expected != checksum or self.missing:
            raise ValueError("manuscript or reference differs from lock, review bindings before relocking")


def load(path, expected):
    try:
        with path.open("rb") as f:
            raw = f.read(MAX_SIZE + 1)
        if len(raw) > MAX_SIZE:
            raise ValueError("lock too large")
        result = Bindings(json.loads(raw, object_pairs_hook=_unique))
    except (OSError, ValueError, RecursionError) as exc:
        raise ValueError("could not verify local manuscript lock") from exc
    if expected is not None and expected != result.digest:
        raise ValueError("manuscript lock does not match independent pin")
    return result


def command(argv):
    p = argparse.ArgumentParser(prog="bm claim lock", description=__doc__, allow_abbrev=False)
    p.add_argument("manuscript", type=Path)
    p.add_argument("--bind", nargs=4, metavar=("CLAIM", "LINE", "REFERENCE", "OUTPUT"),
                   action="append", required=True, help="repeat for each explicit claim and output label")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args(argv)
    spec = bind(args.manuscript, args.bind)
    _publish(args.out, spec)
    print(json.dumps({"lock_id": execution.digest(spec), "bindings": len(spec["bindings"])}))
    return 0


def bind(manuscript, declarations):
    rows = []
    for label, line, ref, output in declarations:
        if not line.isascii() or not line.isdigit() or len(line) > 12:
            raise ValueError("line numbers must be positive integers")
        if ref.lower().startswith("doi:"):
            ref = ref.lower()
        rows.append({"claim": label, "line": int(line), "reference": ref, "output": output})
    spec = {"format": FORMAT, "manuscript_sha256": None, "bindings": rows}
    bindings = Bindings(spec)
    checksum = hashlib.sha256()
    try:
        for number, _, refs in _references(manuscript, False, checksum, public_delta=True):
            for ref in refs:
                bindings.on_reference(number, ref)
    except (OSError, UnicodeError, EOFError, zlib.error) as exc:
        raise ValueError("cannot read local manuscript") from exc
    if bindings.missing:
        raise ValueError("one or more bindings have no exact reference on the specified line")
    spec["manuscript_sha256"] = checksum.hexdigest()
    from .projects import json_bytes
    if len(json_bytes(spec)) > MAX_SIZE:
        raise ValueError("lock exceeds 4 MiB")
    return spec
