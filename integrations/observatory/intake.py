"""Check local source, schema and terms pins. No data parsing, publication or license grant."""

import argparse
import hashlib
import json
from pathlib import Path
import re

LOCAL = ("gnomad", "gencode", "ensembl", "uniprot", "reactome", "go", "hpo", "mondo", "civic", "pharmgkb", "cpic")


def _unique(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("duplicate schema key")
    return result


def _check(path, expected, *, schema=False):
    if not path.is_file() or path.is_symlink():
        raise ValueError("supply a regular local file")
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        if schema:
            raw = stream.read(1048577)
            if len(raw) > 1048576:
                raise ValueError("schema exceeds 1 MiB")
            digest.update(raw)
        else:
            for block in iter(lambda: stream.read(1 << 20), b""):
                digest.update(block)
        size = stream.tell()
    if not size or digest.hexdigest() != expected:
        raise ValueError("missing bytes or fingerprint mismatch")
    if schema:
        spec = json.loads(raw.decode("utf-8"), object_pairs_hook=_unique)
        if (not isinstance(spec, dict) or spec.get("type") != "object"
                or not isinstance(spec.get("properties"), dict) or not spec["properties"]):
            raise ValueError("expected a row schema with named properties")
    return {"bytes": size, "sha256": expected}


def check(provider, version, directory, pins):
    if provider not in LOCAL or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._+-]{0,95}", version):
        raise ValueError("unknown provider or invalid version")
    if directory.is_symlink() or not directory.is_dir():
        raise ValueError("expected a local directory")
    files = {name: _check(directory / name, pins[name], schema=name == "schema.json")
             for name in ("source", "schema.json", "terms.txt")}
    return {"provider": provider, "version": version, "files": files,
            "scope": "local_only", "content_validated": False, "redistribution_approved": False}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("provider", choices=LOCAL)
    parser.add_argument("version")
    parser.add_argument("directory", type=Path)
    parser.add_argument("--data-sha256", required=True)
    parser.add_argument("--schema-sha256", required=True)
    parser.add_argument("--terms-sha256", required=True)
    args = parser.parse_args()
    pins = {"source": args.data_sha256, "schema.json": args.schema_sha256, "terms.txt": args.terms_sha256}
    print(json.dumps(check(args.provider, args.version, args.directory, pins), sort_keys=True))
