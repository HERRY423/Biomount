"""Shared, offline access to byte-for-byte upstream parser inputs."""

import csv
import hashlib
from pathlib import Path

import pytest


@pytest.fixture
def upstream():
    root = Path(__file__).with_name("upstream")
    with (root / "sources.tsv").open(encoding="utf-8", newline="") as f:
        data = {row["file"]: row for row in csv.DictReader(f, delimiter="\t")}

    def checked(name):
        row = data[name]
        path = root / name
        assert path.parent == root and not path.is_symlink()
        assert row["source"].startswith("https://") and (root / row["license"]).is_file()
        assert hashlib.sha256(path.read_bytes()).hexdigest() == row["sha256"]
        return path

    return checked
