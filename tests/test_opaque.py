"""Check pinned bytes independently of a genome build, parser, mounted filesystem or Arrow."""

import base64
from contextlib import ExitStack
import hashlib
import json
import os
import sys

import pytest

from biomount import brief_cli, columnar, columnar_blocks
from biomount.execution import digest
from biomount.projects import json_bytes


def test_opaque_upstream_vcf_bytes_are_never_projected_as_rows(tmp_path, upstream, monkeypatch, capsys):
    path = upstream("test_nist.b37_chr20_100kbp_at_10mb.vcf.gz")
    root = tmp_path / "private"
    monkeypatch.setitem(sys.modules, "pyarrow", None)
    prefix = ["--mode", "offline", "data", "columnar"]
    assert brief_cli.main(prefix + ["pack", str(path), "--out", str(root), "--extension",
                                    "vcf.gz", "--assembly", "GRCh37", "--release", "GIAB"]) == 0
    text = capsys.readouterr().out
    assert str(path) not in text and path.name not in text
    manifest = json.loads(text)
    data = path.read_bytes()
    assert manifest["table"]["sha256"] == hashlib.sha256(data).hexdigest()
    assert "rows" not in manifest["table"]
    pin = manifest["projection_id"]
    with columnar.open_bytes(root, expect=pin) as reader:
        assert reader.read_at(0, 40) == data[:40]
        assert reader.read() == data
    with pytest.raises(ValueError, match="closed"):
        reader.read_at(1, 1)
    with pytest.raises(ValueError, match="opaque"):
        with columnar.open_pinned(root, expect=pin):
            pytest.fail("a byte stream reached Arrow")
    assert brief_cli.main(prefix + ["verify", str(root)]) == 2
    assert brief_cli.main(prefix + ["verify", str(root), "--expect", pin]) == 0
    assert json.loads(capsys.readouterr().out) == manifest


@pytest.mark.parametrize("extension", columnar.EXTENSIONS)
def test_opaque_random_reads_and_proof_failure(tmp_path, extension):
    path = tmp_path / "source"
    data = bytes(range(256)) * 513
    path.write_bytes(data)
    out = tmp_path / "private"
    m = columnar.pack_bytes(path, out, extension=extension, release="test", assembly="T2T-CHM13")
    pin = m["projection_id"]
    with pytest.raises(ValueError):
        with columnar.open_bytes(out, expect="0" * 64):
            pytest.fail("accepted an unpinned object")
    with pytest.raises(ValueError):
        columnar.pack_bytes(path, out, extension=extension, release="test")
    path.write_bytes(b"new")
    start = columnar_blocks.BLOCK - 1
    with columnar.open_bytes(out, expect=pin) as reader:
        assert reader.read_at(start, 4) == data[start:start+4]
        assert reader.read_at(len(data), 1) == b""
        f = out / ("records." + extension)
        with f.open("r+b") as s:
            s.seek(start)
            s.write(b"x")
        with pytest.raises(ValueError):
            reader.read_at(start, 4)
        f.write_bytes(data)
        proof = out / "records.merkle"
        proof.write_bytes(bytes(proof.stat().st_size))
        with pytest.raises(ValueError):
            reader.read_at(start, 4)


def test_opaque_rejects_unsafe_or_mislabelled_metadata_even_when_resealed(tmp_path):
    path = tmp_path / "input"
    path.write_bytes(b"opaque")
    root = tmp_path / "packed"
    meta = columnar.pack_bytes(path, root, extension="bin", release="lab")
    assert str(tmp_path) not in (root / "manifest.json").read_text()
    del meta["projection_id"]
    for bad in (dict(profile="parquet"), dict(dataset="other"), dict(extension="../bam"),
                dict(extension="parquet"), dict(source={"release": "private\nname"}),
                dict(assembly="org/species"), dict(path="secret"), dict(table=dict(meta["table"], rows=0))):
        doc = dict(meta, **bad)
        pin = digest(doc)
        (root / "manifest.json").write_bytes(json_bytes(dict(doc, projection_id=pin)))
        with pytest.raises(ValueError, match="opaque"):
            with columnar.open_bytes(root, expect=pin):
                pytest.fail("unexpected opaque profile")
        if sys.platform == "linux":
            from biomount import backing
            with ExitStack() as stack, pytest.raises(ValueError, match="opaque"):
                backing._projection(stack, root, pin)


@pytest.mark.skipif(os.name != "posix", reason="symlinks and FIFOs")
def test_never_opens_fifo_or_follows_source_link(tmp_path):
    path = tmp_path / "data"
    os.mkfifo(path)
    link = tmp_path / "link"
    link.symlink_to(path)
    for p in (path, link):
        with pytest.raises(ValueError, match="regular file"):
            columnar.pack_bytes(p, tmp_path / "output", extension="bin", release="test")
    assert not (tmp_path / "output").exists()
    root = tmp_path / "packed"
    root.mkdir()
    os.mkfifo(root / "manifest.json")
    with pytest.raises(ValueError, match="regular projection"):
        with columnar.open_bytes(root, expect="0" * 64):
            pytest.fail("opened a non-regular manifest")


def test_page_service_uses_same_opaque_proofs(tmp_path):
    from biomount.daemon import _Pages
    src, out = tmp_path / "data", tmp_path / "local"
    src.write_bytes(b"public-test")
    pin = columnar.pack_bytes(src, out, extension="bin", release="test")["projection_id"]
    with ExitStack() as stack:
        page = _Pages(stack, out, pin)
        reply = page.read(dict(offset=2, length=4))
        assert base64.b64decode(reply["base64"]) == b"blic"
        assert reply["projection_id"] == pin
