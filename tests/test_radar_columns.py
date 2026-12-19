"""The alternative wheel is a controlled benchmark, never the default catalog."""

import bz2
import json
from pathlib import Path
import shutil
import subprocess
import zlib

import pytest

from benchmarks.radar_columns import build_columns as lab
from biomount import delta_shards as shards


def test_five_second_sample_is_the_reviewed_output(tmp_path):
    from benchmarks import radar_startup

    page = Path(lab.__file__).with_name("first-screen.txt").read_bytes()
    radar_startup.check_text(page)
    assert lab.digest(page) == "24e21b1f72927fadc59d79ddc12d75864c1224160e6078a6c78c9693b8d92371"
    radar_startup.sample(tmp_path)
    assert (tmp_path / "cohort.vcf").read_bytes().count(b"\n") >= 1059


def make_page(rows):
    raw = bz2.compress(json.dumps(rows).encode())
    idx = b"".join(lab.KEY.pack(shards.ordered(key)) for key, _ in rows)
    return raw, lab.pack(raw, idx, 0, len(rows))


def test_column_packing_keeps_exact_clinical_fields_and_falls_back_by_page():
    event = dict(after="Benign", allele_id="17271", before="Conflicting classifications of pathogenicity",
                 hgnc="HGNC:12687", id="VCV000002232", kind="conflict_to_tier", source="clinvar")
    pair = [["GRCh38:3-10149921-C-T", [event]], [event["id"], [event]]]
    original, packed = make_page(pair)
    assert packed.startswith(b"BM1") and packed != original
    dictionary, lanes = zlib.decompress(packed[3:]).split(b"\n", 1)
    assert json.loads(dictionary) == [[event[k] for k in ("after", "before", "kind", "hgnc")]]
    assert lab.ROW.unpack(lanes[::2]) == (17271, 2232, 0)
    assert lab.ROW.unpack(lanes[1::2]) == (17271, 0, 0)
    for extra in (["GRCh38:1-124-AG-A", [event]], ["GRCh38:1-123-A-G", [event, event]]):
        old, new = make_page([*pair, extra])
        assert old == new
    with pytest.raises(ValueError, match="wrong VCV"):
        make_page([["VCV000000001", [event]]])
    with pytest.raises(ValueError, match="unrecognized clinical"):
        make_page([[event["id"], [dict(event, extension="new field")]]])
    with pytest.raises(ValueError, match="identifier"):
        make_page([[event["id"], [dict(event, allele_id="017271")]]])


def test_layout_builder_rejects_unknown_archive_before_extracting(tmp_path):
    for name in ("biomount-0.4.1.tar.gz", "biomount-0.4.1-py3-none-any.whl"):
        (tmp_path / name).write_bytes(b"unknown")
    with pytest.raises(ValueError, match="unrecognized inputs"):
        lab.build(tmp_path, tmp_path / "output")
    assert not (tmp_path / "output").exists()


@pytest.mark.skipif(not shutil.which("git"), reason="requires git for staging the experimental source")
def test_experimental_reader_patch_applies_to_a_copy_only(tmp_path):
    target = tmp_path / "biomount/_feeds/delta_shards.py"
    target.parent.mkdir(parents=True)
    target.write_bytes(Path(shards.__file__).read_bytes())
    patch = Path(lab.__file__).with_name("reader.patch")
    assert lab.digest(patch.read_bytes()) == lab.READER
    assert lab.CATALOG == shards.BUNDLED_PIN
    subprocess.run(["git", "apply", "--check", "--whitespace=error-all", str(patch)], cwd=tmp_path, check=True)
    assert target.read_bytes() == Path(shards.__file__).read_bytes()
