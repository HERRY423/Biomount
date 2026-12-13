"""Offline tests for the explicit monthly retriever."""
import gzip
import hashlib
import importlib.util
import io
import json
from pathlib import Path

import pytest

spec = importlib.util.spec_from_file_location("clinvar_fetch", Path(__file__).with_name("fetch.py"))
fetch = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fetch)
MONTH = "2016-01"
TSV = b"#AlleleID\tClinicalSignificance\tReviewStatus\n1\texample\texample\n"


@pytest.fixture(autouse=True)
def offline(monkeypatch):
    monkeypatch.setenv("BIOMOUNT_MODE", "open")
    monkeypatch.setenv("BIOMOUNT_PRIVACY", "online")
    monkeypatch.setattr(fetch, "_open", lambda *args: pytest.fail("unexpected network"))


def test_catalog_has_one_pinned_download_for_each_month():
    items = json.loads(fetch.CATALOG.read_bytes())
    listings = json.loads(fetch.CATALOG.with_name("directories.json").read_bytes())["directories"]
    assert sorted(items) == [f"{y}-{m:02}" for y in range(2015, 2027) for m in range(1, 13)
                             if (y, m) != (2015, 1)]
    assert sum(fetch.select(items, k)["bytes"] for k in items) == 19_752_856_533
    for archive, listing in listings.items():
        assert listing["entries"] == sum(v["archive"] == archive for v in items.values())
    assert all(v["archive"] in listings for v in items.values())
    assert len({v["released"][:10] for v in items.values()}) == 143
    assert sum(m != v["released"][:7] for m, v in items.items()) == 22
    assert items[MONTH]["released"] == "2016-02-04 00:05:03"
    assert items["2026-12"]["sha256"] == "7d914c8f4bb038110e3a3f79ae6771459a0c4df5b457f72a484fd16cc0cbf647"


def test_only_explicit_public_months(tmp_path, monkeypatch):
    out = tmp_path / "out"
    for argv in ([], ["--month", MONTH], ["--out", str(out)]):
        with pytest.raises(SystemExit):
            fetch.main(argv)
    args = ["--out", str(out), "--month", MONTH]
    for bad in (MONTH, "2015-01", "../2016-01", "https://example.com"):
        assert fetch.main([*args, "--month", bad]) == 2
    monkeypatch.setenv("BIOMOUNT_MODE", "restricted")
    assert fetch.main(args) == 2
    monkeypatch.setenv("BIOMOUNT_MODE", "open")
    monkeypatch.setenv("BIOMOUNT_PRIVACY", "local")
    assert fetch.main(args) == 2
    assert not out.exists()


def test_catalog_cannot_redirect_or_choose_filename(tmp_path, monkeypatch):
    item = json.loads(fetch.CATALOG.read_bytes())[MONTH]
    catalog = tmp_path / "index.json"
    monkeypatch.setattr(fetch, "CATALOG", catalog)
    for change in ({"url": "https://example.com/data"}, {"name": "../data"}, {"sha256": None}):
        catalog.write_text(json.dumps({MONTH: {**item, **change}}))
        assert fetch.main(["--month", MONTH, "--out", str(tmp_path / "out")]) == 2


def run_mock(tmp_path, monkeypatch, fault=None):
    item = json.loads(fetch.CATALOG.read_bytes())[MONTH]
    payload = gzip.compress(TSV, mtime=0)
    if fault == "gzip":
        payload = payload[:-5]
    item.update(bytes=len(payload), sha256=hashlib.sha256(payload).hexdigest())
    if fault == "digest":
        item["sha256"] = "a" * 64
    catalog = tmp_path / "index.json"
    catalog.write_text(json.dumps({MONTH: item}))
    monkeypatch.setattr(fetch, "CATALOG", catalog)
    response = io.BytesIO(payload[:-1] if fault == "partial" else payload)
    response.status = 200
    response.geturl = lambda: "https://example.com" if fault == "redirect" else item["url"]
    response.headers = {"Content-Length": str(len(payload))}
    monkeypatch.setattr(fetch, "_open", lambda url: response)
    out = tmp_path / "out"
    result = fetch.main(["--month", MONTH, "--out", str(out)])
    return result, out, item


def test_verified_files_and_no_overwrite(tmp_path, monkeypatch):
    result, out, item = run_mock(tmp_path, monkeypatch)
    assert result == 0
    assert gzip.decompress((out / item["name"]).read_bytes()) == TSV
    report = json.loads((out / (item["name"] + ".json")).read_bytes())
    assert report["rows"] == 1 and report["sha256"] == item["sha256"]
    assert report["uncompressed_sha256"] == hashlib.sha256(TSV).hexdigest()
    monkeypatch.setattr(fetch, "_open", lambda *_: pytest.fail("must not overwrite"))
    assert fetch.main(["--month", MONTH, "--out", str(out)]) == 2


@pytest.mark.parametrize("fault", ["partial", "digest", "redirect", "gzip"])
def test_corrupt_or_redirected_download_is_never_published(tmp_path, monkeypatch, fault):
    result, out, _ = run_mock(tmp_path, monkeypatch, fault)
    assert result == 2 and not out.exists()
    assert list(tmp_path.iterdir()) == [tmp_path / "index.json"]
