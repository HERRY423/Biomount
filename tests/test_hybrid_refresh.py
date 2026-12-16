"""Exercise the APP monitor's transport and capture gates without remote access."""

import gzip
from importlib.util import module_from_spec, spec_from_file_location
from io import BytesIO
import json
from pathlib import Path
import sys
from urllib.error import HTTPError

import pytest


CASE = Path(__file__).resolve().parents[1] / "examples/hybrid-discovery"
LOCAL = CASE / "local"


@pytest.fixture
def refresh(monkeypatch):
    for name in ("prepare", "refresh"):
        spec = spec_from_file_location(name, CASE / (name + ".py"))
        module = module_from_spec(spec)
        monkeypatch.setitem(sys.modules, name, module)
        spec.loader.exec_module(module)
    return module


def test_fixed_app_sources_and_retry(refresh, upstream, monkeypatch, tmp_path, capsys):
    opened, waits = [], []
    vcv = gzip.decompress(upstream("VCV000018088.62.xml.gz").read_bytes())

    def get(request, timeout):
        opened.append(request.full_url)
        if "clinvar" in request.full_url:
            return BytesIO(vcv)
        if "ensembl" in request.full_url:
            if len(opened) == 2:
                raise HTTPError(request.full_url, 500, "unavailable", {}, None)
            return BytesIO(gzip.decompress((LOCAL / "ensembl-app.json.gz").read_bytes()))
        if "gnomad" in request.full_url:
            assert "21-25891784-C-T" in json.loads(request.data)["query"]
            return (LOCAL / "gnomad.json").open("rb")
        assert "db=pubmed&id=1671712" in request.full_url
        return (LOCAL / "pubmed.xml").open("rb")

    monkeypatch.setattr(refresh, "urlopen", get)
    monkeypatch.setattr(refresh.time, "sleep", waits.append)
    out = tmp_path / "captured"
    refresh.refresh(out)
    assert "ensembl-app.json.gz: HTTP 500" in capsys.readouterr().err
    assert opened[2] == opened[1] + ";content-type=application/json"
    assert waits == [2] and len(opened) == 5
    assert gzip.decompress((out / "clinvar-current.xml.gz").read_bytes()) == vcv
    assert set(p.name for p in out.iterdir()) == set(refresh.INPUTS)
    with pytest.raises(ValueError, match="new directory"):
        refresh.refresh(out)
    assert len(opened) == 5


@pytest.mark.parametrize(("code", "attempts"), [(500, 4), (429, 4), (404, 1)])
def test_fetch_failure_names_the_source_and_leaves_no_candidate(refresh, tmp_path, monkeypatch, code, attempts):
    calls = []

    def unavailable(request, timeout):
        calls.append(request.full_url)
        if "clinvar" in request.full_url:
            return BytesIO(gzip.decompress((LOCAL / "clinvar-62.xml.gz").read_bytes()))
        if "ensembl" in request.full_url:
            return BytesIO(gzip.decompress((LOCAL / "ensembl-app.json.gz").read_bytes()))
        raise HTTPError(request.full_url, code, "unavailable", {}, None)

    monkeypatch.setattr(refresh, "urlopen", unavailable)
    monkeypatch.setattr(refresh.time, "sleep", lambda _: None)
    with pytest.raises(ValueError, match=rf"gnomad.json failed after {attempts} .*HTTP {code}"):
        refresh.refresh(tmp_path / "inputs")
    assert len(calls) == attempts + 2
    assert not list(tmp_path.iterdir())


def test_http_success_cannot_substitute_old_or_missing_evidence(refresh):
    old = gzip.decompress((LOCAL / "clinvar-2.xml.gz").read_bytes())
    with pytest.raises(ValueError, match="historical"):
        refresh.checked("clinvar-current.xml.gz", old)
    record = json.loads((LOCAL / "gnomad.json").read_bytes())
    record["errors"] = [{"message": "partial GraphQL response"}]
    with pytest.raises(ValueError, match="gnomAD"):
        refresh.checked("gnomad.json", json.dumps(record).encode())
    with pytest.raises(ValueError, match="Ensembl"):
        refresh.checked("ensembl-app.json.gz", b'{"id":"wrong"}')
    with pytest.raises(ValueError, match="PMID"):
        refresh.checked("pubmed.xml", b"<PubmedArticleSet><PubmedArticle/></PubmedArticleSet>")


def test_app_monitor_rejects_misbound_current_records(refresh, upstream):
    raw = gzip.decompress(upstream("VCV000018088.62.xml.gz").read_bytes())
    for old, new in [(b'GeneID="351"', b'GeneID="0"'), (b'Accession="NC_000021.9"', b'Accession="NC_000021.8"'),
                     (b'NumberOfSubmitters="12"', b'NumberOfSubmitters="unknown"')]:
        with pytest.raises(ValueError):
            refresh.checked("clinvar-current.xml.gz", raw.replace(old, new))
    ensembl = gzip.decompress((LOCAL / "ensembl-app.json.gz").read_bytes())
    for field, value in (("Parent", "bad"), ("id", "ENST00000346799"), ("version", 7),
                         ("type", "MANE_Plus_Clinical"), ("refseq_match", "NM_000484")):
        gene = json.loads(ensembl)
        next(t["MANE"][0] for t in gene["Transcript"] if t.get("MANE"))[field] = value
        with pytest.raises(ValueError, match="MANE"):
            refresh.checked("ensembl-app.json.gz", json.dumps(gene).encode())


@pytest.mark.parametrize("bad", [{"ac": True}, {"an": 0}, {"ac": -1}, {"ac": 4, "an": 2}, {"af": float("nan")},
                                {"af": float("inf")}, {"af": 0}, {"an": 1461620.0}, {"ac": None}])
def test_app_monitor_rejects_impossible_or_inconsistent_frequencies(refresh, bad):
    source = json.loads((LOCAL / "gnomad.json").read_bytes())
    source["data"]["variant"]["exome"].update(bad)
    with pytest.raises(ValueError, match="gnomAD"):
        refresh.checked("gnomad.json", json.dumps(source).encode())


def test_short_success_response_retried_before_any_capture(refresh, upstream, monkeypatch):
    raw = gzip.decompress(upstream("VCV000018088.62.xml.gz").read_bytes())
    short = BytesIO(raw[:-10])
    short.headers = {"Content-Length": str(len(raw))}
    replies = iter([short, BytesIO(raw)])
    monkeypatch.setattr(refresh, "urlopen", lambda request, timeout: next(replies))
    monkeypatch.setattr(refresh.time, "sleep", lambda _: None)
    assert refresh.fetch("clinvar-current.xml.gz") == raw
    with pytest.raises(ValueError, match="title"):
        refresh.checked("pubmed.xml", b"<PubmedArticleSet><PubmedArticle><MedlineCitation>"
                        b"<PMID>1671712</PMID></MedlineCitation></PubmedArticle></PubmedArticleSet>")
