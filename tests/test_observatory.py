"""Public candidates use typed Parquet. Trust, reproducibility and coverage are separate checks."""

import json
from pathlib import Path
import shutil

import pytest

from biomount import brief_cli, observatory as obs
from biomount.projects import json_bytes
from biomount.execution import digest
from examples.observatory.demo import inputs

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def pair(tmp_path):
    inputs(tmp_path)
    return tmp_path / "baseline", tmp_path / "current"


@pytest.fixture
def candidate(tmp_path, pair):
    pytest.importorskip("pyarrow")
    path = tmp_path / "candidate"
    obs.build(*pair, "2026-12-12", path)
    return path


def manifest(folder):
    return json.loads((folder / "manifest.json").read_bytes())


def reseal(folder, obj):
    obj.pop("release_id")
    obj["release_id"] = digest(obj)
    (folder / "manifest.json").write_bytes(json_bytes(obj))


def test_check_first_collection_before_upload(pair):
    first = obs.inspect_inputs(pair[0], scope="sample")
    assert set(first) == set(obs.INPUTS)
    assert first["retractions"]["rows"] == 2
    assert first["clinvar"]["sha256"] == obs.local._hash(pair[0] / "clinvar.xml.gz").split(":")[1]
    with pytest.raises(ValueError, match="coverage floor"):
        obs.inspect_inputs(pair[0])
    data = pair[0] / "hgnc.tsv"
    data.write_bytes(data.read_bytes().rstrip() + b"\n" + data.read_bytes().splitlines()[1])
    with pytest.raises(ValueError, match="duplicate hgnc"):
        obs.inspect_inputs(pair[0], "sample")


def test_replay_and_triage_are_local(candidate, pair, capsys):
    m = manifest(candidate)
    assert m["scope"] == "sample" and set(m["sources"]) == set(obs.INPUTS)
    assert not m["sources"]["hgnc"]["objects"]
    args = ["--mode", "offline", "data", "observatory", "verify", str(candidate), "--expect", m["release_id"],
            "--baseline", str(pair[0]), "--current", str(pair[1]),
            "--rules", str(ROOT / "examples/hybrid-discovery/claims.json")]
    assert brief_cli.main(args) == 0
    raw = capsys.readouterr().out
    result = json.loads(raw)
    assert "app-review-and-frequency" not in raw and "local_review" not in m
    assert result["local_review"] == {"candidate_rule_ordinals": [1], "rules": 1, "watched_vcvs": 1}
    assert result["replayed"] and "sigstore" not in result
    assert result["counts"]["retractions"] == {"current_only": 1, "baseline_only": 1, "changed": 0, "unchanged": 1}
    assert brief_cli.main(args + ["--require-full"]) == 2
    with pytest.raises(ValueError, match="unexpected release ID"):
        obs.verify(candidate, expect="0" * 64)
    with pytest.raises(ValueError, match="requires both"):
        obs.verify(candidate, baseline=pair[0])
    # A rewrapped source with an unchanged projection still has a different source identity.
    table = pair[0] / "hgnc.tsv"
    table.write_bytes(table.read_bytes().replace(b"amyloid beta", b"amyloid  beta"))
    with pytest.raises(ValueError, match="differs from input replay"):
        obs.verify(candidate, baseline=pair[0], current=pair[1])


def test_rebuild_stable_and_unchanged_batches_keep_only_current_notices(tmp_path, pair, candidate):
    second = tmp_path / "second"
    assert obs.build(*pair, "2026-12-12", second)["release_id"] == manifest(candidate)["release_id"]
    same = tmp_path / "unchanged"
    current = tmp_path / "repack"
    shutil.copytree(pair[0], current)
    obs.build(pair[0], current, "2026-12-12", same)
    m = manifest(same)
    assert len(list((same / "objects").iterdir())) == 1
    assert m["sources"]["retractions"]["current_events"] is True
    assert m["sources"]["retractions"]["objects"][0]["rows"] == 2
    assert not any(info["objects"] for key, info in m["sources"].items() if key != "retractions")
    result = obs.verify(same, baseline=pair[0], current=current)
    assert all(item["unchanged"] >= 1 for item in result["counts"].values())
    # Legacy delta-only releases could omit the empty objects directory.
    legacy = tmp_path / "legacy"
    legacy.mkdir()
    m["sources"]["retractions"].pop("current_events")
    m["sources"]["retractions"]["objects"] = []
    m["sources"]["clinvar"].pop("allele_projection")
    reseal(legacy, m)
    assert obs.verify(legacy, baseline=pair[0], current=current)["replayed"]
    with obs.watch_index(legacy, expect=m["release_id"], require_full=False) as leads:
        assert not leads.info["current_events"] and not leads.get("doi:10.0000/demo1001")


def test_no_partial_or_ambiguous_build(candidate, tmp_path, pair):
    new = tmp_path / "new"
    with pytest.raises(ValueError, match="coverage floor"):
        obs.build(*pair, "2026-12-12", new, "full")
    assert not new.exists()
    with pytest.raises(ValueError, match="distinct"):
        obs.build(pair[0], pair[0], "2026-12-12", new)
    with pytest.raises(ValueError, match="immutable"):
        obs.build(*pair, "2026-12-12", candidate / "new")
    (pair[1] / "retractions.csv").write_text("corrupt")
    with pytest.raises(ValueError):
        obs.build(*pair, "2026-12-12", new)
    assert not new.exists()


def test_continuity_requires_same_input_on_all_sources(candidate, tmp_path, pair):
    next_period, gap = tmp_path / "next", tmp_path / "gap"
    third = tmp_path / "third"
    shutil.copytree(pair[1], third)
    obs.build(pair[1], third, "2026-12-19", next_period)
    prior = manifest(candidate)["release_id"]
    assert obs.verify(next_period, previous=candidate, previous_id=prior)["previous_release_id"] == prior
    with pytest.raises(ValueError, match="earlier"):
        obs.verify(candidate, previous=next_period)
    with pytest.raises(ValueError, match="release ID"):
        obs.verify(next_period, previous=candidate, previous_id="0" * 64)
    obs.build(pair[0], third, "2026-12-19", gap)
    with pytest.raises(ValueError, match="does not continue"):
        obs.verify(gap, previous=candidate)


def test_no_unbound_files_and_no_silent_downgrade(candidate):
    extra = candidate / "notes"
    extra.write_text("not a release artifact")
    with pytest.raises(ValueError, match="unexpected"):
        obs.verify(candidate)
    extra.unlink()
    signature = candidate / "manifest.sigstore.json"
    signature.write_text("{}")
    with pytest.raises(ValueError, match="trusted-root"):
        obs.verify(candidate)
    root = candidate.parent / "root.json"
    root.write_text("{}")
    with pytest.raises(ValueError, match="inclusion proof"):
        obs.verify(candidate, trusted_root=root)
    signature.unlink()
    shard = next((candidate / "objects").iterdir())
    shard.write_bytes(shard.read_bytes()[:-1])
    with pytest.raises(ValueError, match="corrupt Parquet"):
        obs.verify(candidate)
    shard.unlink()
    with pytest.raises(ValueError, match="missing observation objects"):
        obs.verify(candidate)


def test_reject_rehashed_unexpected_fields(candidate):
    m = manifest(candidate)
    obj, = m["sources"]["clinvar"]["objects"]
    path = candidate / "objects" / (obj["sha256"] + ".parquet")
    row, = obs._read_object(path, obj)
    unsafe = {**json.loads(row["after"]), "note": "not a public field"}
    row["after"] = obs._compact(unsafe)
    path.unlink()
    m["sources"]["clinvar"]["objects"] = list(obs._write_objects(candidate / "objects", [row]))
    reseal(candidate, m)
    with pytest.raises(ValueError, match="projection columns"):
        obs.verify(candidate)


def test_same_source_cannot_yield_invented_changes(candidate):
    m = manifest(candidate)
    info = m["sources"]["clinvar"]
    info["current"] = info["baseline"]
    reseal(candidate, m)
    with pytest.raises(ValueError, match="identical source files"):
        obs.verify(candidate)


def test_sharding_limits_and_order(pair, tmp_path, monkeypatch):
    pytest.importorskip("pyarrow")
    monkeypatch.setattr(obs, "MAX_ROWS", 1)
    path = tmp_path / "split"
    obs.build(*pair, "2026-12-12", path)
    m = manifest(path)
    objects = m["sources"]["retractions"]["objects"]
    assert len(objects) == 3
    objects.reverse()
    reseal(path, m)
    with pytest.raises(ValueError, match="unordered"):
        obs.verify(path)


def test_full_requires_overlap_and_all_sources(pair, tmp_path, monkeypatch):
    pytest.importorskip("pyarrow")
    monkeypatch.setattr(obs, "FLOORS", dict.fromkeys(obs.INPUTS, 1))
    dest = tmp_path / "published"
    with pytest.raises(ValueError, match="shared keys"):
        obs.build(*pair, "2026-12-12", dest, "full")
    assert not dest.exists()
    shutil.copyfile(pair[0] / "retractions.csv", pair[1] / "retractions.csv")
    obs.build(*pair, "2026-12-12", dest, "full")
    assert obs.verify(dest, require_full=True)["scope"] == "full"
    m = manifest(dest)
    m["sources"].pop("hgnc")
    reseal(dest, m)
    with pytest.raises(ValueError, match="manifest fields"):
        obs.verify(dest, require_full=True)


def test_watch_real_vcf_requires_trust_and_full_scope(candidate, upstream, capsys):
    path = upstream("test_nist.b37_chr20_100kbp_at_10mb.vcf.gz")
    ident = manifest(candidate)["release_id"]
    base = ["watch", str(path), "--observatory", str(candidate)]
    assert brief_cli.main(base) == 2
    assert "--expect" in capsys.readouterr().err
    assert brief_cli.main(base + ["--expect", ident]) == 2
    assert "full-scope" in capsys.readouterr().err
    flags = ["--allow-sample", "--expect", ident]
    assert brief_cli.main(base + flags + ["--fail-on", "incomplete"]) == 1
    result = json.loads(capsys.readouterr().out)
    assert result["observatory"]["scope"] == "sample" and result["observatory"]["pinned"]
    assert result["summary"]["unassessed_records"] == 221 and result["summary"]["unchanged"] == 0
    assert brief_cli.main(base + flags + ["--max-age-days", "-1"]) == 2
    assert "stale" in capsys.readouterr().err


def test_block_reads_preserve_bytes_and_line_boundaries(upstream):
    import gzip
    import hashlib
    import io
    from biomount.advisory_audit import _lines

    source = gzip.decompress(upstream("clinvar_20261208_papu.vcf.gz").read_bytes())
    block = 256 << 10
    across = b"a" * (block-1) + "标签".encode() + b"b" * (2*block) + b"\r\n"
    for raw in (b"", b"\n", b"\n\n", source, across + source, b"\r\n" + across + b"last",
                b"x" * (block-1) + b"\n\n" + b"x" * block):
        checksum = hashlib.sha256()
        assert list(_lines(io.BytesIO(raw), checksum)) == [r.decode().removesuffix("\n") for r in io.BytesIO(raw)]
        assert checksum.digest() == hashlib.sha256(raw).digest()
    with pytest.raises(UnicodeDecodeError):
        list(_lines(io.BytesIO(source + b"\xf0"), hashlib.sha256()))


def test_bgzf_agrees_with_gzip_including_corrupt_members(tmp_path, upstream):
    import gzip
    import hashlib
    from biomount.advisory_audit import _input, _references

    pytest.importorskip("pyarrow")
    original = upstream("clinvar_20261208_papu.vcf.gz")
    wanted = gzip.decompress(original.read_bytes())
    for columnar in (True, False):
        with _input(original, columnar) as stream:
            assert stream.read() == wanted
        checksum = hashlib.sha256()
        assert len(list(_references(original, True, checksum, public_delta=columnar))) == 2406
        assert checksum.digest() == hashlib.sha256(wanted).digest()
    raw = original.read_bytes()
    # The block size field includes the header and trailer. Flip one CRC
    # byte of a complete block and truncate a later block in a separate case.
    trailer = int.from_bytes(raw[16:18], "little") + 1 - 8
    path = tmp_path / "bad.vcf.gz"
    for data in (raw[:trailer] + bytes([raw[trailer] ^ 1]) + raw[trailer+1:], raw[:-100]):
        path.write_bytes(data)
        for columnar in (True, False):
            with pytest.raises((OSError, EOFError)):
                list(_references(path, True, hashlib.sha256(), public_delta=columnar))


def test_clinvar_numeric_id_prefilter_matches_full_scan(candidate, tmp_path, upstream, monkeypatch):
    from biomount.advisory_audit import Index

    original = upstream("clinvar_20261208_papu.vcf.gz")
    mixed = tmp_path / "mixed.vcf"
    mixed.write_text(
        "##source=ClinVar\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        + "".join(f"1\t1\t{key}\tA\tC\t.\t.\t{info}\n" for key, info in (
            ("18088", "."), ("000000018088", "."), ("18088;8", "."),
            ("1", "VCV=VCV000018088"), ("2", "VariationID=18088"),
            ("3", "VRS_ID=ga4gh:VA." + "a" * 32), ("4", "."), (".", "."))),
        encoding="utf-8")
    pin = manifest(candidate)["release_id"]
    with obs.watch_index(candidate, expect=pin, require_full=False) as leads:
        assert leads.vcv_ids(0) is None and "000018088" in leads.vcv_ids()
        index = Index({"feed_id": pin}, observations=leads)
        queries = []
        lookup = leads.get
        monkeypatch.setattr(leads, "get", lambda k, default: queries.append(k) or lookup(k, default))
        fast = index.mentions(original, vcf=True)
        assert fast["summary"]["uncovered"] == 2406 and not queries
        edge = index.mentions(mixed, vcf=True, labels=True)
        assert edge["summary"]["review"] == 5 and edge["summary"]["unassessed_records"] == 1
        assert "VCV000000004" not in queries and any(k.startswith("ga4gh:") for k in queries)
        monkeypatch.setattr(leads, "vcv_ids", lambda: None)
        assert index.mentions(original, vcf=True) == fast
        assert index.mentions(mixed, vcf=True, labels=True) == edge
        assert "VCV000000004" in queries


def test_legacy_crossref_doi_keeps_its_entire_suffix(pair, upstream, tmp_path):
    from biomount.advisory_audit import Index, _citations
    from biomount.observatory_sources import DOI

    response = json.loads(upstream("crossref-glia1.json").read_bytes())
    doi = response["message"]["items"][0]["DOI"]
    assert DOI.fullmatch(doi)
    assert list(_citations("Reference (" + doi.upper() + ").")) == ["doi:" + doi]
    assert not list(_citations("10.1002/prefix<invalid>3.0.co;2-b"))
    assert not DOI.fullmatch("10.1002/prefix<script>")
    pytest.importorskip("pyarrow")
    # Exercise the pinned reader with this public identifier and a sample event.
    changes = pair[1] / "retractions.csv"
    changes.write_text(changes.read_text().replace("10.0000/demo1002", doi))
    out = tmp_path / "candidate"
    meta = obs.build(*pair, "2026-12-12", out)
    text = tmp_path / "paper.txt"
    text.write_text("doi:" + doi + "\n" + doi.partition("<")[0])
    with obs.watch_index(out, expect=meta["release_id"], require_full=False) as leads:
        audit = Index({"feed_id": meta["release_id"]}, observations=leads).mentions(text, labels=True)
    assert audit["summary"]["review"] == audit["summary"]["uncovered"] == 1
    assert audit["findings"][0]["record"] == "line-1"


def test_pmc_bibliography_scans_bare_dois_without_guessing_numeric_pmids(upstream):
    from hashlib import sha256
    from biomount.advisory_audit import _references

    path = upstream("PMC4985612.1.txt")
    hashed = sha256()
    refs = [key for _, _, keys in _references(path, False, hashed, public_delta=True) for key in keys]
    assert hashed.hexdigest() == sha256(path.read_bytes()).hexdigest()
    assert [key for key in refs if key.startswith("PMID:")] == ["PMID:26681312"]
    assert [key for key in refs if key.startswith("doi:")].count("doi:10.1101/gr.229102") == 2
    assert "doi:10.1056/nejmsr1501341" in refs
    assert len(refs) == 33 and len(set(refs)) == 32


def test_pmc_chapter_note_is_not_part_of_a_doi(upstream):
    from biomount.advisory_audit import _citations

    text = upstream("PMC4796320.1.txt").read_text(encoding="utf-8")
    line, = (line for line in text.splitlines() if "mb1910s89(Chapter" in line)
    assert list(_citations(line)) == ["doi:10.1002/0471142727.mb1910s89"]
    assert not list(_citations("doi:10.0000/chapter(12 truncated"))
    assert list(_citations("(doi:10.0000/chapter(12).)")) == ["doi:10.0000/chapter(12)"]


def test_citation_links_and_punctuation_preserve_identifier_boundaries(candidate, tmp_path):
    from hashlib import sha256
    from biomount.advisory_audit import Index, _references

    paper = tmp_path / "paper.txt"
    paper.write_text(
        "(10.0000/DEMO1001). https://doi.org/10.0000/demo1002.\n"
        "http://dx.doi.org/10.1234/title(1) https://pubmed.ncbi.nlm.nih.gov/12345/\n"
        "https://www.ncbi.nlm.nih.gov/pubmed/99999?format=pubmed\n"
        "https://other.invalid/10.0000/demo1002 doiXorg/10.0000/demo1002 10.1000/4\n"
        "X10.1234/prose https://pubmed.ncbi.nlm.nih.gov/456abc 10.1234/" + "a" * 241)
    refs = [keys for _, _, keys in _references(paper, False, sha256(), public_delta=True)]
    assert refs == [["doi:10.0000/demo1001", "doi:10.0000/demo1002"],
                    ["PMID:12345", "doi:10.1234/title(1)"], ["PMID:99999"]]
    assert not list(_references(paper, False, sha256()))
    pin = manifest(candidate)["release_id"]
    with obs.watch_index(candidate, expect=pin, require_full=False) as leads:
        result = Index({"feed_id": pin}, observations=leads).mentions(paper)
    assert result["summary"]["review"] == 2 and result["summary"]["matches"] == 0
    assert all(f["reason"] == "identifier_only" for f in result["findings"])


def test_watch_parquet_leads_are_not_verified_matches(candidate, tmp_path, capsys):
    private = tmp_path / "private.md"
    private.write_text("VCV000018088.2 VCV000018088.62 HGNC:1 NM_000001.1 ENST00000000001.1\n"
                       "doi:10.0000/demo1002. DOI:10.0000/DEMO1001\nPMID:99999")
    args = ["watch", str(private), "--observatory", str(candidate), "--expect", manifest(candidate)["release_id"],
            "--allow-sample", "--fail-on", "review"]
    assert brief_cli.main(args) == 1
    raw = capsys.readouterr().out
    assert not any(k in raw for k in ("private.md", "VCV000018088", "demo1002", "99999", "NM_000001"))
    result = json.loads(raw)
    assert result["summary"]["already_current"] == 1 and result["summary"]["uncovered"] == 1
    assert result["summary"]["matches"] == result["summary"]["unchanged"] == 0
    assert sorted(f["field"] for f in result["findings"]) == [
        "clinvar.vcv", "literature.event", "literature.event", "mane.transcript"]
    out = tmp_path / "review"
    assert brief_cli.main(args + ["--show-local-labels", "--out", str(out)]) == 1
    assert "demo1002" not in capsys.readouterr().out
    detail = json.loads((out / "audit.json").read_bytes())
    assert any(f.get("after") and f["after"].get("nature") == "Retraction" for f in detail["findings"])
    assert detail.pop("audit_id") == digest(detail)


def test_watch_joins_old_gene_and_original_pmid_only(tmp_path, pair, capsys):
    pytest.importorskip("pyarrow")
    current = pair[1]
    hgnc = current / "hgnc.tsv"
    hgnc.write_text(hgnc.read_text().replace("\tAPP\t", "\tAPP2\t"))
    changes = current / "retractions.csv"
    changes.write_text("Record ID,OriginalPaperDOI,OriginalPaperPubMedID,RetractionNature,RetractionDate,RetractionPubMedID\n"
                       "1000,10.0000/demo0,,Correction,2025-01-01,\n1002,10.0000/demo1002,12345,Reinstatement,2025-01-02,23456\n")
    directory = tmp_path / "candidate"
    info = obs.build(*pair, "2026-12-12", directory)
    doc = tmp_path / "draft.txt"
    doc.write_text("HGNC:620 ENSG00000142192\nPMID: 12345\nPMID:23456")
    args = ["watch", str(doc), "--observatory", str(directory), "--expect", info["release_id"], "--allow-sample"]
    assert brief_cli.main(args) == 0
    result = json.loads(capsys.readouterr().out)
    assert [f["field"] for f in result["findings"]] == ["gene.record", "literature.event"]
    assert result["summary"]["uncovered"] == 1


def test_watch_detached_observatory_signature_precedes_private_reads(tmp_path, candidate, capsys):
    import subprocess
    from biomount import claim_signing
    if not shutil.which("ssh-keygen"):
        pytest.skip("OpenSSH unavailable")
    key, proof, allowed = (tmp_path / k for k in ("key", "manifest.sig", "allowed_signers"))
    subprocess.run(["ssh-keygen", "-q", "-t", "ed25519", "-f", key, "-N", ""], check=True)
    allowed.write_text("publisher,other " + key.with_suffix(".pub").read_text())
    data = (candidate / "manifest.json").read_bytes()
    proof.write_bytes(claim_signing.sign("observatory", data, "publisher", key))
    private = tmp_path / "private.vcf"
    private.write_text("##reference=hg38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                       "21\t1\tVCV000018088.2\tG\tA\t.\t.\t.\n")
    args = ["watch", str(private), "--observatory", str(candidate), "--allow-sample",
            "--signature", str(proof), "--allowed-signers", str(allowed), "--identity"]
    assert brief_cli.main(args + ["publisher"]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["summary"]["review"] == 1 and result["observatory"]["openssh_sha256"]
    assert not result["observatory"]["pinned"]
    assert brief_cli.main(args + ["other"]) == 2
    assert "signature" in capsys.readouterr().err
    proof.write_bytes(claim_signing.sign("report", data, "publisher", key))
    assert brief_cli.main(args + ["publisher"]) == 2
    assert "signature" in capsys.readouterr().err
    proof.write_bytes(claim_signing.sign("observatory", data, "publisher", key))
    private.unlink()
    next((candidate / "objects").iterdir()).write_bytes(b"bad")
    assert brief_cli.main(args + ["publisher"]) == 2
    assert "corrupt Parquet shard" in capsys.readouterr().err


def test_graph_watch_includes_non_decisive_and_negated_leaves(tmp_path):
    from biomount import claim_v3
    graph = claim_v3.migrate((ROOT / "examples/hybrid-discovery/claims.json").read_bytes())
    key = graph["claims"][0]["root"]
    graph["nodes"]["negated"] = {"not": key}
    graph["claims"].append({"id": "reverse", "root": "negated"})
    path = tmp_path / "graph.json"
    path.write_bytes(json_bytes(graph))
    assert obs._dependencies(path) == (2, {"VCV000018088": {1, 2}})


def test_unchanged_retraction_is_a_current_notice_not_a_new_event(tmp_path, pair, capsys):
    pytest.importorskip("pyarrow")
    for root in pair:
        with (root / "retractions.csv").open("a") as out:
            out.write("999,10.1000/old,12345,Retraction,2019-03-01\n")
    bundle = tmp_path / "weekly"
    pin = obs.build(*pair, "2026-12-15", bundle)["release_id"]
    bib = tmp_path / "draft.bib"
    bib.write_text("@article{old, doi={10.1000/old}, pmid={12345}}\n")
    review = tmp_path / "private"
    assert brief_cli.main(["watch", str(bib), "--observatory", str(bundle), "--expect", pin, "--allow-sample",
                           "--show-local-labels", "--out", str(review), "--fail-on", "review"]) == 1
    assert "10.1000" not in capsys.readouterr().out
    audit = json.loads((review / "audit.json").read_bytes())
    row, = audit["findings"]
    assert row["stratum"] == "unchanged" and row["state"] == "review"
    assert row["before"] == row["after"] and row["after"]["nature"] == "Retraction"
    assert audit["literature_notices"] == {"Retraction": 1}
    assert audit["summary"]["matches"] == audit["summary"]["unchanged"] == 0
    broken = manifest(bundle)
    broken["sources"]["retractions"].pop("current_events")
    reseal(bundle, broken)
    with pytest.raises(ValueError, match="shard count"):
        obs.verify(bundle)


def test_history_includes_older_changes_but_checks_every_pin_before_private_io(pair, tmp_path, capsys):
    pytest.importorskip("pyarrow")
    a, b = pair
    c = tmp_path / "next"
    shutil.copytree(b, c)
    first, second = tmp_path / "first", tmp_path / "second"
    start = obs.build(a, b, "2026-12-01", first)["release_id"]
    end = obs.build(b, c, "2026-12-08", second)["release_id"]
    paper = tmp_path / "study.md"
    paper.write_text("VCV000018088.2 doi:10.0000/demo1002")
    flags = ["watch", str(paper), "--observatory", str(second), "--allow-sample", "--expect", end]
    assert brief_cli.main(flags) == 0
    single = json.loads(capsys.readouterr().out)
    assert single["summary"]["review"] == single["summary"]["uncovered"] == 1
    prior = ["--since", "2026-12", "--prior", str(first), start]
    assert brief_cli.main(flags + prior) == 0
    historical = json.loads(capsys.readouterr().out)
    assert historical["observatory"]["release_ids"] == [start, end]
    assert historical["summary"]["review"] == 2 and historical["summary"]["uncovered"] == 0
    assert sorted(f["observed"] for f in historical["findings"]) == ["2026-12-01", "2026-12-08"]
    flags[1] = str(tmp_path / "never-opened.md")
    for bad, expected in ((prior[:-1]+["0"*64], "unexpected release ID"), (prior[:2], "insufficient"),
                          (["--since", "2025-12"], "12 observation months")):
        assert brief_cli.main(flags + bad) == 2
        assert expected in capsys.readouterr().err
    for observed, old, new, why in (("2026-12-09", b, c, "missing weekly"),
                                    ("2026-12-08", a, b, "does not continue")):
        path = tmp_path / observed
        pin = obs.build(old, new, observed, path)["release_id"]
        with pytest.raises(ValueError, match=why):
            with obs.watch_index(path, expect=pin, require_full=False, since="2026-12", prior=[(first, start)]):
                pytest.fail("bad history reached private inputs")


def test_coordinate_only_observatory_without_local_genome(candidate, tmp_path, capsys, upstream, monkeypatch):
    from biomount import local, observatory_sources
    raw = upstream("VCV000018088.62.xml.gz")
    (_, data), = observatory_sources.iter_records("clinvar", raw)
    snv = next(v for v in data["coordinates"] if v["assembly"] == "GRCh38")
    path = tmp_path / "private.vcf"
    flags = ["watch", str(path), "--observatory", str(candidate), "--allow-sample",
             "--expect", manifest(candidate)["release_id"]]
    monkeypatch.setattr(local, "selected", lambda *args, **kw: pytest.fail("local database was opened"))
    header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    def row(alt="T", ref="C", pos=snv["pos_vcf"]):
        return f'chr21\t{pos}\t.\t{ref}\t{alt}\t.\t.\t.\n'
    path.write_text("##assembly=GRCh38\n" + header + row())
    html = tmp_path / "review.html"
    assert brief_cli.main(flags + ["--html", str(html), "--fail-on", "review"]) == 1
    stdout = capsys.readouterr().out
    assert "VCV000018088" not in stdout and str(snv["pos_vcf"]) not in stdout
    result = json.loads(stdout)
    assert result["summary"]["matches"] == result["summary"]["unchanged"] == 0
    assert result["clinvar_changes"]["germline_review"] == 1
    assert not {"germline_label", "version_only"} & result["clinvar_changes"].keys()
    assert result["findings"][0]["reason"] == "coordinate_lead" and result["summary"]["review"] == 1
    assert result["normalization"]["literal_links"] == result["normalization"]["probe_overlaps"] == 1
    assert result["audit_id"] in html.read_text(encoding="utf8")
    path.write_text(header + row())
    assert brief_cli.main(flags + ["--fail-on", "incomplete"]) == 1
    assert json.loads(capsys.readouterr().out)["normalization"]["failures"] == {"assembly_required": 1}
    assert brief_cli.main(flags + ["--assembly", "GRCh37"]) == 2
    assert "assembly_mismatch_suspected" in capsys.readouterr().err
    path.write_text(header + row("T,G") + row("CA") + row("<DEL>"))
    assert brief_cli.main(flags + ["--assembly", "GRCh38", "--fail-on", "incomplete"]) == 1
    result = json.loads(capsys.readouterr().out)
    stats = result["normalization"]
    assert stats["no_delta_match"] == 1 and stats["negative_scope"] == "ref_unverified_genomewide"
    assert stats["partial_records"] == 1 and stats["failures"] == {"uncovered_requires_fasta": 1, "symbolic_sv": 1}
    assert result["summary"]["review"] == 1 and result["summary"]["unassessed_records"] == 3


def test_version_only_is_a_deduplicated_lead_and_never_a_classification(pair, tmp_path, capsys):
    import gzip
    pytest.importorskip("pyarrow")
    raw = gzip.decompress((pair[1] / "clinvar.xml.gz").read_bytes())
    (pair[0] / "clinvar.xml.gz").write_bytes(gzip.compress(raw.replace(b'Version="62"', b'Version="61"', 1)))
    folder = tmp_path / "sample"
    pin = obs.build(*pair, "2026-12-12", folder)["release_id"]
    paper = tmp_path / "study.md"
    paper.write_text("VCV000018088.61\nVCV000018088\nVCV000018088.62\n")
    argv = ["watch", str(paper), "--observatory", str(folder), "--allow-sample", "--expect", pin]
    assert brief_cli.main(argv + ["--fail-on", "review"]) == 1
    raw = capsys.readouterr().out
    assert "VCV000018088" not in raw
    audit = json.loads(raw)
    assert audit["clinvar_changes"] == {"version_only": 1}
    assert audit["summary"]["review"] == 2 and audit["summary"]["already_current"] == 1
    assert audit["summary"]["unchanged"] == audit["summary"]["matches"] == 0
    assert all(f["clinvar_changes"] == ["version_only"] for f in audit["findings"])
    assert brief_cli.main(argv + ["--text"]) == 0
    assert "version_only 1" in capsys.readouterr().out
    from biomount import report_browser
    assert report_browser._audit(audit) == audit["findings"]
    assert "ClinVar projected differences · version_only" in report_browser._finding(audit["findings"][0])[2]
    with pytest.raises(ValueError):
        report_browser._audit(dict(audit, clinvar_changes={"version_only": 2}))
    audit["findings"][0]["clinvar_changes"] = ["version_only", "germline_label"]
    with pytest.raises(ValueError):
        report_browser._audit(audit)


def test_tumor_and_coverage_changes_never_imply_germline_reclassification():
    from biomount.advisory_audit import _clinvar_changes
    lead = {}
    old = {"vcv": "VCV000000001.1", "version": 1, "classification": "Benign"}
    new = dict(old, vcv="VCV000000001.2", version=2, somatic_clinical_impact="Tier I",
               oncogenicity_classification="Oncogenic")
    for before, after, expected in [(old, new, ["somatic_impact", "oncogenicity"]),
                                    (None, new, ["current_only"]), (old, None, ["baseline_only"])]:
        _clinvar_changes(lead, {"field": "clinvar.vcv", "before": before, "after": after})
        assert lead["clinvar_changes"] == expected


def test_observatory_snapshot_propagates_only_review(candidate, tmp_path, capsys):
    from benchmarks.report_adversarial import hybrid
    root = hybrid(tmp_path)
    deps = ROOT / "examples/hybrid-discovery/dependencies.json"
    flags = ["watch", "--snapshot", str(root), "--observatory", str(candidate), "--allow-sample",
             "--expect", manifest(candidate)["release_id"], "--dependencies", str(deps)]
    assert brief_cli.main(flags + ["--fail-on", "review"]) == 1
    raw = capsys.readouterr().out
    assert "VCV000018088" not in raw and "review-stars" not in raw
    result = json.loads(raw)
    assert result["summary"]["matches"] == result["summary"]["unchanged"] == 0
    assert result["summary"]["review"] and result["summary"]["steps"] == 3
    assert all(r["state"] == "review" for r in result["findings"])


def test_observatory_project_freeze_is_offline(candidate, tmp_path, monkeypatch, capsys):
    from biomount import fetch
    for attr in ("data_dir", "cache_dir"):
        monkeypatch.setattr(obs.CONFIG, attr, tmp_path / attr)
    monkeypatch.setattr(fetch, "_http", lambda *_: pytest.fail("project attempted network access"))
    project = tmp_path / "study.json"
    project.write_text(json.dumps({"name": "private-study", "format": "biomount.project.v1",
                                   "genes": ["APP"], "assembly": "GRCh38"}))
    assert brief_cli.main(["watch", "--project", str(project), "--observatory", str(candidate),
                           "--expect", manifest(candidate)["release_id"], "--allow-sample"]) == 0
    raw = capsys.readouterr().out
    assert "private-study" not in raw and json.loads(raw)["input_kind"] == "snapshot"


def test_scanner_and_planner_digests_are_scoped(monkeypatch):
    from biomount import execution
    data = execution._installed()
    monkeypatch.setattr(execution, "_installed", lambda: data)
    def compute():
        execution.watch_kernel.cache_clear()
        return execution.watch_kernel()
    try:
        before = compute()
        for name in ("sandbox.py", "report_browser.py", "data/zh.tsv", "data/visium.html"):
            data[name] = "0"*64
        assert before == compute()
        data["data/assembly-probes.tsv"] = "1"*64
        after = compute()
        assert before.software_sha256 != after.software_sha256
        assert before.rules_sha256 == after.rules_sha256
        data["workflow.py"] = "2"*64
        assert compute().rules_sha256 != before.rules_sha256
    finally:
        execution.watch_kernel.cache_clear()


def test_current_notices_exclude_superseded_identifiers_and_deduplicate(tmp_path, pair, capsys):
    pytest.importorskip("pyarrow")
    for root, pmid in zip(pair, ("12345", "23456")):
        with (root / "retractions.csv").open("a") as out:
            out.write(f"999,10.1000/old,{pmid},Reinstatement,2019-03-01\n")
    bundle = tmp_path / "weekly"
    pin = obs.build(*pair, "2026-12-15", bundle)["release_id"]
    paper = tmp_path / "draft.md"
    flags = ["watch", str(paper), "--observatory", str(bundle), "--expect", pin, "--allow-sample"]
    paper.write_text("PMID:12345\n")
    assert brief_cli.main(flags) == 0
    audit = json.loads(capsys.readouterr().out)
    assert audit["summary"]["review"] == 1 and "literature_notices" not in audit
    paper.write_text("PMID:12345 PMID:23456\ndoi:10.1000/old\ndoi:10.0000/demo0\n")
    assert brief_cli.main(flags + ["--text"]) == 0
    text = capsys.readouterr().out
    assert "Correction 1 | Reinstatement 1" in text and "23456" not in text


def test_undeclared_allele_projection_is_rejected(candidate):
    doc = manifest(candidate)
    info = doc["sources"]["clinvar"]
    del info["allele_projection"]
    reseal(candidate, doc)
    with pytest.raises(ValueError, match="undeclared ClinVar"):
        obs.verify(candidate)
    info["reference_windows"] = True
    reseal(candidate, doc)
    with pytest.raises(ValueError, match="manifest fields"):
        obs.verify(candidate)


def test_sparse_assembly_conflict_probe_table():
    import csv
    import hashlib
    from scripts.assembly_probes import SHA256
    text = (ROOT / "biomount/data/assembly-probes.tsv").read_text(encoding="ascii")
    assert hashlib.sha256(text.encode()).hexdigest() == SHA256
    rows = list(csv.DictReader(text.splitlines(), delimiter="\t"))
    assert len(rows) == len({(row["chrom"], int(row["pos"])) for row in rows}) == 250
    assert all(row["GRCh37"] != row["GRCh38"] and {row["GRCh37"], row["GRCh38"]} <= set("ACGT")
               for row in rows)
