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
    args = ["--mode", "offline", "admin", "observatory", "verify", str(candidate), "--expect", m["release_id"],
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


def test_rebuild_stable_and_unchanged_batches_need_no_object(tmp_path, pair, candidate):
    second = tmp_path / "second"
    assert obs.build(*pair, "2026-12-12", second)["release_id"] == manifest(candidate)["release_id"]
    same = tmp_path / "unchanged"
    current = tmp_path / "repack"
    shutil.copytree(pair[0], current)
    obs.build(pair[0], current, "2026-12-12", same)
    assert not list((same / "objects").iterdir())
    (same / "objects").rmdir()  # Git and ZIP may omit empty directories.
    result = obs.verify(same, baseline=pair[0], current=current)
    assert all(item["unchanged"] >= 1 for item in result["counts"].values())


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
    assert len(objects) == 2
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
