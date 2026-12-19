"""Exercise both weekly handoffs without publishing, signing or contacting any registry."""

from hashlib import sha256
import io
import json

import pytest

from biomount import delta_shards, fetch, observatory, policy, radar_records
from biomount.config import CONFIG
from biomount.storage import json_bytes
from examples.observatory.demo import inputs
from scripts import build_shards, publish_observatory as publish, radar_weekly as weekly

FIELDS = ("evidence_id", "molecular_profile_id", "evidence_type", "evidence_level", "evidence_direction",
          "significance", "source_type", "citation_id", "is_flagged", "evidence_status")


def civic(folder):
    paths = []
    for i in range(2):
        p = folder / f"{i}.tsv"
        row = ["100", "201", "Predictive", ("C", "B")[i], "Supports", "Sensitivity", "PubMed",
               "31234567", "false", "accepted"]
        p.write_text("\t".join(FIELDS) + "\n" + "\t".join(row) + "\n")
        paths.append(p)
    return paths


@pytest.mark.parametrize("omitted", ["clinvar", "retractions"])
def test_legacy_release_can_be_verified_but_cannot_advertise_new_coverage(tmp_path, omitted):
    pytest.importorskip("pyarrow")
    inputs(tmp_path)
    src = tmp_path / "legacy"
    objects = src / "objects"
    objects.mkdir(parents=True)
    doc = dict(format=observatory.FORMAT, observed="2026-01-02", scope="sample", sources={})
    for name in observatory.INPUTS:
        with observatory._comparison(name, tmp_path/"baseline", tmp_path/"current", "sample",
                                     legacy_clinvar=omitted == "clinvar",
                                     current_events=omitted != "retractions") as (info, rows):
            if name == "clinvar" and omitted != name:
                info["allele_projection"] = True
            if name == "retractions" and omitted != name:
                info["current_events"] = True
            info["objects"] = list(observatory._write_objects(objects, rows))
            doc["sources"][name] = info
    pin = doc["release_id"] = observatory.digest(doc)
    (src/"manifest.json").write_bytes(json_bytes(doc))
    assert observatory.verify(src, expect=pin)["release_id"] == pin
    with pytest.raises(ValueError, match="retained current notices"):
        weekly.prepare(src, tmp_path/"denied", pin, civic=civic(tmp_path), allow_sample=True)
    assert not (tmp_path/"denied").exists()


def test_sample_build_requires_pinned_inputs_and_cannot_be_promoted(tmp_path):
    pytest.importorskip("pyarrow")
    inputs(tmp_path)
    files = civic(tmp_path)
    src = tmp_path / "candidate"
    day = "2026-01-02"
    pin = observatory.build(tmp_path / "baseline", tmp_path / "current", day, src)["release_id"]
    urls = list(weekly.civic_urls(day))
    assert "01-Dec-2025" in urls[0] and "01-Jan-2026" in urls[1]
    with pytest.raises(ValueError):
        weekly.prepare(src, tmp_path / "bad", pin, civic=files)
    with pytest.raises(ValueError):
        weekly.prepare(src, tmp_path / "bad", "0"*64, civic=files, allow_sample=True)
    first = weekly.prepare(src, tmp_path / "a", pin, civic=files, allow_sample=True)
    second = weekly.prepare(src, tmp_path / "b", pin, civic=files, allow_sample=True)
    assert first == second and first["coverage"].keys() == delta_shards.SOURCES
    with delta_shards.Shards(tmp_path / "a", expect=first["manifest_sha256"]) as db:
        assert db.inputs["observatory"] == dict(scope="sample", release_id=pin, allele_projection=True,
                                                current_events=True)
        hits = db.lookup(["PMID:31234567", "CIViC:EID100", "NM_000001"])
        assert hits["PMID:31234567"] == hits["CIViC:EID100"]
        assert hits["CIViC:EID100"][0]["after"]["evidence_level"] == "B"
        assert hits["NM_000001"][0]["after"][0] == "NM_000001.2"
    files[1].write_text(files[1].read_text().replace("accepted", "rejected"))
    with pytest.raises(ValueError, match="CIViC"):
        weekly.prepare(src, tmp_path / "bad", pin, civic=files, allow_sample=True)
    assert not (tmp_path / "bad").exists()


def test_weekly_preserves_reason_on_an_unchanged_notice_and_replays_it(tmp_path):
    from biomount import radar

    pytest.importorskip("pyarrow")
    inputs(tmp_path)
    for side in ("baseline", "current"):
        path = tmp_path / side / "retractions.csv"
        header, fixed, changed = path.read_text().splitlines()
        label = "Temporary Removal" if side == "current" else ""
        path.write_text(f"{header},Reason\n{fixed},{label}\n{changed},Other;{label};\n")
    parent, out = tmp_path / "week", tmp_path / "pages"
    dirs = {"baseline": tmp_path / "baseline", "current": tmp_path / "current"}
    pin = observatory.build(*dirs.values(), "2026-01-02", parent)["release_id"]
    assert observatory.verify(parent, expect=pin, **dirs)["replayed"]
    release = weekly.prepare(parent, out, pin, civic=civic(tmp_path), allow_sample=True)
    assert release["coverage"]["retractions"]["temporary_removals"] == 2
    path = tmp_path / "refs.qmd"
    path.write_text("doi:10.0000/demo0\ndoi:10.0000/demo1002\n")
    result = radar.scan([path], root=out, expect=release["manifest_sha256"])
    assert result["counts"] == {"temporary_removal": 1, "correction": 1}
    assert all(r["temporary_removal"] for r in result["findings"])
    assert {r["reported_kind"] for r in result["findings"]} == {"correction", "retraction"}
    doc = json.loads((parent / "manifest.json").read_bytes())
    for ids, message in ((["1002"], "differs from input"), (["1001"], "missing from the current"),
                         (["1002", "1002"], "invalid temporary")):
        doc.pop("release_id")
        doc["sources"]["retractions"]["temporary_removals"] = ids
        doc["release_id"] = observatory.digest(doc)
        (parent / "manifest.json").write_bytes(json_bytes(doc))
        with pytest.raises(ValueError, match=message):
            observatory.verify(parent, **(dirs if ids == ["1002"] else {}))


def test_allele_join_needs_unchanged_identity_and_both_coordinates():
    loc = dict(assembly="GRCh37", chrom="1", pos_vcf=110, ref_vcf="A", alt_vcf="C")
    a = dict(allele_id=12, classification="Uncertain significance", coordinates=[loc])
    b = dict(a, classification="Pathogenic")
    vcv = "VCV000000001"

    def compare(after):
        return list(weekly._clinical(dict(key=vcv, before=a, after=after)))

    assert compare(dict(a, classification="Uncertain significance")) == []
    assert compare(b)[0][0] == [vcv, "GRCh37:1-110-A-C"]
    assert compare(dict(b, allele_id=13))[0][0] == [vcv]
    assert compare(dict(b, coordinates=[dict(loc, assembly="GRCh38")]))[0][0] == [vcv]
    assert compare(None)[0][1]["kind"] == "comparison_missing"
    missing = dict(a, classification=None)
    for prior in (None, missing):
        assert not list(weekly._clinical(dict(key=vcv, before=prior, after=missing)))
    for before, after in ((missing, b), (a, missing)):
        (keys, event), = weekly._clinical(dict(key=vcv, before=before, after=after))
        assert keys == [vcv] and event["kind"] == "comparison_missing"
        assert radar_records.valid_event(vcv, event)
        assert not radar_records.valid_event("GRCh37:1-110-A-C", event)
    invalid = [dict(loc, alt_vcf="A")]
    assert list(weekly._clinical(dict(key=vcv, before=dict(a, coordinates=invalid),
                                      after=dict(b, coordinates=invalid))))[0][0] == [vcv]
    long = [dict(loc, ref_vcf="A" * 201)]
    assert list(weekly._clinical(dict(key=vcv, before=dict(a, coordinates=long),
                                      after=dict(b, coordinates=long))))[0][0] == [vcv]


def test_mixed_bands_are_not_silenced_as_simple_renamings():
    classify = radar_records.clinical_change
    old = "Benign; Uncertain significance"
    assert classify(old, "Pathogenic; Uncertain significance") == "other_change"
    assert classify(old, "Uncertain significance, benign") == "terminology_only"
    assert classify("Pathogenic, low penetrance", "Pathogenic") == "other_change"
    assert classify("Pathogenic", "Likely pathogenic") == "same_band"
    assert classify("Likely benign, drug response", "Benign, drug response") == "same_band"


def _proof():
    return json_bytes({"messageSignature": {"signature": "fixture"},
                       "verificationMaterial": {"tlogEntries": [
                           {"inclusionProof": {"checkpoint": {"envelope": "fixture"}}}]}})


def test_publisher_refuses_changed_inputs_and_checks_existing_signature(tmp_path, monkeypatch):
    calls = []
    release_id, expected, day = "e"*64, "b"*64, "2026-12-04"
    target = tmp_path / "candidate"

    def replay(folder, parent, observed, digest):
        assert (folder, parent, observed, digest) == (tmp_path/"ranges", release_id, day, expected)
        calls.append(("offline", "replay"))

    def stage(folder, out, pin):
        assert folder == target and pin == release_id
        out.mkdir(exist_ok=True)
        return dict(manifest_sha256=expected, observed=day)

    def command(*args, **kwargs):
        calls.append(args[:2])
        if args[:2] == ("cosign", "sign-blob"):
            assert args[-1] == "radar.json"
            (kwargs["cwd"] / publish.RADAR_PROOF).write_bytes(_proof())
        elif args[0] == "gh":
            assert args[1:3] == ("release", "download") and args[-2] == "--output"
            args[-1].write_bytes(_proof())
        else:
            assert args[:2] == ("cosign", "verify-blob")
            assert publish.OBSERVATORY_IDENTITY in args and args[-1] == "radar.json"

    monkeypatch.setattr(weekly, "prepare", stage)
    monkeypatch.setattr(publish, "command", command)
    monkeypatch.setattr(publish, "_client_replay", replay)
    for bad_day, bad_pin in ((day, "x"), (day, "0"*64), ("2026-12-05", expected)):
        with pytest.raises(ValueError):
            publish.reviewed_radar(target, release_id, bad_day, None, bad_pin)
    assert not calls
    publish.reviewed_radar(target, release_id, day, None, expected)
    assert calls == [("cosign", "sign-blob"), ("cosign", "verify-blob"), ("offline", "replay")]
    calls.clear()
    existing = {"assets": [{"name": publish.RADAR_PROOF}]}
    publish.reviewed_radar(target, release_id, day, existing, expected)
    assert calls == [("gh", "release"), ("cosign", "verify-blob"), ("offline", "replay")]


def test_publisher_replays_signed_parquet_with_the_installed_root(tmp_path, monkeypatch):
    pytest.importorskip("pyarrow")
    folder, day = tmp_path / "radar", "2026-12-04"
    parent = dict(release_id="2"*64, scope="full", allele_projection=True, current_events=True)
    events = [(["gene:SEPT9"], dict(source="hgnc", id="HGNC:7323", kind="renamed",
                                  before="SEPT9", after="SEPTIN9"))]
    result = build_shards.build(events, folder, day, {"observatory": parent},
                                {s: {"scope": "fixture"} for s in delta_shards.SOURCES})
    pin = result["manifest_sha256"]
    seen = []

    def verify(document, signature, root):
        assert root == delta_shards.BUNDLED / "trusted_root.json"
        assert sha256(root.read_bytes()).hexdigest() == delta_shards.TRUST_ROOT
        assert signature.read_bytes() == _proof() and document["inputs"]["observatory"] == parent
        seen.append(signature.name)

    monkeypatch.setattr(delta_shards.feed_signature, "verify_observatory", verify)
    (folder / publish.RADAR_PROOF).write_bytes(_proof())
    publish._client_replay(folder, parent["release_id"], day, pin)
    assert seen == [publish.RADAR_PROOF]
    with pytest.raises(ValueError, match="reviewed Observatory"):
        publish._client_replay(folder, "3"*64, day, pin)
    blocks = folder / "radar.blocks"
    blocks.write_bytes(bytes(blocks.stat().st_size))
    with pytest.raises(ValueError, match="digest mismatch"):
        publish._client_replay(folder, parent["release_id"], day, pin)


@pytest.mark.parametrize("bad", ("signature", "parent", "day", "index", "legacy_alleles", "missing_notices", None))
def test_public_client_authenticates_before_index_or_study_ranges(tmp_path, monkeypatch, bad):
    monkeypatch.setattr(CONFIG, "mode", "open")
    day, local = "2026-01-03", tmp_path / "catalog"
    parent = dict(release_id="2"*64, scope="sample" if bad == "parent" else "full",
                  allele_projection=True, current_events=True)
    if bad == "legacy_alleles":
        del parent["allele_projection"]
    elif bad == "missing_notices":
        parent["current_events"] = 1
    inputs = {"observatory": parent}
    events = [(["gene:SEPT9"], dict(source="hgnc", id="HGNC:7323", kind="renamed",
                                   before="SEPT9", after="SEPTIN9"))]
    build_shards.build(events, local, day, inputs, {k: {"scope": "test"} for k in delta_shards.SOURCES},
                       codec="gzip")
    (local / "radar.sigstore.json").write_bytes(_proof())
    seen = []

    def fake(req):
        key = req.url.rsplit("/", 1)[1]
        assert policy.permits(req) and req.url.startswith(
            "https://github.com/HERRY423/Biomount/releases/download/observatory-")
        seen.append(key)
        raw = (local / key).read_bytes()
        if key == "radar.idx" and bad == "index":
            raw = bytes(len(raw))
        f = io.BytesIO(raw)
        f.status, f.headers = 200, {"Content-Length": str(len(raw))}
        if key == "radar.blocks":
            assert req.input_class == "S2" and req.headers["Range"] == f"bytes=0-{len(raw)-1}"
            f.status = 206
            f.headers["Content-Range"] = f"bytes 0-{len(raw)-1}/{len(raw)}"
        else:
            assert req.input_class == "S0"
        return f

    def sign(doc, signature, trusted):
        assert sha256(trusted.read_bytes()).hexdigest() == delta_shards.TRUST_ROOT
        assert signature.read_bytes() == _proof() and doc["inputs"] == inputs
        seen.append("verify")
        if bad == "signature":
            raise ValueError("signature error")

    monkeypatch.setattr(fetch, "open_stream", fake)
    monkeypatch.setattr(delta_shards.feed_signature, "verify_observatory", sign)
    with policy.mount("offline"), pytest.raises(ValueError):
        delta_shards.Shards(public=day, remote=True)
    with pytest.raises(ValueError):
        delta_shards.Shards(public=day)
    assert not seen
    if bad:
        with pytest.raises(ValueError):
            delta_shards.Shards(public="2026-01-04" if bad == "day" else day, remote=True)
        assert seen == ["radar.json", "radar.sigstore.json", "verify"] + (["radar.idx"] if bad == "index" else [])
    else:
        with delta_shards.Shards(public=day, remote=True) as db:
            assert db.lookup(["gene:SEPT9"])["gene:SEPT9"][0]["id"] == "HGNC:7323"
        assert seen == ["radar.json", "radar.sigstore.json", "verify", "radar.idx", "radar.blocks"]
        with delta_shards.Shards(local) as db:
            assert db.report["trust"] == "sigstore"


def test_weekly_download_size_and_local_copies(tmp_path, monkeypatch):
    def fake(url):
        f = io.BytesIO(b"truncated")
        f.status, f.headers = 200, {"Content-Length": "9000"}
        return f
    monkeypatch.setattr(weekly.observatory_inputs, "_open", fake)
    with pytest.raises(ValueError, match="incomplete"):
        weekly._civic("2026-01-03", tmp_path, None)
