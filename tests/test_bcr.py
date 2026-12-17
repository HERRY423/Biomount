"""BCR replay compares original inputs, bytes, identifiers and trust policy independently."""

import hashlib
import json
from pathlib import Path
import subprocess

import pytest

from biomount import bcr, claim_v3, claims, workspace
from biomount.projects import json_bytes
from test_attest import keys
from test_claims import AF, CLASS, STARS, capture, command, isolated


@pytest.fixture
def pair(tmp_path):
    a, b = capture(tmp_path, "one"), capture(tmp_path, "two", shifted=True)
    nodes = {"category": CLASS, "stars": STARS, "unavailable": AF, "high": {"not": "stars"}}
    spec = {"format": claim_v3.FORMAT, "nodes": nodes, "claims": [{"id": k, "root": k} for k in nodes]}
    return command(tmp_path, a, b, json_bytes(spec)), tmp_path / "crate"


def test_bcr_format_and_exact_replay(pair, capsys, tmp_path):
    args, crate = pair
    assert bcr.main([*args, "--out", str(crate), "--date", "2026-12-16"]) == 0
    info = json.loads(capsys.readouterr().out)
    assert info["summary"] == dict.fromkeys(claims.STATUSES, 1)
    stmt = json.loads((crate / "statement.json").read_bytes())
    assert stmt["predicateType"] == "https://biomount.dev/claim/v1"
    predicate = stmt["predicate"]
    assert "clinvar:2" in predicate["references"]["stars"]
    assert "unavailable" not in predicate["references"]
    assert predicate["datePublished"] == "2026-12-16"
    assert predicate["evaluation_id"] == info["evaluation_id"]
    assert not info["replayed"] and "verified_signer" not in info
    for item in stmt["subject"]:
        assert item["digest"]["sha256"] == hashlib.sha256((crate / item["name"]).read_bytes()).hexdigest()
    meta = json.loads((crate / bcr.METADATA).read_bytes())
    graph = {node["@id"]: node for node in meta["@graph"]}
    assert {i["@id"] for i in graph["./"]["hasPart"]} == {i.name for i in crate.iterdir()} - {bcr.METADATA}
    for port in graph["rules.json"]["input"] + graph["rules.json"]["output"]:
        formal = graph[port["@id"]]
        assert graph[formal["workExample"]["@id"]]["exampleOfWork"] == port
    assert graph["claims.json"]["prov:wasGeneratedBy"] == {"@id": "#evaluation"}
    assert graph["#baseline"]["identifier"] == "bio://snapshot/" + Path(args[1]).name + "/"
    view = tmp_path / "workspace"
    workspace.build(Path(args[1]), Path(args[3]), view)
    replay = ["--workspace", str(view), "--rules", str(crate / "rules.json"), "--verify", str(crate)]
    assert bcr.main([*replay, "--expect", info["evaluation_id"], "--expect-statement", info["statement_sha256"]]) == 0
    checked = json.loads(capsys.readouterr().out)
    assert checked["replayed"] and checked["statement_sha256"] == info["statement_sha256"]
    with pytest.raises(ValueError, match="expected digest"):
        bcr.main([*replay, "--expect", "0" * 64])
    with pytest.raises(ValueError, match="statement differs"):
        bcr.main([*replay, "--expect-statement", "f" * 64])
    with pytest.raises(ValueError, match="differ"):
        bcr.main([*replay, "--date", "2026-12-17"])
    with pytest.raises(ValueError):
        bcr.main([*args, "--out", str(crate)])


def test_bcr_json_schema_contract(pair):
    validator = pytest.importorskip("jsonschema").Draft202012Validator
    schema = json.loads((Path(__file__).resolve().parents[1] / "schemas" / "bcr-v1.schema.json").read_bytes())
    validator.check_schema(schema)
    args, crate = pair
    bcr.main([*args, "--out", str(crate)])
    stmt = json.loads((crate / bcr.STATEMENT).read_bytes())
    validator(schema).validate(stmt)
    stmt["subject"][0]["name"] = "claims.json"
    assert not validator(schema).is_valid(stmt)


def test_cannot_forge_inputs_or_results(pair):
    args, crate = pair
    bcr.main([*args, "--out", str(crate)])
    replay = [*args, "--verify", str(crate)]
    for member in crate.iterdir():
        data = member.read_bytes()
        member.write_bytes(data + b" ")
        with pytest.raises(ValueError):
            bcr.main(replay)
        member.write_bytes(data)
    (crate / "untrusted").touch()
    with pytest.raises(ValueError, match="file set"):
        bcr.main(replay)
    (Path(args[1]) / STARS["record"]).write_bytes(b"changed")
    with pytest.raises(ValueError):
        bcr.main([*args, "--out", str(crate.parent / "second")])


def test_refuse_private_captures_and_incomplete_pairs(tmp_path):
    snap = capture(tmp_path, "private", private=True)
    args = command(tmp_path, snap, snap, b"{}")
    for source in (args, args[:2] + args[4:]):
        with pytest.raises(ValueError, match="private|--current"):
            bcr.main([*source, "--out", str(tmp_path / "out")])
        assert not (tmp_path / "out").exists()


def test_bcr_signature_gate(pair, keys):
    args, crate = pair
    sign, verify = keys
    bcr.main([*args, "--out", str(crate), *sign])
    replay = [*args, "--verify", str(crate)]
    assert bcr.main([*replay, *verify]) == 0
    for options in ([], verify[:2], [verify[0], "stranger", *verify[2:]], sign):
        with pytest.raises(ValueError):
            bcr.main([*replay, *options])
    (crate / bcr.SIGNATURE).unlink()
    for options in (verify, []):
        with pytest.raises(ValueError):
            bcr.main([*replay, *options])


def test_bcr_offline_sigstore_contract(pair, tmp_path, monkeypatch, capsys):
    args, crate = pair
    bcr.main([*args, "--out", str(crate)])
    capsys.readouterr()
    bundle, root = tmp_path / "bundle.json", tmp_path / "root.json"
    bundle.write_bytes(json_bytes({"messageSignature": {"signature": "test"},
                       "verificationMaterial": {"tlogEntries": [{"inclusionProof": {"checkpoint": {"envelope": "test"}}}]}}))
    root.write_bytes(b"independent trust material")
    signer = "https://github.com/org/project/.github/workflows/proof.yml@refs/heads/main"
    replay = [*args, "--verify", str(crate), "--sigstore-bundle", str(bundle), "--trusted-root", str(root),
              "--certificate-identity", signer]

    def cosign(cmd, cwd, **kw):
        assert cmd[:3] == ["cosign", "verify-blob", "--offline"]
        assert cmd[cmd.index("--certificate-identity") + 1] == signer
        assert cmd[cmd.index("--certificate-oidc-issuer") + 1] == "https://token.actions.githubusercontent.com"
        assert (Path(cwd) / cmd[-1]).read_bytes() == (crate / bcr.STATEMENT).read_bytes()
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(subprocess, "run", cosign)
    assert bcr.main(replay) == 0
    assert json.loads(capsys.readouterr().out)["sigstore"]["certificate_identity"] == signer
    with pytest.raises(ValueError, match="Sigstore"):
        bcr.main(replay[:-2])
    bundle.write_bytes(b'{"messageSignature":true,"verificationMaterial":{"tlogEntries":[]}}')
    with pytest.raises(ValueError, match="Rekor"):
        bcr.main(replay)


def test_bcr_variant_context_is_frozen_with_the_read(tmp_path):
    from unittest.mock import patch
    from biomount import snapshots, variants
    from biomount.projects import Project
    from biomount.reference import chromosome

    contig = chromosome("GRCh38", "11")
    allele = variants._vrs(contig, 5227001, 5227002, {"type": "LiteralSequenceExpression", "sequence": "A"})
    project = Project.parse({"format": "biomount.project.v1", "name": "test", "assembly": "GRCh38",
                             "variants": ["11-5227002-T-A"]})
    value = {"results": [{"assembly": "GRCh38", "normalization_status": "normalized",
                          "refget": contig.refget, "vrs_id": allele["id"], "spdi": "NC_000011.10:5227001:T:A"}],
             "population_frequency": {"reference_assembly": "GRCh38", "dataset": "gnomad_r4",
                                      "coverage": {"exome": "observed"},
                                      "exome": {"af": 0.0, "an": 10000, "ac": 0, "filters": []}}}
    with patch("biomount.snapshots.acquire", side_effect=lambda kind, *_: {} if kind == "releases" else value):
        snap = snapshots.Snapshot(snapshots.freeze(tmp_path / "store", project=project)["directory"])
    spec = {"format": claim_v3.FORMAT, "nodes": {"af": {**AF, "vrs_id": allele["id"]}},
            "claims": [{"id": "low", "root": "af"}]}
    args = command(tmp_path, snap, snap, json_bytes(spec))
    crate = tmp_path / "crate"
    bcr.main([*args, "--out", str(crate)])
    predicate = json.loads((crate / bcr.STATEMENT).read_bytes())["predicate"]
    assert predicate["references"] == {"af": ["ga4gh:" + contig.refget, allele["id"]]}
