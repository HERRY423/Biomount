"""An exact host-approved projection crosses the private session boundary once."""

from hashlib import sha256
import json

import pytest

import biomount as bm
from biomount import evidence_session
from biomount.__main__ import main


def _private(tmp_path, marker=None):
    with bm.session("SecretProject", root=tmp_path / "staff") as owner:
        value = {"structuredContent": {"PatientName": "private-name-sentinel",
                                       "observations": [{"private_column": 3.5, "label": "valid"}]}}
        if marker == "meta":
            value["_meta"] = {"biomount/provenance": {"contains_sample_data": True}}
        if marker == "nested":
            value["structuredContent"]["other"] = [{"contains_sample_data": True}]
        event = evidence_session.record_tool("internal_tool", {"case": "private-args-sentinel"}, value)
        h = event["_meta"]["biomount/evidence"]["handle"]
        row = owner[h].observations[0]
        owner.claim("private_claim", (row.private_column > 2) & (row.label == "valid"))
        owner.claim("hidden", owner[h].PatientName == "private-name-sentinel")
    view = bm.open_session(owner.lock, expect_lock=owner.receipt["sha256"])
    spec = dict(name="public", claims={"private_claim": "above"}, public_text=["valid"], fields=[
        {"handle": h, "path": ["observations", 0, "private_column"], "as": "count"},
        {"handle": h, "path": ["observations", 0, "label"], "as": "quality"}])
    return view, spec


def test_cli_projection_exact_review_and_independent_crate(tmp_path, capsys):
    source, spec = _private(tmp_path)
    dest, config = tmp_path / "public", tmp_path / "projection.json"
    config.write_text(json.dumps(spec))
    argv = ["publish", "--locked", str(source.path), "--expect-lock", source.pin, "--promote-public", str(config)]
    assert main(argv) == 0
    preview = json.loads(capsys.readouterr().out)
    assert preview["public"]["projections"][0]["current"] == {"quality": "valid", "count": 3.5}
    pin = preview["promotion_sha256"]
    for changed in ({**spec, "name": "swap"}, {**spec, "public_text": ["valid", "unexpected"]}):
        with pytest.raises(ValueError, match="pin"):
            source.promote_public(dest, changed, expect_promotion=pin)
    with pytest.raises(ValueError):
        source.promote_public(source.path.parent / "output", spec, expect_promotion=pin)
    assert not dest.exists()
    assert main(argv + ["--out", str(dest), "--expect-promotion", pin]) == 0
    receipt = json.loads(capsys.readouterr().out)
    view = bm.open_session(dest / "biomount.lock", expect_lock=receipt["sha256"])
    assert view.rows["above"]["current"] == "supported"
    assert view.config["public"] and set(view.config["reviewed"]) == {"above"}
    assert view.events[0]["tool"] == "reviewed_projection"
    crate = tmp_path / "crate"
    publish = ["publish", "--locked", str(view.path), "--expect-lock", view.pin, "--full-graph"]
    assert main(publish + ["--out", str(crate)]) == 0
    assert main(publish + ["--verify", str(crate)]) == 0
    for directory in (dest, crate):
        material = b"".join(f.read_bytes() for f in directory.rglob("*") if f.is_file())
        for secret in ("private-name-sentinel", "private-args-sentinel", "PatientName", "private_claim",
                       "SecretProject", "internal_tool", "private_column", source.pin, source.events[0]["current"],
                       source.events[0]["arguments_sha256"], pin):
            assert secret.encode() not in material
    assert sha256(source.path.read_bytes()).hexdigest() == source.pin


@pytest.mark.parametrize("marker", ["nested", "meta"])
def test_no_promotion_of_sample_results(tmp_path, marker):
    model, spec = _private(tmp_path, marker)
    with pytest.raises(ValueError, match="sample-derived"):
        model.preview_public(spec)


def test_fields_must_be_exact_and_text_explicit(tmp_path):
    model, spec = _private(tmp_path)
    with pytest.raises(ValueError, match="text"):
        model.preview_public({**spec, "public_text": []})
    with pytest.raises(ValueError):
        model.preview_public({**spec, "fields": spec["fields"][:1]})
    with pytest.raises(ValueError):
        model.preview_public({**spec, "fields": [*spec["fields"], dict(handle="@e1", path=["PatientName"], **{"as": "raw"})]})
    with pytest.raises(ValueError):
        model.preview_public({**spec, "claims": {"hidden": "other"}})


def test_nested_and_filtered_privacy_flags_apply_before_public_bytes_are_written(tmp_path):
    with pytest.raises(ValueError, match="private"):
        with bm.session("example", root=tmp_path / "direct", public=True):
            evidence_session.record_tool("example", {}, {"structuredContent": {"okay": "YES"},
                "_meta": {"extension": [{"Contains_Patient_Data": True}]}})
    path = tmp_path / "all.tsv"
    path.write_text("id\tvalue\tcohort\tcontains_sample_data\nA\t1\tpublic\tfalse\nB\t12\tprivate\ttrue\n")
    with pytest.raises(ValueError, match="private"):
        with bm.session("example", root=tmp_path / "dirty", public=True) as session:
            session.bind_table(path, key="id", where={"cohort": "public"})
    assert not list((tmp_path / "dirty/.biomount/objects").glob("*"))
    with bm.session("example", root=tmp_path / "local") as session:
        t = session.bind_table(path, key="id", where={"cohort": "public"})
        session.claim("above", t["A"].value > 0)
    source = bm.open_session(session.lock, expect_lock=session.receipt["sha256"])
    selection = dict(name="test", claims={"above": "result"}, fields=[
        {"handle": "@e1", "path": ["A", "value"], "as": "value"}])
    with pytest.raises(ValueError, match="private"):
        source.preview_public(selection)
    source.config["public"] = True
    with pytest.raises(ValueError, match="public"):
        source.report("@status:above")
