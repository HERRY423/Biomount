"""Public delta in, local conclusions out. Tests run without public services."""

from copy import deepcopy
import json
import queue
import shutil
import subprocess

import pytest

from biomount import advisory, advisory_store as store, execution, fetch, impact, local, policy, server, workflow
from biomount.__main__ import main
from biomount.advisory_audit import Index
from biomount.config import CONFIG
from biomount.projects import Project, json_bytes
from biomount.readset import ReadSet
from biomount.snapshots import Snapshot, freeze

URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
RECORD = "gene/HBB/record.json"
STARS = "clinvar.review_status"
SECRET = "secret-study"
FIRST = "2026-12-01"
SECOND = "2026-12-08"


@pytest.fixture(autouse=True)
def isolated(tmp_path, monkeypatch):
    for name, value in (
        ("data_dir", tmp_path / "data"),
        ("cache_dir", tmp_path / "cache"),
        ("ledger_path", str(tmp_path / "ledger")),
        ("l0_snapshot", None),
        ("clinvar_index", None),
        ("hgnc_tsv", None),
    ):
        monkeypatch.setattr(CONFIG, name, value)
    monkeypatch.setattr(fetch, "_http", lambda *_: pytest.fail("unexpected HTTP"))
    with policy.mount("offline"):
        yield


def install(root, release, *, score=False, missing=False, complete=False):
    src = root / (release + ".tsv")
    src.write_text(
        "#AlleleID\tVariationID\tGeneSymbol\tAssembly\tChromosome\tPositionVCF\tReferenceAlleleVCF\t"
        "AlternateAlleleVCF\tClinicalSignificance\tReviewStatus\tNumberSubmitters\tLastEvaluated\n"
        + "".join(
            f"10{i}\t{i}\tHBB\tGRCh38\t11\t522700{i}\tT\tA\tUncertain significance\tcriteria provided, "
            + ("multiple submitters, no conflicts" if score and i == 2 else "single submitter")
            + "\t1\t2025-01-01\n"
            for i in ([1] if missing else [1, 2])
        )
    )
    local._install("clinvar-variants", release, src, URL, None, False, complete)


def freeze_gene(root, **extra):
    project = Project.parse(
        {"format": "biomount.project.v1", "name": "panel", "assembly": "GRCh38", "genes": ["HBB"], **extra}
    )
    return Snapshot(freeze(root / "store", project=project)["directory"])


def build(a, b, day=FIRST, stream="clinvar"):
    return advisory.build(a, b, stream, day, public=True)


@pytest.fixture
def pair(tmp_path):
    install(tmp_path, "v1")
    a = freeze_gene(tmp_path)
    install(tmp_path, "v2", score=True)
    return a, freeze_gene(tmp_path)


def test_offline_read_set_private_claims_and_dependencies(tmp_path, capsys):
    install(tmp_path, "v1")
    public = freeze_gene(tmp_path)
    project = {
        "format": "biomount.project.v1",
        "name": SECRET,
        "privacy": "private",
        "sample_derived": ["genes"],
        "assembly": "GRCh38",
        "genes": ["HBB"],
        "claims": [{"id": "direction", "text": SECRET, "axis": "stars", "supports": "down", "evidence": [RECORD]}],
    }
    (tmp_path / "project.json").write_bytes(json_bytes(project))
    private = Snapshot(freeze(tmp_path / "store", project=Project.load(tmp_path / "project.json"))["directory"])
    reads = ReadSet(private, tmp_path / "reads.json")
    graph = {"format": workflow.DEPENDENCIES, "steps": []}
    for n, claim in enumerate(("control", SECRET)):
        pointer = f"/clinvar_variants/rows/{n}/stars"
        reads.deliver(RECORD, len, pointer=pointer)
        reads.cite(RECORD, pointer, claim)
        graph["steps"].append({"id": claim, "depends": [{"claim": claim, "field": STARS}]})
    graph["steps"].extend(
        [
            {"id": "other", "depends": [{"record": RECORD, "field": "clinvar.classification"}]},
            {"id": "figure", "after": [SECRET], "outputs": ["private.svg"], "claims": ["legend"]},
        ]
    )
    (tmp_path / "private.svg").write_text("<svg/>")
    deps = tmp_path / "deps.json"
    deps.write_bytes(json_bytes(graph))
    impact.register("test", snapshot=private.root, dependencies=deps, read_set=reads.path, artifacts_root=tmp_path)
    install(tmp_path, "v2", score=True)
    current = freeze_gene(tmp_path)
    feed = build(public, current)
    assert SECRET not in json.dumps(feed)
    for bad in (private, freeze_gene(tmp_path, privacy="private"), freeze_gene(tmp_path, claims=project["claims"])):
        with pytest.raises(ValueError, match="reject"):
            build(bad, current)
        with pytest.raises(ValueError, match="reject"):
            build(public, bad)
    folder = tmp_path / "candidate"
    store.publish(folder, feed)
    capsys.readouterr()
    args = ["advisory", "install", str(folder), "--stream", "clinvar", "--expect", feed["feed_id"]]
    pending = impact.process("test")["head"]
    assert main([*args, "--audit-all", str(tmp_path / "bulk")]) == 0
    assert impact.process("test")["head"] == pending
    bulk = (tmp_path / "bulk/audit.json").read_text()
    assert all(marker not in bulk for marker in (SECRET, "private.svg", "direction", "VCV000000002", RECORD))
    stats = json.loads(bulk)["reports"][0]["summary"]
    assert (stats["matches"], stats["claims"], stats["steps"], stats["outputs"]) == (1, 3, 2, 1)
    cmd = [
        "audit",
        "advisories",
        "--stream",
        "clinvar",
        "--name",
        "test",
        "--out",
        str(tmp_path / "local"),
        "--show-local-labels",
        "--fail-on",
        "matches",
    ]
    assert main(cmd) == 1
    assert SECRET not in capsys.readouterr().out
    (finding,) = json.loads((tmp_path / "local/audit.json").read_bytes())["findings"]
    assert finding["claims"] == {SECRET: "REVIEW", "direction": "WEAKENED", "legend": "REVIEW"}
    assert finding["steps"] == ["step-2", "step-4"] and finding["outputs"] == ["private.svg"]
    assert finding["pointer"] == "/clinvar_variants/rows/1/stars"
    assert "control" not in (tmp_path / "local/findings.tsv").read_text()
    assert main(["audit", "advisories", "--stream", "clinvar", "--project", str(tmp_path / "project.json")]) == 0
    assert json.loads(capsys.readouterr().out)["summary"]["already_current"] == 1
    (impact._tracker("test") / "reads.json").write_text("{}")
    assert main(["audit", "advisories", "--stream", "clinvar", "--all"]) == 2
    assert json.loads(capsys.readouterr().out)["failed"] == 1


def test_advisory_schema_and_exact_release_guard(pair, tmp_path):
    a, b = pair
    feed = build(a, b)
    assert advisory.decode(json_bytes(feed)) == feed == build(a, b)
    (item,) = feed["advisories"]
    (package,) = item["affected"]
    assert package["package"]["name"] == "VCV000000002"
    assert item["database_specific"]["severity"] == "STRENGTHENED"
    assert package["ranges"][0]["events"][0]["introduced"] == package["versions"][0]
    assert item["id"] == build(a, b, SECOND)["advisories"][0]["id"]
    assert Index(feed).scan(b)["summary"]["already_current"] == 1
    assert Index(build(a, a)).scan(a)["findings"] == []
    install(tmp_path, "v3")
    later = freeze_gene(tmp_path)
    (finding,) = Index(feed).scan(later)["findings"]
    assert finding["state"] == "review" and finding["reason"] == "release_unverified"
    # An envelope digest alone cannot turn arbitrary strings or paths into a valid schema.
    for key, value in (("note", SECRET), ("before", SECRET), ("severity", "RETRACTED")):
        bad = deepcopy(feed)
        bad["advisories"][0]["database_specific"][key] = value
        del bad["feed_id"]
        bad["feed_id"] = execution.digest(bad)
        with pytest.raises(ValueError, match="invalid public feed"):
            advisory.decode(json_bytes(bad))


def test_missing_projection_is_not_a_withdrawal(pair, tmp_path):
    a, _ = pair
    install(tmp_path, "v3", missing=True)
    partial = build(a, freeze_gene(tmp_path))
    assert not partial["advisories"]
    (finding,) = Index(partial).scan(a)["findings"]
    assert finding["reason"] == "coverage_gap"
    install(tmp_path, "v4", missing=True, complete=True)
    complete = build(a, freeze_gene(tmp_path))
    (item,) = complete["advisories"]
    assert item["database_specific"]["status"] == "WITHDRAWN_OR_MERGED"
    assert item["database_specific"]["severity"] == "REVIEW"
    dep = {
        "format": workflow.DEPENDENCIES,
        "steps": [
            {
                "id": name,
                "depends": [{"record": RECORD, "field": STARS, "pointer": f"/clinvar_variants/rows/{i}/stars"}],
            }
            for i, name in enumerate(("other", "lost"))
        ],
    }
    (finding,) = Index(complete).scan(a, dep, labels=True)["findings"]
    assert finding["steps"] == ["lost"]


def test_operator_trust_history_and_resources(pair, tmp_path):
    a, b = pair
    first, second = build(a, a), build(a, b, SECOND)
    one, two = tmp_path / "one", tmp_path / "two"
    store.publish(one, first)
    store.publish(two, second)
    with pytest.raises(ValueError, match="independent"):
        store.install(one, "clinvar")
    with pytest.raises(ValueError, match="digest"):
        store.install(one, "clinvar", expected=second["feed_id"])
    with pytest.raises(ValueError, match="stream"):
        store.install(one, "other", expected=first["feed_id"])
    store.install(one, "clinvar", expected=first["feed_id"])
    sent = queue.Queue()
    session = server.Subscriptions(None, sent.put)
    latest = "bio://drift/clinvar/latest.json"
    old = "bio://drift/clinvar/2026-W49.json"

    def call(action, uri):
        return server.handle("resources/" + action, {"uri": uri}, [None], subscriptions=session)

    try:
        for uri in (latest, old):
            call("subscribe", uri)
        assert call("read", latest)["ttlMs"] == 0
        store.install(two, "clinvar", expected=second["feed_id"])
        assert sent.get(timeout=3)["params"] == {"uri": latest}
        assert store.read(old) == first and store.read(latest) == second
        stable = f"bio://drift/clinvar/{first['feed_id']}.json"
        assert call("read", stable)["ttlMs"] > 0
        assert stable in {r["uri"] for r in server.handle("resources/list", {}, [None])["resources"]}
        project = Project.parse(
            {"format": "biomount.project.v1", "name": "panel", "assembly": "GRCh38", "genes": ["HBB"]}
        )
        assert all(
            r["uri"].startswith(project.prefix)
            for r in server.handle("resources/list", {}, [None], project=project)["resources"]
        )
        with pytest.raises(server.RpcError):
            server.handle("resources/read", {"uri": latest}, [None], project=project)
        store.install(two, "clinvar", expected=second["feed_id"])
        with pytest.raises(ValueError, match="rollback"):
            store.install(one, "clinvar", expected=first["feed_id"])
        assert sent.empty()
        with pytest.raises(server.RpcError):
            call("read", "bio://drift/../index.json")
        with pytest.raises(server.RpcError):
            server.handle("resources/read", {"uri": latest}, [None], snapshot=a)
        (store._root() / (second["feed_id"] + ".json")).write_bytes(json_bytes(first))
        with pytest.raises(ValueError, match="digest"):
            store.load("clinvar")
    finally:
        session.close()


@pytest.mark.skipif(not shutil.which("ssh-keygen"), reason="OpenSSH is required")
def test_signed_review_only(pair, tmp_path):
    a, b = pair
    folder = tmp_path / "feed"
    assert (
        main(
            [
                "advisory",
                "build",
                "--baseline",
                str(a.root),
                "--current",
                str(b.root),
                "--stream",
                "clinvar",
                "--observed",
                FIRST,
                "--public",
                "--out",
                str(folder),
            ]
        )
        == 0
    )
    key, trust, receipt = [tmp_path / k for k in ("key", "trust", "receipt")]
    subprocess.run(["ssh-keygen", "-q", "-t", "ed25519", "-N", "", "-f", key], check=True)
    trust.write_text("editor " + key.with_suffix(".pub").read_text())
    assert (
        main(["attest", "sign", str(folder), "--identity", "editor", "--key", str(key), "--out", str(receipt)]) == 0
    )
    cmd = [
        "advisory",
        "install",
        str(folder),
        "--stream",
        "clinvar",
        "--receipt",
        str(receipt),
        "--allowed-signers",
        str(trust),
        "--identity",
    ]
    assert main([*cmd, "other"]) != 0
    assert not store.catalog()["streams"]
    assert main([*cmd, "editor"]) == 0
    (folder / "feed.json").write_bytes(json_bytes(build(a, b, SECOND)))
    assert main([*cmd, "editor"]) != 0
    (folder / "secret.txt").write_text(SECRET)
    assert main(["advisory", "verify", str(folder)]) != 0
    assert store.load("clinvar") == build(a, b)


def test_versioned_vcv_cross_panel_and_identity(tmp_path, pair):
    def project_from_table(tag, original, revision, *, single=False, wrong=False):
        lines = (tmp_path / (original + ".tsv")).read_text().splitlines()
        rows = [lines[0] + "\tVCV"]
        for i, line in enumerate(lines[1:], 1):
            if single and i == 1:
                continue
            rows.append(line + f"\tVCV{(i + 1 if wrong else i):09d}.{revision}")
        path = tmp_path / (tag + ".tsv")
        path.write_text("\n".join(rows) + "\n")
        local._install("clinvar-variants", tag, path, URL, None, False, False)
        return freeze_gene(tmp_path, sample_derived=["genes"] if single else [])

    a = project_from_table("panel-old", "v1", 12)
    b = project_from_table("panel-now", "v2", 14)
    feed = advisory.build(a, b, "clinvar", FIRST, public=True, sources=["clinvar"])
    (notice,) = feed["advisories"]
    assert notice["affected"][0]["versions"] == ["VCV000000002.12"]
    assert "gene.symbol" not in json.dumps(feed)
    # The private slice has a different filename, row offset, record digest and release name.
    old = project_from_table("local", "v1", 12, single=True)
    new = project_from_table("later", "v2", 14, single=True)
    between = project_from_table("middle", "v1", 13, single=True)
    assert Index(feed).scan(between)["findings"][0]["reason"] == "in_range"
    (finding,) = Index(feed).scan(old, labels=True)["findings"]
    assert finding["pointer"] == "/clinvar_variants/rows/0/stars" and finding["state"] == "match"
    assert Index(feed).scan(new)["summary"]["already_current"] == 1
    different = project_from_table("other", "v2", 12, single=True)
    assert Index(feed).scan(different)["findings"][0]["reason"] == "value_mismatch"
    with pytest.raises(ValueError, match="VCV"):
        project_from_table("wrong", "v1", 12, wrong=True)
    with pytest.raises(ValueError, match="predates"):
        build(b, a)


def test_no_broadening_a_whole_record_citation_or_replacing_the_anchor(pair, tmp_path):
    a, b = pair
    feed = build(a, b)
    reads = ReadSet(a, tmp_path / "read.json")
    reads.deliver(RECORD, len)
    reads.cite(RECORD, None, "classification")
    graph = {
        "format": workflow.DEPENDENCIES,
        "steps": [
            {
                "id": "both",
                "claims": ["summary"],
                "depends": [
                    {"record": RECORD, "field": STARS},
                    {"claim": "classification", "field": "clinvar.classification"},
                ],
            }
        ],
    }
    (finding,) = Index(feed).scan(a, graph, reads.path, labels=True)["findings"]
    assert finding["claims"] == {"summary": "REVIEW"}
    store.publish(tmp_path / "one", feed)
    store.install(tmp_path / "one", "clinvar", expected=feed["feed_id"])
    other = build(b, b, SECOND)
    store.publish(tmp_path / "two", other)
    with pytest.raises(ValueError, match="baseline"):
        store.install(tmp_path / "two", "clinvar", expected=other["feed_id"])
    assert store.load("clinvar") == feed


def test_unfrozen_inputs_only_request_review(pair, tmp_path, capsys):
    a, b = pair
    feed = build(a, b)
    folder = tmp_path / "candidate"
    store.publish(folder, feed)
    store.install(folder, "clinvar", expected=feed["feed_id"])
    manuscript = tmp_path / "draft.md"
    manuscript.write_text(SECRET + " VCV000000002.1 VCV000000002.1\nVCV0000000023")
    capsys.readouterr()
    assert main(["audit", str(manuscript), "--stream", "clinvar", "--fail-on", "review"]) == 1
    result = capsys.readouterr().out
    assert SECRET not in result
    audit = json.loads(result)
    (finding,) = audit["findings"]
    assert finding["reason"] == "identifier_only" and audit["summary"]["matches"] == 0
    assert audit["summary"]["uncovered"] == 1 and not finding["claims"]
    vcf = tmp_path / "input.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.3\n##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + SECRET
        + "\n11\t5227002\t.\tT\tA\t.\t.\tVariationID=2\tGT\t0/1\n11\t5227001\t2\tA\tG\t.\t.\t.\tGT\tVCV000000002\n"
    )
    assert main(["audit", str(vcf), "--stream", "clinvar", "--fail-on", "incomplete"]) == 1
    result = capsys.readouterr().out
    assert SECRET not in result
    stats = json.loads(result)["summary"]
    assert stats["review"] == 1 and stats["matches"] == 0 and stats["unassessed_records"] == 1


def test_demo_localized_presentation_preserves_evidence(tmp_path, monkeypatch):
    from biomount import advisory_cli, watch_demo
    result = watch_demo.run()
    en, zh = tmp_path / "en", tmp_path / "zh"
    monkeypatch.delenv("BIOMOUNT_LANG", raising=False)
    advisory_cli._write(en, result)
    monkeypatch.setenv("BIOMOUNT_LANG", "zh")
    advisory_cli._write(zh, result)
    assert (en / "README.md").read_text(encoding="utf-8").startswith("# Local evidence audit")
    assert (zh / "README.md").read_text(encoding="utf-8").startswith("# 本地证据公告审计")
    for name in ("audit.json", "findings.tsv"):
        assert (en / name).read_bytes() == (zh / name).read_bytes()


def test_literature_claims_are_bound_to_one_pmid_in_a_multi_paper_record(tmp_path):
    from biomount import claim_v3
    from biomount.local import literature
    from test_literature import PROJECT, SOURCE

    literature.install([SOURCE], "r1")
    snapshot = Snapshot(freeze(tmp_path / "store", project=Project.load(PROJECT))["directory"])
    field = "literature.retraction"
    term = {"field": field, "record": "literature/vep-mane/network.json", "op": "==", "value": False}
    nodes = {name: {**term, "pmid": pmid} for name, pmid in
             (("one", "11125122"), ("other", "19474294"), ("absent", "987654321"))}
    rules = {"format": claim_v3.FORMAT, "nodes": nodes, "claims": [{"id": k, "root": k} for k in nodes]}
    # Synthetic coverage gap. No actual retraction is assumed.
    gap = {"field": field, "keys": ["PMID:11125122"], "scope": {}, "value_sha256": None}
    feed = advisory._envelope("lit", FIRST, "1"*64, "2"*64, "3"*64, "4"*64, [gap])
    report = Index(feed).scan(snapshot, labels=True, rules=rules)
    finding, = report["findings"]
    assert finding["claims"] == {"one": "REVIEW"}
    assert report["summary"]["unresolved_dependencies"] == 1


def test_claim_frequency_guards_use_the_right_stratum(tmp_path, monkeypatch):
    from biomount import claim_v3
    from biomount.reference import chromosome
    from test_claims import AF

    project = Project.parse({"format": "biomount.project.v1", "name": "panel", "assembly": "GRCh38",
                             "variants": ["11-5227002-T-A"]})
    vrs = "ga4gh:VA.JGrSjQEcYOJ14vlkvm7sIyYSgHfpC5UG"
    record = {"results": [{"assembly": "GRCh38", "normalization_status": "normalized",
                           "refget": chromosome("GRCh38", "11").refget, "vrs_id": vrs,
                           "spdi": "NC_000011.10:5227001:T:A"}],
              "population_frequency": {"reference_assembly": "GRCh38", "dataset": "gnomad_r4",
                                       "coverage": {"exome": "observed"},
                                       "exome": {"af": 0.0, "an": 20000, "ac": 0, "filters": [],
                                                 "faf95": {"popmax": 0.00001, "popmax_population": "afr"}}}}
    monkeypatch.setattr("biomount.snapshots.acquire", lambda kind, *_: {} if kind == "releases" else record)
    snap = Snapshot(freeze(tmp_path / "store", project=project)["directory"])
    nodes = {k: {**AF, "field": "gnomad." + k, "value": 1} for k in ("an", "ac", "faf95_popmax")}
    nodes["other"] = {**nodes["an"], "stratum": "genome"}
    nodes["af"] = AF
    rules = {"format": claim_v3.FORMAT, "nodes": nodes, "claims": [{"id": k, "root": k} for k in nodes]}
    row = {"keys": [vrs], "value_sha256": None,
           "scope": {"assembly": "GRCh38", "dataset": "gnomad_r4", "stratum": "exome"}}
    changes = [{**row, "field": key} for key in ("gnomad.af", "gnomad.af.context")]
    feed = advisory._envelope("frequency", FIRST, "1"*64, "2"*64, "3"*64, "4"*64, changes)
    report = Index(feed).scan(snap, labels=True, rules=rules)
    assert report["summary"]["unresolved_dependencies"] == 1
    assert {r["field"] for r in report["findings"]} == {"gnomad.af", "gnomad.af.context"}
    for finding in report["findings"]:
        assert finding["claims"] == dict.fromkeys(("an", "ac", "af", "faf95_popmax"), "REVIEW")
