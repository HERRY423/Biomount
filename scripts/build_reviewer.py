"""Build a standalone viewer only after testing the same kernel in four runtimes."""

import argparse
import ctypes
import hashlib
import itertools
import json
import math
import operator
import shutil
from pathlib import Path
import subprocess
import sys
import tempfile
from base64 import b64encode

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from biomount import bcr, belnap, claim_v3, policy, study


def reference(op, a, b):
    if op < 6:
        return int((operator.eq, operator.ne, operator.lt, operator.le, operator.gt, operator.ge)[op](a, b))
    if max(a, b) > 2:
        return 255
    if op == 9:
        return 2 if 2 in (a, b) else b if a else 3
    symbols = [False, True, None]
    result = claim_v3.kleene(("all", "any", "not")[op-6], [symbols[a], symbols[b]])
    return symbols.index(result)


def typed_grid():
    """Independent numeric and nominal expectations for native and browser kernels."""
    values = (
        (-1e100, -1.25, -1., 0., 1., 1.25, 1e100),
        (0., 1e-300, 1e-5, math.nextafter(.05, 0.), .05, math.nextafter(.05, 1.), 1.),
        (0, 1, 2, 100000, 2**53 - 1),
        (0, 1, 2, 7),
    )
    for kind, domain in enumerate(values):
        for op, a, b in itertools.product(range(6), domain, domain):
            answer = 255 if kind == 3 and op > 1 else reference(op, a, b)
            yield [kind, op, a, b, answer]
    for op in range(6):
        yield [4, op, 0, 0, 2]
        for kind, invalid in ((1, -1e-15), (1, 1.01), (2, -.5), (2, 2**53), (3, .5), (5, 0)):
            yield [kind, op, invalid, 0, 255]
            yield [kind, op, 0, invalid, 255]


def discovery_grid():
    events = ("unchanged", "now_supported", "conflicted", "now_false", "now_falsified", "lost_evidence")
    for op, a, b in itertools.product(range(6), range(5), range(5)):
        value = 255
        if max(a, b) < 4 and op < 5:
            left, right = belnap.Truth(a), belnap.Truth(b)
            if op == 4:
                value = events.index(belnap.transition(left, right))
            else:
                name = ("all", "any", "not", "merge")[op]
                value = belnap.combine(name, [left] if op == 2 else [left, right]).value
        yield [op, a, b, value]


def discovery_fixture(root):
    """Exercise every state transition through the same public BCR reader."""
    import biomount as bm
    rows = list(itertools.product(("N", "T", "F", "B"), repeat=2))
    for i, name in enumerate(("before", "after")):
        (root / (name + ".tsv")).write_text("id\tvalue\n" + "".join(
            "".join(row) + "\t" + row[i] + "\n" for row in rows), encoding="ascii")
    with bm.session("grid", root=root / "radar", public=True) as session:
        table = session.bind_table(root / "after.tsv", key="id", before=root / "before.tsv")
        for pair in rows:
            key = "".join(pair)
            name = key * 46 if key == "BB" else key
            session.claim(name, table[key].value.classify(supports=["T"], refutes=["F"], conflicts=["B"]))
    model = bm.open_session(session.lock, expect_lock=session.receipt["sha256"])
    study.locked("publish", ["--locked", str(session.lock), "--out", str(root / "discovery")])
    names = ("id", "baseline", "current", "event")
    (root / "transitions.json").write_text(json.dumps([
        {k: row[k] for k in names} for row in model.radar["claims"]]), encoding="ascii")


def planning_fixture(root, native):
    """Compare every exported single-action scenario with browser replay."""
    from biomount import gap_planner, linked_study, native_graph, session_review
    folder = shutil.copytree(ROOT / "examples/planning", root / "gap-study")
    if linked_study.command(["--root", str(folder), "--plan", "plan.json"]):
        raise ValueError("linked study failed")
    lock = folder / "biomount.lock"
    view = session_review.load(lock, hashlib.sha256(lock.read_bytes()).hexdigest())
    policy = json.loads((folder / "policy.json").read_bytes())
    result = gap_planner.result(view, policy, native=native_graph.Kernel(native))
    (root / "gaps.json").write_text(json.dumps(result), encoding="ascii")
    for name, extra in (("linked", []), ("linked-signed", ["--identity", "test@example.org",
                                                            "--key", str(root / "review")])):
        study.locked("publish", ["--locked", str(lock), "--out", str(root / name), *extra])

    flow = root / "flow"
    shutil.copytree(folder / "workflow", flow)
    upstream = ROOT / "tests/upstream"
    shutil.copyfile(upstream / "clinvar_20261208_papu.vcf.gz", flow / "sites.vcf.gz")
    shutil.copyfile(upstream / "treatment_mCherry_hND6_.deseq2.results.tsv", flow / "de.tsv")
    if linked_study.command(["--root", str(flow), "--plan", "plan.json", "--workflow",
                             "nf-core/differentialabundance", "--revision", "control", "--params", "params.json"]):
        raise ValueError("workflow study failed")
    study.locked("publish", ["--locked", str(flow / "biomount.lock"), "--native", str(native),
                             "--out", str(root / "workflow")])


def build(wasm, engine, native, output):
    viewer = ROOT / "integrations/reviewer"
    triples = list(itertools.product(range(10), range(5), range(5)))
    expected = bytes(reference(*t) for t in triples)
    lib = ctypes.CDLL(str(native.resolve()))
    lib.bm_decide.argtypes = [ctypes.c_uint32] * 3
    lib.bm_decide.restype = ctypes.c_uint32
    if bytes(lib.bm_decide(*t) for t in triples) != expected:
        raise ValueError("Python FFI mismatch")
    if subprocess.check_output([engine.resolve(), "--decisions"]) != expected:
        raise ValueError("Rust CLI mismatch")
    grid = list(typed_grid())
    lib.bm_compare.argtypes = [ctypes.c_uint32] * 2 + [ctypes.c_double] * 2
    lib.bm_compare.restype = ctypes.c_uint32
    if any(lib.bm_compare(*case) != value for *case, value in grid):
        raise ValueError("Typed FFI mismatch")
    with policy.mount("offline"), tempfile.TemporaryDirectory() as folder:
        pair, crate = Path(folder) / "study", Path(folder) / "receipt"
        study.init_pair(pair)
        args = ["--baseline", pair / "baseline", "--current", pair / "current", "--rules", pair / "review.claim"]
        if bcr.main([*map(str, args), "--out", str(crate)]):
            raise ValueError("BCR example failed")
        pin = hashlib.sha256((crate / "statement.json").read_bytes()).hexdigest()
        if subprocess.check_output(["node", viewer / "check.cjs", wasm, crate, pin]) != expected:
            raise ValueError("WASM mismatch")
        # Generate a synthetic AF control through the public capture path.
        from biomount import workflow_adapter, snapshots
        from biomount.projects import Project, json_bytes
        from biomount.reference import chromosome
        from unittest.mock import patch
        project = Project.parse({"format": "biomount.project.v1", "name": "test", "assembly": "GRCh38",
                                 "variants": ["11-5227002-T-A"]})
        data = {"results": [{"assembly": "GRCh38", "normalization_status": "normalized",
                            "refget": chromosome("GRCh38", "11").refget, "vrs_id": "ga4gh:VA.fixture",
                            "spdi": "NC_000011.10:5227001:T:A"}],
                "population_frequency": {"reference_assembly": "GRCh38", "dataset": "gnomad_r4",
                    "coverage": {"exome": "observed"}, "exome": {"af": 0.00001, "an": 100000, "ac": 1, "filters": []}}}
        with patch("biomount.snapshots.acquire", side_effect=lambda kind, *_: {} if kind == "releases" else data):
            frozen = snapshots.freeze(pair.parent / "control", project=project)["directory"]
        term = dict(record="variant/GRCh38/11-5227002-T-A/annotation.json",
                    field="gnomad.af", stratum="exome", op="<", value=0.0001)
        (pair / "af.json").write_bytes(json_bytes({"format": claim_v3.FORMAT, "nodes": {"af": term},
                                                    "claims": [{"id": "low", "root": "af"}]}))
        for name, baseline, current, rules in [
            ("af", frozen, frozen, pair / "af.json"),
            ("mixed", pair / "baseline", pair / "current", ROOT / "examples/pillars/rules.json"),
        ]:
            if bcr.main(["--baseline", str(baseline), "--current", str(current), "--rules", str(rules),
                         "--out", str(crate.parent / name)]):
                raise ValueError("multi-field fixture failed")
        (pair / "params.json").write_bytes(b"{}")
        for side, effect in (("old", "1.2"), ("new", "-0.3")):
            (pair / (side+".tsv")).write_text("gene_id\tpadj\tlog2FoldChange\nExample\t0.004\t"+effect+"\n")
        lock = pair / "biomount.lock"
        if workflow_adapter.main(["--workflow","nf-core/differentialabundance","--revision","control",
                                  "--root", str(pair), "--params", str(pair / "params.json"), "--out", str(lock),
                                  "--table", str(pair / "new.tsv"), "--before", str(pair / "old.tsv"),
                                  "--key","gene_id","--row","Example","--test","padj","<","0.05",
                                  "--test","log2FoldChange",">","1","--public-table"]):
            raise ValueError("table control failed")
        key = pair.parent / "review"
        subprocess.run(["ssh-keygen", "-q", "-t", "ed25519", "-N", "", "-f", key], check=True)
        study.locked("publish", ["--locked", str(lock), "--identity", "test@example.org", "--key", str(key),
                                 "--out", str(crate.parent / "signed")])
        states = list(discovery_grid())
        lib.bm_belnap.argtypes = [ctypes.c_uint32] * 3
        lib.bm_belnap.restype = ctypes.c_uint32
        if any(lib.bm_belnap(*case) != expected_state for *case, expected_state in states):
            raise ValueError("Four-valued FFI mismatch")
        (pair.parent / "belnap.json").write_text(json.dumps(states), encoding="ascii")
        discovery_fixture(pair.parent)
        planning_fixture(pair.parent, native)
        probe = b"leaf 0\nleaf 2\nmerge 0 1\nprobe 0 1 2\nread 2\n"
        if subprocess.check_output([engine.resolve(), "--graph"], input=probe) != b"0\n2\n2\n3\n2\n":
            raise ValueError("Rust graph probe changed committed state")
        (pair.parent / "typed.json").write_text(json.dumps(grid, allow_nan=False), encoding="ascii")
        subprocess.run(["node", viewer / "check.cjs", wasm, crate, pin, "extended"], check=True)
        print("Linked study checks passed for signed and unsigned receipts, graph probes and tamper controls")
        print(f"{len(states)} Belnap decisions and 16 discovery transitions matched after paired receipt replay")
        print(f"{len(grid)} typed comparisons matched in Python, native FFI and WASM")
    html = (viewer / "index.html").read_text(encoding="utf-8").replace(
        "/* REPLAY */", (viewer / "replay.js").read_text(encoding="utf-8")
    ).replace("WASM_BYTES", b64encode(wasm.read_bytes()).decode())
    with output.open("x", encoding="utf-8", newline="\n") as f:
        f.write(html)
    print(f"{len(expected)} matching decision bytes, SHA-256 {hashlib.sha256(expected).hexdigest()}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("wasm", "engine", "native", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    build(**vars(parser.parse_args()))
