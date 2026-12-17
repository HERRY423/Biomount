"""A deterministic engine control restricted to the 50 archived public VCV pairs."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory

from benchmarks.recheck_vcv import validate
from biomount import claim_v3, drift, policy
from biomount.projects import json_bytes
from biomount.snapshots import Snapshot, digest

from .score import HERE, PAIRS


def graph(cases):
    # Conditions depend exclusively on each baseline.
    spec = {"format": claim_v3.FORMAT, "nodes": {}, "claims": []}
    nodes = spec["nodes"]
    for key, card in cases.items():
        src = {"record": f"gene/{card['gene']}/record.json", "variation_id": int(key[3:])}
        nodes[key + "-class"] = {**src, "field": "clinvar.classification", "op": "==", "value": card["t0"]["class"]}
        nodes[key + "-stars"] = {**src, "field": "clinvar.review_status",
                                 "op": "<" if card["t0"]["value"] < 2 else ">=", "value": 2}
        nodes[key] = {"all": [key + "-class", key + "-stars"]}
        spec["claims"].append({"id": key, "root": key})
    return claim_v3.parse(json_bytes(spec))


def replay(cases):
    spec = graph(cases)
    responses = []
    with TemporaryDirectory() as directory, policy.mount("offline"):
        root = Path(directory).resolve()
        # Normalize checkout line endings before checking the published byte pin.
        archive = root / "panel.json"
        archive.write_bytes((HERE.parent / "results/recheck-vcv-pairs.json").read_bytes().replace(b"\r\n", b"\n"))
        if digest(archive.read_bytes()) != PAIRS:
            raise ValueError("unexpected VCV input")
        ids = validate(archive, root)
        if ids["discrepancies"]:
            raise ValueError("VCV projection differs from archived source")
        snaps = {"baseline": Snapshot(root / "frozen" / ids["baseline"]),
                 "current": Snapshot(root / "drift/snapshots" / ids["current"])}
        _, files = claim_v3.evaluate(snaps, drift.compare(**snaps), spec)
        doc = json.loads(files["claims.json"])
        claim_v3.verify(doc, files)
        for claim in doc["claims"]:
            key = claim["id"]
            stars = doc["proof_tree"][key + "-stars"]
            record = json.loads(snaps["current"].read(stars["selector"]["record"])[1])
            row, = [r for r in record["clinvar_variants"]["rows"] if r["variation_id"] == int(key[3:])]
            # Translate the verified projection into the same citation space as the agents.
            result = {"revision": row["vcv"], "class": doc["proof_tree"][key + "-class"]["current"]["actual"],
                      "value": stars["current"]["actual"], "archive_sha256": PAIRS}
            responses.append({"id": key, "status": claim["status"], "receipt": digest(json_bytes([key, "t1", result])),
                              "value": result["value"]})
    return responses
