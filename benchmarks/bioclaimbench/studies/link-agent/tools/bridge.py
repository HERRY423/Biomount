"""Compare PMID-only and resolved-DOI queries with the offline pack and a mounted MCP screen."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from time import monotonic_ns

from fetch_records import ROOT, require, inputs

CATALOG = json.loads((ROOT / "protocol/design.json").read_bytes())["catalog"]
FIELDS = (
    "file",
    "line",
    "source",
    "kind",
    "id",
    "action",
    "review_url",
    "temporary_removal",
    "reported_kind",
    "notice_identity",
    "related_url",
)


def prepared(pmid, record, enable):
    require(record["pmid"] == pmid and type(pmid) is int, "different work")
    doi = record.get("doi") if enable else None
    require(
        not doi or re.fullmatch(r"10\.\d{4,9}/[-._;()/:a-z0-9+]{1,240}", doi), "unexpected DOI content"
    )
    return (f"PMID:{pmid}" + (" doi:" + doi if doi else "") + "\n").encode()


def call(exe, home, *args, stdin=None):
    env = {k: v for k, v in os.environ.items() if k in ("PATH", "SystemRoot", "LD_LIBRARY_PATH", "LANG")}
    env.update(HOME=str(home), BIOMOUNT_MODE="offline", PYTHONDONTWRITEBYTECODE="1", NO_COLOR="1")
    before = monotonic_ns()
    p = subprocess.run(
        [exe, "--mode", "offline", *args],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        input=stdin,
        env=env,
        cwd=home,
        timeout=160,
    )
    elapsed = monotonic_ns() - before
    if p.returncode:
        raise RuntimeError(p.stderr.decode(errors="replace")[-350:])
    if stdin is None:
        return json.loads(p.stdout), elapsed
    return {r["id"]: r["result"] for r in map(json.loads, p.stdout.splitlines()) if "id" in r}, elapsed


def requests(screens):
    rpc = [
        (
            "initialize",
            dict(
                protocolVersion="2025-11-25",
                capabilities={},
                clientInfo=dict(name="bm-review", version="1.0.0"),
            ),
        ),
        ("tools/list", {}),
        ("tools/call", dict(name="schema_search", arguments=dict(domain="screen"))),
    ]
    for name in screens:
        rpc.append(
            (
                "tools/call",
                dict(name="epistemic_exec", arguments=dict(script=[dict(op="screen", name=name)])),
            )
        )
    return b"".join(
        (json.dumps(dict(jsonrpc="2.0", method=method, params=params, id=i)) + "\n").encode()
        for i, (method, params) in enumerate(rpc)
    )


def run(bm, metadata, ids):
    records = metadata["records"]
    require(set(records) == set(map(str, ids)), "wrong provider identifiers")
    results = {}
    timings = dict(pmid_batch_ns=[], resolved_batch_ns=[], single_pack_ns=[], serve_batch_ns=[])
    for i in range(0, len(ids), 10):
        batch = ids[i : i + 10]
        with tempfile.TemporaryDirectory() as f:
            home = Path(f)
            screens = {}
            expected = {}
            names = [f"work{n}" for n in range(len(batch))]
            files = [v + ".qmd" for v in names]
            for stage in ["pmid", "resolved"]:
                for uid, file in zip(batch, files):
                    (home / file).write_bytes(prepared(uid, records[str(uid)], stage == "resolved"))
                scan, elapsed = call(bm, home, "radar", *files, "--limit", "1000", "--json")
                timings[stage + "_batch_ns"].append(elapsed)
                require(
                    scan["release"]["manifest_sha256"] == CATALOG and not scan["omitted"],
                    "wrong or partial release",
                )
                for n, (uid, file) in enumerate(zip(batch, files), 1):
                    hits = [dict(row, file=1) for row in scan["findings"] if row["file"] == n]
                    require(
                        scan["inputs"][n - 1]["decoded_sha256"]
                        == sha256((home / file).read_bytes()).hexdigest(),
                        "unexpected study bytes",
                    )
                    row = results.setdefault(str(uid), {})
                    row[stage] = [
                        dict(kind=h["kind"], id=h["id"], notice=h["notice"])
                        for h in hits
                        if h["source"] == "retractions"
                    ]
                    if stage == "resolved":
                        expected[uid] = hits
            for uid, name, file in zip(batch, names, files):
                receipt = name + ".receipt.json"
                result, elapsed = call(
                    bm, home, "pack", "run", "paper/live-shield", file, "--out", receipt
                )
                timings["single_pack_ns"].append(elapsed)
                raw = (home / receipt).read_bytes()
                require(json.loads(raw) == result, "different receipt")
                report = result["result"]
                require(
                    report["release"]["manifest_sha256"] == CATALOG and not report["omitted"],
                    "different release",
                )
                require(report["findings"] == expected[uid], "standalone and batch results differ")
                require(len(expected[uid]) <= 5, "cannot expose every finding")
                screens[name] = dict(
                    pack="paper/live-shield", files=[file], examples=True, sha256=sha256(raw).hexdigest()
                )
            (home / "profile.json").write_text(json.dumps(dict(screens=screens)))
            reply, elapsed = call(bm, home, "serve", "--profile", "profile.json", stdin=requests(screens))
            timings["serve_batch_ns"].append(elapsed)
            require(
                reply[2]["structuredContent"]["results"][0]["names"] == sorted(names), "wrong capabilities"
            )
            for j, (uid, name) in enumerate(zip(batch, names), 3):
                out = reply[j]
                require(not out.get("isError"), "MCP error")
                (item,) = out["structuredContent"]["results"]
                require(
                    item["catalog"]["manifest_sha256"] == CATALOG
                    and item["pack"] == "paper/live-shield"
                    and item["receipt_file_sha256"] == screens[name]["sha256"],
                    "wrong screen",
                )
                require(
                    item["examples"] == [{k: h[k] for k in FIELDS if k in h} for h in expected[uid]],
                    "mounted screen differs from the frozen receipt",
                )
                result = results[str(uid)]
                result.update(
                    receipt=screens[name]["sha256"], examples=item["examples"], status=item["status"]
                )
        print(i + len(batch), "of", len(ids), "screens", flush=True)
    return dict(catalog=CATALOG, records=results), timings


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bm", default="bm")
    p.add_argument("--metadata", type=Path, default=ROOT / "protocol/metadata.json")
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    source = json.loads(a.metadata.read_bytes())
    _, ids = inputs()
    exe = shutil.which(a.bm)
    require(exe, "missing installed command")
    results, times = run(str(Path(exe).absolute()), source, ids)
    if a.out:
        a.out.mkdir(exist_ok=False)
        for name, doc in (("screens", results), ("timing", times)):
            (a.out / (name + ".json")).write_text(json.dumps(doc, sort_keys=True, indent=2) + "\n")
    else:
        require(results == json.loads((ROOT / "protocol/screens.json").read_bytes()), "different screen")
