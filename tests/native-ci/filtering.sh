#!/usr/bin/env bash
# Run with a caller-supplied, digest-pinned public R object. All outputs are local.
set -euo pipefail
work=$2
Rscript --vanilla tests/native-ci/filtering.R "$1" "$work"
check_airway_fit() {
    local args=(--mode offline pack run rnaseq/nf-core-de "$work/$1.tsv"
        --source "family=$work/family.txt" --source "diagnostics=$work/$2.tsv"
        --source "design=$work/design.tsv" --set donor=cell --set condition=dex
        --set model="$3" --set require_design=true --set alpha=0.1 --summary)
    python -m biomount "${args[@]}" --out "$work/$4.json"
    python -m biomount "${args[@]}" --check "$work/$4.json"
}
check_airway_fit results diagnostics donor_blocked replay
check_airway_fit unblocked unblocked-diagnostics independent negative
python - "$work" <<'PY'
import csv
import json
from pathlib import Path
import sys

root = Path(sys.argv[1])

def records(name):
    with (root / (name + ".tsv")).open() as stream:
        yield from csv.DictReader(stream, delimiter="\t")

def selections(name):
    rows = {row["gene_id"]: row["padj"] for row in records(name)}
    tested = {key for key, val in rows.items() if val != "NA"}
    return rows.keys(), tested, {key for key in tested if float(rows[key]) < 0.1}

receipt = json.loads((root/"replay.json").read_bytes())
result = receipt["result"]
assert result["status"] == "supported" and result["family"] == "inventory_matched"
negative = json.loads((root/"negative.json").read_bytes())
control = negative["result"]
assert control["status"] == "falsified" and control["family"] == "inventory_matched"
assert result["replication"]["reasons"] == [] and control["replication"]["reasons"] == ["unmodeled_pairing"]
for fit, table in ((result, "expected"), (control, "unblocked-expected")):
    rows = list(records(table))
    assert len(rows) == fit["total"] == 63677
    expect = {row["id"]: (i, row["reason"]) for i, row in enumerate(rows, 2) if row["reason"] != "tested"}
    actual = {key: (data["line"], data["reason"]) for key, data in fit.pop("excluded").items()}
    assert actual == expect and fit["tested"] + len(actual) == len(rows)
    fit.pop("directions")
    units = fit["replication"]
    assert units["units_per_condition"] == [4, 4] and units["paired_units"] == units["units"] == 4
    assert fit["bh_valid"] and fit["total"] == 63677
for key in ("family", "design"):
    assert receipt["files"][key] == negative["files"][key]
left, a, x = selections("results")
right, b, y = selections("unblocked")
assert left == right == {row["id"] for row in rows}
assert len(a) == result["tested"] and len(b) == control["tested"]
summary = {key: int(value) for key, value in next(records("selection")).items()}
assert summary == dict(tested_in_both=len(a & b), selected_in_both=len(x & y), paired_only=len(x - y),
                       unblocked_only=len(y - x), discordant_among_tested_in_both=len((a & b) & (x ^ y)))
report = dict(inputs=receipt["files"], result=result, receipt=receipt["receipt_sha256"],
              settings=receipt["settings"], matched_lines=len(rows),
              negative=dict(inputs=negative["files"], result=control, receipt=negative["receipt_sha256"],
                            settings=negative["settings"]),
              selection=summary, scope="Airway, ~ cell + dex vs ~ dex. Same counts, trt vs untrt, padj < 0.1.")
(root/"filtering.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
print(result["missing"], result["tested"])
PY
