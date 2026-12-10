"""Ingest real captures, freeze an historical baseline, then recheck selected local releases."""

import argparse
import json
from pathlib import Path

from prepare import HERE, cli


def replay(work):
    releases = json.loads((work / "releases.json").read_bytes())
    imported = json.loads(cli(work, "project", "ingest", "--input", HERE / "plan.json", "--out", work / "project"))
    if (imported["genes"], imported["alleles"], imported["papers"], imported["unresolved"]) != (1, 1, 1, 0):
        raise ValueError("the APP discovery did not resolve all three candidates")
    baseline = json.loads(cli(work, "freeze", "--project", imported["project"], "--store", work / "baseline",
                              "--use", "clinvar-variants=" + releases["historical_clinvar"]))
    cli(work, "verify", baseline["directory"], "--expect", baseline["snapshot_id"])
    report = json.loads(cli(work, "recheck", baseline["directory"], "--against", "current", "--out", work / "monitor",
                            "--use", "clinvar-variants=" + releases["current_clinvar"], codes=(0, 1)))
    current = work / "monitor/snapshots" / report["current"]
    cli(work, "verify", current, "--expect", report["current"])
    for root in (Path(baseline["directory"]), current):
        index = json.loads((root / "evidence.json").read_bytes())
        sources = json.loads((root / "discovery.json").read_bytes())["sources"]
        if len(index["alleles"]) != 1 or len(index["discovery_links"]) != 3 or len(sources) != 3:
            raise ValueError("incomplete linkage between the archived discovery and local evidence")
        row = next(r for r in index["records"] if r["kind"] == "variant")
        variant = json.loads((root / row["path"]).read_bytes())
        result = variant["results"][0]
        if not (result["annotation_status"] == "annotated" and result["vrs_id"] == row["vrs_id"]
                and result["transcripts"] and variant["clinvar_variants"]["rows"]
                and variant["population_frequency"]["exome"]["an"]):
            raise ValueError("incomplete local APP annotation or population evidence")
        if json.loads((root / "paper/1671712/record.json").read_bytes())["status"] != "ok":
            raise ValueError("missing independent PubMed evidence")
    if any(report[k] is not False for k in ("archive_equal", "evidence_equal", "execution_equal", "scientific_content_equal")):
        raise ValueError("the historical ClinVar review change is missing from the content comparison")
    print(json.dumps({"ingest": imported, "historical_baseline": baseline["directory"], "current": str(current),
                      "report": str(work / "monitor/drift.json"), "vrs_id": row["vrs_id"],
                      "evidence_equal": report["evidence_equal"], "execution_equal": report["execution_equal"],
                      "scientific_content_equal": report["scientific_content_equal"],
                      "clinical_release": releases, "drift_id": report["drift_id"]}, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", required=True, type=Path)
    replay(p.parse_args().work.resolve())
