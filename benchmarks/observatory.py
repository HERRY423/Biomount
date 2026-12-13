"""Exercise four-source ingestion and the full-size guard on generated records only.

Run from the project root with python -m benchmarks.observatory. All generated
inputs and the unsigned candidate are discarded when this benchmark finishes.
"""

import argparse
import gzip
import json
from pathlib import Path
import resource
import sys
import tempfile
import time

from biomount import observatory as obs, policy


def _compressed(path, rows):
    with path.open("wb") as stream, gzip.GzipFile(fileobj=stream, mode="wb", compresslevel=1, mtime=0) as handle:
        for row in rows:
            handle.write(row.encode())


def _vcvs(n, current):
    yield "<ClinVarVariationRelease>\n"
    for i in range(1, n + 1):
        version = 2 if current and i % 1000 == 0 else 1
        yield (f'<VariationArchive VariationID="{i}" Accession="VCV{i:09d}" Version="{version}" '
               'RecordType="classified"><RecordStatus>current</RecordStatus><ClassifiedRecord>'
               '<Classifications><GermlineClassification><ReviewStatus>no assertion criteria provided</ReviewStatus>'
               '<Description>not provided</Description></GermlineClassification></Classifications>'
               '</ClassifiedRecord></VariationArchive>\n')
    yield "</ClinVarVariationRelease>\n"


def _mane(n, current):
    yield "symbol\tHGNC_ID\tRefSeq_nuc\tEnsembl_nuc\tMANE_status\n"
    for i in range(1, n + 1):
        version = 2 if current and i % 1000 == 0 else 1
        yield f"EXAMPLE{i}\tHGNC:{i}\tNM_{i:06d}.{version}\tENST{i:011d}.1\tMANE Select\n"


def inputs(path, n, current):
    path.mkdir()
    _compressed(path / obs.INPUTS["clinvar"], _vcvs(n, current))
    _compressed(path / obs.INPUTS["mane"], _mane(obs.FLOORS["mane"], current))
    with (path / obs.INPUTS["hgnc"]).open("w", encoding="utf-8") as stream:
        stream.write("hgnc_id\tsymbol\tname\tstatus\n")
        for i in range(1, obs.FLOORS["hgnc"] + 1):
            stream.write(f"HGNC:{i}\tEXAMPLE{i}\tgenerated record\tApproved\n")
    with (path / obs.INPUTS["retractions"]).open("w", encoding="utf-8") as stream:
        stream.write("Record ID,OriginalPaperDOI,OriginalPaperPubMedID,RetractionNature,RetractionDate\n")
        for i in range(1 + current, obs.FLOORS["retractions"] + 1 + current):
            stream.write(f"{i},10.0000/example{i},,Correction,2026-01-01\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rows", type=int, default=1_000_000)
    n = parser.parse_args().rows
    if n < obs.FLOORS["clinvar"]:
        parser.error("use at least one million generated VCVs per collection")
    with policy.mount("offline"), tempfile.TemporaryDirectory() as work:
        a, b, out = (Path(work) / p for p in ("baseline", "current", "unsigned-test"))
        inputs(a, n, False)
        inputs(b, n, True)
        start = time.perf_counter()
        result = obs.build(a, b, "2026-12-12", out, scope="full")
        elapsed = time.perf_counter() - start
        expected = {"clinvar": (n // 1000, 0, 0, n - n // 1000),
                    "hgnc": (0, 0, 0, obs.FLOORS["hgnc"]),
                    "mane": (obs.FLOORS["mane"] // 1000, 0, 0, obs.FLOORS["mane"] - obs.FLOORS["mane"] // 1000),
                    "retractions": (0, 1, 1, obs.FLOORS["retractions"] - 1)}
        actual = {s: tuple(counts[k] for k in obs.KINDS) for s, counts in result["counts"].items()}
        if actual != expected:
            raise ValueError("unexpected delta on generated inputs")
        summary = {"synthetic": True, "vcvs_per_input": n, "counts": result["counts"],
                   "verified_shards": len(list((out / "objects").iterdir())), "build_seconds": round(elapsed, 3)}
        if sys.platform.startswith("linux"):
            summary["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
