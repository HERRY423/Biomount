"""Revisit fixed public database labels and reported RNA measurements in one offline study."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import biomount as bm
from biomount import policy

ROOT = Path(__file__).resolve().parents[2]
PANEL = ROOT / "benchmarks/bioclaimbench/blind"
RNA = ROOT / "tests/upstream/treatment_mCherry_hND6_.deseq2.results.tsv"


def run(folder):
    from benchmarks.bioclaimbench.panel import PINS
    pins = {PANEL / m: PINS[m] for m in ("2020-12.tsv", "2026-12.tsv")}
    pins[RNA] = "6a34dc13015c143aa885282024913917736c469e83984f44b867ea218c3c69a1"
    with policy.mount("offline"), bm.session("discovery", root=folder, public=True) as s:
        cv = s.bind_table(PANEL / "2026-12.tsv", key="#AlleleID", before=PANEL / "2020-12.tsv",
                          where={"Assembly": "GRCh38"}, observed_on="2026-12-03", retracted=False,
                          identity=["VariationID", "HGNC_ID", "Chromosome", "PositionVCF",
                                    "ReferenceAlleleVCF", "AlternateAlleleVCF"])
        # These claims concern exact labels in a supplied panel. They do not classify people or variants.
        s.claim("new-label", cv["1835039"].ClinicalSignificance == "Pathogenic")
        s.claim("prior-label", cv["19362"].ClinicalSignificance == "Pathogenic")
        s.claim("aggregate", cv["34339"].ClinicalSignificance.classify(
            supports=["Pathogenic", "Likely pathogenic"], refutes=["Benign", "Likely benign"],
            conflicts=["Conflicting classifications of pathogenicity", "Conflicting interpretations of pathogenicity"]))
        de = s.bind_table(RNA, key="gene_id")
        for claim, gene in (("expression", "ENSMUSG00000076613"), ("insufficient", "ENSMUSG00000023978")):
            s.claim(claim, (de[gene].padj < .05) & (de[gene].log2fc > 1))
        if ({e[side] for e in s.events for side in ("baseline", "current")} != set(pins.values())
                or any(sha256(p.read_bytes()).hexdigest() != expected for p, expected in pins.items())):
            raise ValueError("fixture differs from upstream pins")
    return bm.open_session(s.lock, expect_lock=s.receipt["sha256"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    result = run(parser.parse_args().out)
    print(json.dumps(dict(lock_sha256=result.pin, statement_sha256=result.statement(),
                          summary=result.radar["summary"], events=result.radar["events"]), indent=2))
