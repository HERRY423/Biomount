"""Using the mount from Python pipelines (Snakemake rules, notebooks, scripts).

The mount is just files and executables: no client library, no API keys in code.
"""

import io
import json
import os
import subprocess
import time

import pandas as pd

BIO = os.environ.get("BIO", os.path.expanduser("~/bio"))


def bio(tool: str, retries: int = 20, **kwargs):
    """Run a mounted tool; retry while it answers BIOMOUNT_PENDING."""
    for _ in range(retries):
        p = subprocess.run([f"{BIO}/tools/{tool}", json.dumps(kwargs)], capture_output=True, text=True)
        if p.returncode == 0:
            return pd.read_csv(io.StringIO(p.stdout), sep="\t") if kwargs.get("format") == "tsv" else (
                json.loads(p.stdout) if p.stdout.lstrip().startswith("{") else p.stdout)
        if "BIOMOUNT_PENDING" in p.stdout + p.stderr:
            time.sleep(3)
            continue
        raise RuntimeError(p.stdout + p.stderr)
    raise TimeoutError(tool)


if __name__ == "__main__":
    genes = ["TP53", "PTEN", "BRCA2"]
    constraint = pd.DataFrame([bio("gnomad_constraint", gene=g) for g in genes])[["gene", "pLI", "LOEUF", "mis_z"]]
    print(constraint)

    vep = bio("variant_annotate", variant="7-140753336-A-T,17-7674220-C-T", format="tsv")
    print(vep[["input", "gene_symbol", "hgvsp", "clinvar_significance"]])

    # Resources are plain files
    with open(f"{BIO}/resources/bio/gene/TP53/record.json") as fh:
        rec = json.load(fh)
    print(rec["gene"]["mane"], rec["gnomad_constraint"])
