"""Install the public APP example in its own data directory, using local inputs only."""

import argparse
import csv
import gzip
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path
from xml.etree import ElementTree

HERE = Path(__file__).resolve().parent
LOCAL = HERE / "local"
IMAGE = "ensemblorg/ensembl-vep@sha256:ff3c7e20d68e7e499c0bd79d398c7c121465db65f311ee87df425b2b600b853e"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
HGNC = "https://raw.githubusercontent.com/pofuoku/hgnc-site/09de19b2f89677799e5447a239a6e7757fbc0b06/data/hgnc_complete_set.txt"


def environment(work):
    inherited = {k: v for k, v in os.environ.items() if not k.startswith("BIOMOUNT_")}
    return {**inherited, "BIOMOUNT_MODE": "offline", "BIOMOUNT_DATA_DIR": str(work / "data"),
            "BIOMOUNT_CACHE_DIR": str(work / "cache"), "BIOMOUNT_EGRESS_LEDGER": str(work / "egress.jsonl")}


def cli(work, *args, codes=(0,)):
    proc = subprocess.run([sys.executable, "-m", "biomount", "--mode", "offline", *map(str, args)],
                          stdout=subprocess.PIPE, env=environment(work), text=True)
    if proc.returncode not in codes:
        raise RuntimeError(f"biomount {args[0]} exited {proc.returncode}")
    return proc.stdout


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def install(work, name, path, url, tag):
    cli(work, "data", "install", name, "--input", path, "--release", tag, "--source-url", url,
        "--sha256", digest(path))
    return tag


def table(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def clinvar(work, raw):
    outer = ElementTree.fromstring(raw)
    archive = outer.find("VariationArchive")
    if archive is None or archive.get("VariationID") != "18088":
        raise ValueError("expected ClinVar VariationID 18088")
    allele = archive.find("ClassifiedRecord/SimpleAllele")
    loc = next(s for s in allele.findall("Location/SequenceLocation") if s.get("Assembly") == "GRCh38")
    allele_fields = [loc.get(k) for k in ("Chr", "positionVCF", "referenceAlleleVCF", "alternateAlleleVCF")]
    if allele_fields != ["21", "25891784", "C", "T"]:
        raise ValueError("ClinVar allele differs from the APP case")
    germline = archive.find("ClassifiedRecord/Classifications/GermlineClassification")
    gene = allele.find("GeneList/Gene").get("Symbol")
    tag = archive.get("Accession") + "." + archive.get("Version")
    path = work / (tag + ".tsv")
    table(path, "VariationID AlleleID Assembly Chromosome PositionVCF ReferenceAlleleVCF AlternateAlleleVCF "
          "ClinicalSignificance ReviewStatus NumberSubmitters LastEvaluated GeneSymbol", [
              [archive.get("VariationID"), allele.get("AlleleID"), "GRCh38", *allele_fields,
               germline.findtext("Description"), germline.findtext("ReviewStatus"),
               germline.get("NumberOfSubmitters"), germline.get("DateLastEvaluated"), gene]])
    return install(work, "clinvar-variants", path, f"{EUTILS}?db=clinvar&rettype=vcv&id={tag}", tag)


def local_inputs(work, inputs):
    old_tag = clinvar(work, gzip.decompress((LOCAL / "clinvar-2.xml.gz").read_bytes()))
    latest = clinvar(work, gzip.decompress((inputs / "clinvar-current.xml.gz").read_bytes()) if inputs != LOCAL
                     else gzip.decompress((LOCAL / "clinvar-62.xml.gz").read_bytes()))
    install(work, "hgnc", LOCAL / "hgnc.tsv", HGNC, "APP-09de19b2")
    gene = json.loads(gzip.decompress((inputs / "ensembl-app.json.gz").read_bytes()))
    if (gene.get("id"), gene.get("assembly_name")) != ("ENSG00000142192", "GRCh38"):
        raise ValueError("unexpected Ensembl gene or assembly")
    rows = [(gene["display_name"], "HGNC:620", f"{t['id']}.{t['version']}", m["refseq_match"], m["type"])
            for t in gene["Transcript"] for m in t.get("MANE", [])]
    if not rows:
        raise ValueError("Ensembl did not return MANE mappings for APP")
    mane = work / "mane.tsv"
    table(mane, "symbol HGNC_ID Ensembl_nuc RefSeq_nuc MANE_status", rows)
    install(work, "mane", mane, "https://rest.ensembl.org/lookup/id/ENSG00000142192", "APP-" + digest(mane)[:16])
    pubmed = inputs / "pubmed.xml"
    install(work, "pubmed-records", pubmed, f"{EUTILS}?db=pubmed&id=1671712&retmode=xml", "PMID1671712-" + digest(pubmed)[:16])
    gnomad = json.loads((inputs / "gnomad.json").read_bytes())
    record = gnomad["data"]["variant"]
    if gnomad.get("errors") or not record or record["variant_id"] != "21-25891784-C-T" or not record.get("exome"):
        raise ValueError("missing gnomAD exome observation for this public case")
    pop = record["exome"]
    if any(pop.get(k) is None for k in ("ac", "an", "af")):
        raise ValueError("incomplete gnomAD counts")
    vcf, bed = work / "app.vcf", work / "app.bed"
    vcf.write_text('##fileformat=VCFv4.2\n##reference=GRCh38\n'
                   '##INFO=<ID=AC,Number=A,Type=Integer,Description="Alternate allele count">\n'
                   '##INFO=<ID=AN,Number=1,Type=Integer,Description="Allele number">\n'
                   '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">\n'
                   '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
                   f'21\t25891784\t.\tC\tT\t.\t.\tAC={pop["ac"]};AN={pop["an"]};AF={pop["af"]}\n')
    bed.write_text("21\t25891783\t25891784\n")
    version = "APP-r4-" + digest(vcf)[:16]
    cli(work, "data", "slice", "gnomad", "--input", vcf, "--bed", bed, "--stratum", "exome", "--dataset",
        "gnomad_r4", "--release", version + "-norm2", "--data-version", version,
        "--source-url", "https://gnomad.broadinstitute.org/api")
    return {"historical_clinvar": old_tag, "current_clinvar": latest}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--cache-dir", type=Path, required=True, help="pinned Ensembl cache containing homo_sapiens/84_GRCh38")
    p.add_argument("--reference", type=Path, required=True, help="full RefSeq NC_000021.9 FASTA")
    p.add_argument("--runtime", default="docker", choices=["docker", "podman", "apptainer", "singularity"])
    p.add_argument("--image", default=IMAGE, help="local image or absolute SIF")
    p.add_argument("--inputs", type=Path, default=LOCAL, help="archived inputs or a separately refreshed public input directory")
    o = p.parse_args()
    work, cache = o.work.resolve(), o.cache_dir.resolve()
    work.mkdir(mode=0o700, parents=True, exist_ok=True)
    fasta = cache / "homo_sapiens/84_GRCh38/test.fa"
    install(work, "reference:GRCh38", o.reference, f"{EUTILS}?db=nuccore&id=NC_000021.9&rettype=fasta&retmode=text", "NC_000021.9")
    cli(work, "data", "configure-vep", "--build", "GRCh38", "--cache-dir", cache, "--release", "84",
        "--fasta", fasta, "--runtime", o.runtime, "--image", o.image)
    releases = local_inputs(work, o.inputs.resolve())
    (work / "releases.json").write_text(json.dumps(releases, indent=2) + "\n")


if __name__ == "__main__":
    main()
