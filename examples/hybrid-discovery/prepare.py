"""Install the public APP example in its own data directory, using local inputs only."""

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import re
import subprocess
import sys
from pathlib import Path
from xml.etree import ElementTree

HERE = Path(__file__).resolve().parent
LOCAL = HERE / "local"
IMAGE = "ensemblorg/ensembl-vep@sha256:ff3c7e20d68e7e499c0bd79d398c7c121465db65f311ee87df425b2b600b853e"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
EUTILS_FASTA = f"{EUTILS}?db=nuccore&id=NC_000021.9&rettype=fasta&retmode=text"
ASSEMBLY_FASTA = ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/"
                  "GCF_000001405.40_GRCh38.p14_assembly_structure/Primary_Assembly/assembled_chromosomes/FASTA/chr21.fna.gz")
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


def clinvar_record(raw, *, current):
    outer = ElementTree.fromstring(raw)
    archive, = outer.findall("VariationArchive")
    if (archive.get("VariationID") != "18088" or archive.get("Accession") != "VCV000018088"
            or not archive.get("Version", "").isdigit()):
        raise ValueError("expected versioned ClinVar VCV000018088")
    if current and (archive.findtext("RecordStatus") != "current" or int(archive.get("Version")) < 62):
        raise ValueError("current ClinVar input is historical or predates the fixed baseline")
    allele, = archive.findall("ClassifiedRecord/SimpleAllele")
    if allele.get("AlleleID") != "33127":
        raise ValueError("expected ClinVar AlleleID 33127")
    loc, = [s for s in allele.findall("Location/SequenceLocation") if s.get("Assembly") == "GRCh38" and s.get("positionVCF")]
    allele_fields = [loc.get(k) for k in ("Chr", "positionVCF", "referenceAlleleVCF", "alternateAlleleVCF")]
    if loc.get("Accession") != "NC_000021.9" or allele_fields != ["21", "25891784", "C", "T"]:
        raise ValueError("ClinVar allele differs from the APP case")
    germline, = archive.findall("ClassifiedRecord/Classifications/GermlineClassification")
    if not all((germline.findtext(k) or "").strip() for k in ("Description", "ReviewStatus")):
        raise ValueError("missing ClinVar classification or review status")
    if not re.fullmatch(r"[0-9]{1,12}", germline.get("NumberOfSubmitters", "")):
        raise ValueError("missing or invalid ClinVar submitter count")
    gene, = allele.findall("GeneList/Gene")
    if (gene.get("Symbol"), gene.get("GeneID"), gene.get("HGNC_ID")) != ("APP", "351", "HGNC:620"):
        raise ValueError("unexpected ClinVar gene for APP")
    tag = archive.get("Accession") + "." + archive.get("Version")
    return tag, [archive.get("VariationID"), allele.get("AlleleID"), "GRCh38", *allele_fields,
                 germline.findtext("Description"), germline.findtext("ReviewStatus"),
                 germline.get("NumberOfSubmitters"), germline.get("DateLastEvaluated"), gene.get("Symbol")]


def clinvar(work, raw, *, current):
    tag, row = clinvar_record(raw, current=current)
    path = work / (tag + ".tsv")
    table(path, "VariationID AlleleID Assembly Chromosome PositionVCF ReferenceAlleleVCF AlternateAlleleVCF "
          "ClinicalSignificance ReviewStatus NumberSubmitters LastEvaluated GeneSymbol", [row])
    return install(work, "clinvar-variants", path, f"{EUTILS}?db=clinvar&rettype=vcv&id={tag}", tag)


def mane_rows(raw):
    gene = json.loads(raw)
    if (gene.get("id"), gene.get("assembly_name"), gene.get("display_name")) != ("ENSG00000142192", "GRCh38", "APP"):
        raise ValueError("unexpected Ensembl gene or assembly")
    rows = []
    for t in gene["Transcript"]:
        for m in t.get("MANE", []):
            if (not re.fullmatch("ENST[0-9]{11}", t["id"]) or type(t["version"]) is not int or t["version"] <= 0
                    or t.get("Parent") != gene["id"] or m.get("Parent") != gene["id"]
                    or (m.get("id"), m.get("version"), m.get("assembly_name")) != (t["id"], t["version"], "GRCh38")
                    or not re.fullmatch(r"N[MR]_[0-9]+\.[1-9][0-9]*", m["refseq_match"])
                    or m["type"] not in ("MANE_Select", "MANE_Plus_Clinical")):
                raise ValueError("inconsistent Ensembl MANE mapping for APP")
            rows.append(("APP", "HGNC:620", f"{t['id']}.{t['version']}", m["refseq_match"], m["type"]))
    if sum(row[-1] == "MANE_Select" for row in rows) != 1 or len(set(rows)) != len(rows):
        raise ValueError("expected a unique Ensembl MANE Select for APP")
    return rows


def gnomad_exome(raw):
    gnomad = json.loads(raw)
    record = (gnomad.get("data") or {}).get("variant")
    if gnomad.get("errors") or not record or record["variant_id"] != "21-25891784-C-T" or not record.get("exome"):
        raise ValueError("missing gnomAD exome observation for this public case")
    pop = record["exome"]
    ac, an, af = (pop.get(k) for k in ("ac", "an", "af"))
    if (type(ac) is not int or type(an) is not int or type(af) not in (int, float)
            or not 0 <= ac <= an <= 2**31 - 1 or not an or not 0 <= af <= 1
            or not math.isclose(af, ac / an, rel_tol=1e-6)):
        raise ValueError("missing or inconsistent gnomAD counts")
    return pop


def local_inputs(work, inputs):
    old_tag = clinvar(work, gzip.decompress((LOCAL / "clinvar-2.xml.gz").read_bytes()), current=False)
    latest_file = inputs / ("clinvar-current.xml.gz" if inputs != LOCAL else "clinvar-62.xml.gz")
    latest = clinvar(work, gzip.decompress(latest_file.read_bytes()), current=True)
    install(work, "hgnc", LOCAL / "hgnc.tsv", HGNC, "APP-09de19b2")
    rows = mane_rows(gzip.decompress((inputs / "ensembl-app.json.gz").read_bytes()))
    mane = work / "mane.tsv"
    table(mane, "symbol HGNC_ID Ensembl_nuc RefSeq_nuc MANE_status", rows)
    install(work, "mane", mane, "https://rest.ensembl.org/lookup/id/ENSG00000142192", "APP-" + digest(mane)[:16])
    pubmed = inputs / "pubmed.xml"
    install(work, "pubmed-records", pubmed, f"{EUTILS}?db=pubmed&id=1671712&retmode=xml", "PMID1671712-" + digest(pubmed)[:16])
    pop = gnomad_exome((inputs / "gnomad.json").read_bytes())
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
    p.add_argument("--reference-url", default=EUTILS_FASTA, choices=[EUTILS_FASTA, ASSEMBLY_FASTA],
                   help="provenance of the local reference file")
    p.add_argument("--runtime", default="docker", choices=["docker", "podman", "apptainer", "singularity"])
    p.add_argument("--image", default=IMAGE, help="local image or absolute SIF")
    p.add_argument("--inputs", type=Path, default=LOCAL, help="archived inputs or a separately refreshed public input directory")
    o = p.parse_args()
    work, cache = o.work.resolve(), o.cache_dir.resolve()
    work.mkdir(mode=0o700, parents=True, exist_ok=True)
    fasta = cache / "homo_sapiens/84_GRCh38/test.fa"
    install(work, "reference:GRCh38", o.reference, o.reference_url, "NC_000021.9")
    cli(work, "data", "configure-vep", "--build", "GRCh38", "--cache-dir", cache, "--release", "84",
        "--fasta", fasta, "--runtime", o.runtime, "--image", o.image)
    releases = local_inputs(work, o.inputs.resolve())
    (work / "releases.json").write_text(json.dumps(releases, indent=2) + "\n")


if __name__ == "__main__":
    main()
