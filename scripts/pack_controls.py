"""Rebuild the offline controls from pinned exports, a prediction job and the upstream test registry."""

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "biomount/data/pack-controls"
UPSTREAM = ROOT / "tests/upstream"
ORIGINALS = {
    "association.parquet": (
        "e70b056a1ebddb798aba31660d2497dc4d6d1473efc93dc74f2549eea2c1bd59",
        "https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/25.12/output/association_overall_direct/"
        "part-00000-aaa1c63d-a07c-4486-af49-f58da5ca71d5-c000.snappy.parquet"),
    "gtex.gct.gz": (
        "ee7201ff2f280b0de5657d4b08e9a240362d9757efed7f7bd5dba35a5f8617b8",
        "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/"
        "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz"),
    "uniprot.dat.gz": (
        "01a6dff2d9cd50910e30e8f6389f236880a1ef3bf4fb3459c667c3e25a9c4cda",
        "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/"
        "taxonomic_divisions/uniprot_sprot_human.dat.gz"),
    "CRISPRGeneEffect.csv": (
        "3d8f3ec6dbf2db7ff834b79b508622ec0b226f3518003fe96ecf5a4fcf167e3b",
        "https://ndownloader.figshare.com/files/51064667"),
    "Model.csv": (
        "b7a0c1385e6cef30132b56aff61f1261d11e3f490490b355c430d32ee0dbdcfa",
        "https://ndownloader.figshare.com/files/51065297"),
}


def verify(path, pin):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for raw in iter(lambda: stream.read(1 << 20), b""):
            h.update(raw)
    if pin != h.hexdigest():
        raise ValueError("wrong export digest for " + path.name)


def depmap(folder):
    """Preserve the NRAS column and all model rows. Replace patient labels with local groups."""
    with (folder / "Model.csv").open(encoding="utf-8-sig", newline="") as f:
        records = list(csv.DictReader(f, strict=True))
    patients = {r["ModelID"]: r["PatientID"] for r in records}
    if len(patients) != len(records) or not all(re.fullmatch(r"PT-[a-zA-Z0-9]+", v) for v in patients.values()):
        raise ValueError("incomplete DepMap model table")
    effects, mapping = ["ModelID,NRAS (4893)\n"], ["ModelID,PatientID\n"]
    groups = {}
    with (folder / "CRISPRGeneEffect.csv").open(encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f, strict=True)
        header = next(reader)
        if len(header) != 17917 or len(set(header)) != len(header) or header[0] != "":
            raise ValueError("different DepMap matrix")
        pos = header.index("NRAS (4893)")
        for row in reader:
            if len(row) != len(header) or row[0] not in patients:
                raise ValueError("invalid model identity in DepMap matrix")
            patient = patients.pop(row[0])
            number = groups.setdefault(patient, len(groups) + 1)
            effects.append(f"{row[0]},{row[pos]}\n")
            mapping.append(f"{row[0]},group-{number}\n")
    if len(effects) != 1179 or len(groups) != 1129:
        raise ValueError("incomplete DepMap projection")
    yield "CRISPRGeneEffect-NRAS.csv", "CRISPRGeneEffect.csv", "".join(effects).encode()
    yield "model-groups.csv", "Model.csv", "".join(mapping).encode()


def targets(folder):
    import pyarrow.parquet as pq
    for name, (pin, _) in ORIGINALS.items():
        verify(folder / name, pin)
    row, = pq.read_table(folder / "association.parquet", filters=[
        ("targetId", "=", "ENSG00000213281"), ("diseaseId", "=", "EFO_0000222")]).to_pylist()
    yield "association.jsonl", "association.parquet", (json.dumps(row, sort_keys=True) + "\n").encode()
    with gzip.open(folder / "gtex.gct.gz", "rb") as stream:
        version, dims, header = next(stream), next(stream), next(stream)
        line, = (r for r in stream if r.startswith(b"ENSG00000213281."))
    yield "expression.gct", "gtex.gct.gz", version + b"1\t" + dims.split()[1] + b"\n" + header + line
    selected = []
    with gzip.open(folder / "uniprot.dat.gz", "rb") as stream:
        active = False
        for line in stream:
            if line.startswith(b"ID   "):
                first = line
            if line.startswith(b"AC   P01111;"):
                active = True
                selected.extend([first, line])
            if active and line.startswith((b"GN   Name=", b"OX   ", b"DR   Ensembl;", b"DR   GeneID;", b"PE   ", b"//")):
                selected.append(line)
                if line.startswith(b"//"):
                    active = False
    if selected.count(b"//\n") != 1:
        raise ValueError("expected one UniProt entry")
    yield "protein.dat", "uniprot.dat.gz", b"".join(selected)
    yield from depmap(folder)


def protein_identity(folder, raw, sources):
    """Audit the WT job separately from the PDB reference. Ship only component fingerprints."""
    summary = "fold_ssipe_1wqj_summary_confidences_3.json"
    key = hashlib.sha256(raw[summary]).hexdigest()
    filename = "fold_ssipe_1wqj_job_request.json"
    pin = "def706fe9672ca76f5fb856e89cefe03a30f2fee57c0f3b4d711d4f6ec1e3f88"
    data = (folder / filename).read_bytes()
    if hashlib.sha256(data).hexdigest() != pin:
        raise ValueError("different 1WQJ prediction job")
    job, = json.loads(data)
    inventory = ["component_id\tsummary_sha256\tjob_sha256\tcomponent\n"]
    for i, entry in enumerate(job["sequences"], 1):
        chain = entry["proteinChain"]
        if set(chain) != {"sequence", "count"} or chain["count"] != 1:
            raise ValueError("unexpected WT chain")
        seq = chain["sequence"].encode("ascii")
        inventory.append(f"{i}\t{key}\t{pin}\tprotein:{len(seq)}:{hashlib.sha256(seq).hexdigest()}\n")
    raw["1wqj-model.tsv"] = "".join(inventory).encode()
    sources["1wqj-model.tsv"] = dict(
        parent=filename, parent_sha256=pin, license=sources[summary]["license"],
        url=sources[summary]["url"].replace(summary, filename))

    # RCSB 1WQJ, polymer entities 1 and 2, canonical one-letter sequence digests.
    # The crystal record identifies a reference pair. It does not certify assay material.
    references = []
    for i, expected in enumerate(("bfa257c3a8f9aa7c5b8586706efa6852165429cdeace90967e2c0883a4b60831",
                                  "932a9a2ed2adb912817402aa49cb2d1d59ddc4a9fa579f7e0b9ddd2ac3f08099"), 1):
        entity = json.loads((folder / f"1wqj-{i}.json").read_bytes())
        canonical = entity["entity_poly"]["pdbx_seq_one_letter_code_can"].encode("ascii")
        if entity["rcsb_id"] != f"1WQJ_{i}" or hashlib.sha256(canonical).hexdigest() != expected:
            raise ValueError("unexpected PDB polymer entity")
        references.append(f"protein:{len(canonical)}:{expected}")
    components = ",".join(references)
    citation = "10.1073/pnas.0605652103"
    raw["1wqj-reference.tsv"] = (
        "assay_id\tsummary_sha256\tjob_sha256\tendpoint\tunit\trelation\tkd\tidentity\tcomponents\treference\n"
        f"NBP4-3-82\t{key}\t{pin}\tKd\tnM\t=\t865\treference\t{components}\t{citation} Table 1\n").encode()
    sources["1wqj-reference.tsv"] = dict(
        url="https://doi.org/" + citation, reference="https://www.rcsb.org/structure/1WQJ",
        description="Table 1, IGF1 and NBP4(3-82), reported Kd 865 +/- 78 nM. Reference-only negative control. "
                    "RCSB canonical sequences for entities 1 and 2. The second chain differs from the model.")


def controls(folder):
    raw, sources = {}, {}
    for name, parent, data in targets(folder):
        raw[name] = data
        pin, url = ORIGINALS[parent]
        sources[name] = dict(parent=parent, parent_sha256=pin, url=url)
    with (UPSTREAM / "sources.tsv").open(encoding="utf-8", newline="") as f:
        registry = {r["file"]: r for r in csv.DictReader(f, delimiter="\t")}
    notice = "DepMap-24Q4-NOTICE"
    raw[notice] = (
        b"DepMap, Broad (2024). DepMap 24Q4 Public. Figshare+. Dataset.\n"
        b"https://doi.org/10.25452/figshare.plus.27993248.v1\n"
        b"CC BY 4.0 https://creativecommons.org/licenses/by/4.0/\n"
        b"Biomount retained ModelID and NRAS (4893) from CRISPRGeneEffect.csv, named the ID column,\n"
        b"and used Model.csv to number groups in first appearance order instead of original PatientID values.\n"
    )
    for name in ("CRISPRGeneEffect-NRAS.csv", "model-groups.csv"):
        sources[name]["license"] = notice
    for name in ("gnomad-genomes.1.vcf", "fold_ssipe_1wqj_summary_confidences_3.json"):
        record = registry[name]
        verify(UPSTREAM / name, record["sha256"])
        raw[name] = (UPSTREAM / name).read_bytes()
        license_name = record["license"]
        raw[license_name] = (UPSTREAM / license_name).read_bytes()
        sources[name] = dict(url=record["source"], license=license_name)
    protein_identity(folder, raw, sources)
    raw["citations.bib"] = (b"@article{first, doi={10.1002/jcp.22146}}\n"
                            b"@article{second, doi={10.1055/a-2664-7887}}\n")
    sources["citations.bib"] = dict(description="Two original-work DOIs from Crossref Retraction Watch, IDs 10 and 66501.")
    for name, data in raw.items():
        sources.setdefault(name, {})["sha256"] = hashlib.sha256(data).hexdigest()
    raw["sources.json"] = (json.dumps(sources, indent=2, sort_keys=True) + "\n").encode()
    return raw


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("--out", type=Path, help="new directory, otherwise verify the bundled copies")
    args = p.parse_args()
    data = controls(args.inputs)
    if args.out:
        args.out.mkdir()
        for name, raw in data.items():
            (args.out / name).write_bytes(raw)
    elif ({path.name for path in DATA.iterdir()} != data.keys()
          or any((DATA / name).read_bytes() != raw for name, raw in data.items())):
        p.error("bundled evidence differs from pinned originals")
    print(hashlib.sha256(data["sources.json"]).hexdigest())


if __name__ == "__main__":
    main()
