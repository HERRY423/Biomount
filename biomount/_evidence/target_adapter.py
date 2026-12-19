"""Cross-check one declared human target, disease, tissue and model panel in local exports."""

import csv
import gzip
import re
from statistics import median

from . import predicate_core, study_tables
from .belnap import combine


def _open(path):
    return (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf-8-sig", newline="")


def _overall(path, gene, disease):
    if path.suffix == ".parquet":
        try:
            import pyarrow.compute as pc
            import pyarrow.parquet as pq
        except ImportError as exc:
            raise ValueError("install the columnar extra for Open Targets Parquet") from exc
        with pq.ParquetFile(path) as f:
            fields = f.schema_arrow.names
            columns = ["diseaseId", "targetId", "evidenceCount"]
            columns += [k for k in ("aggregationType", "aggregationValue", "associationScore", "score") if k in fields]
            if (len(set(fields)) != len(fields) or not set(columns) <= set(fields)
                    or not {"associationScore", "score"}.intersection(fields)):
                raise ValueError("expected Open Targets direct overall associations")
            for batch in f.iter_batches(columns=columns):
                # Do not allocate Python objects for unrelated associations.
                # Keep scanning every batch to detect duplicate matches.
                keep = pc.and_(pc.equal(batch["targetId"], gene), pc.equal(batch["diseaseId"], disease))
                yield from batch.filter(keep).to_pylist()
    else:
        with _open(path) as lines:
            for line in lines:
                doc = predicate_core._decode(line)
                yield from doc if isinstance(doc, list) else [doc]


def association(path, gene, disease):
    found = []
    for row in _overall(path, gene, disease):
        if row["targetId"] != gene or row["diseaseId"] != disease:
            continue
        if row.get("aggregationType", "overall") != "overall" or row.get("aggregationValue") not in (None, "None"):
            continue
        score = row.get("associationScore", row.get("score"))
        if (not predicate_core.is_number(score) or not 0 <= score <= 1
                or "score" in row and (not predicate_core.is_number(row["score"]) or row["score"] != score)
                or type(row["evidenceCount"]) is not int or row["evidenceCount"] <= 0):
            raise ValueError("invalid Open Targets metrics")
        if found:
            raise ValueError("need one matched Open Targets gene and disease")
        found.append(dict(score=score, evidence_count=row["evidenceCount"]))
    if len(found) != 1:
        raise ValueError("need one matched Open Targets gene and disease")
    return found[0]


def _uniprot_flat(path, accession):
    with _open(path) as stream:
        for line in stream:
            if not line.startswith("ID   "):
                raise ValueError("missing UniProtKB entry header")
            ac = next(stream, "").split()
            if len(ac) < 2 or ac[0] != "AC":
                raise ValueError("missing UniProtKB accession")
            active = ac[1].rstrip(";") == accession
            target, entrez, taxon = set(), set(), set()
            symbol, pe = None, None
            for part in stream:
                if part.strip() == "//":
                    if active:
                        yield symbol, target, entrez, taxon, pe
                    break
                if not active:
                    continue
                if part.startswith("GN   Name="):
                    if symbol is not None:
                        raise ValueError("ambiguous UniProt gene identity")
                    symbol = part[10:].split(";")[0].split(" ")[0]
                if part.startswith("OX   "):
                    taxon.update(re.findall(r"NCBI_TaxID=([0-9]+)", part))
                if part.startswith("PE   "):
                    pe = int(part[5:].partition(":")[0])
                if part.startswith("DR   Ensembl;"):
                    target.update(re.findall(r"\bENSG[0-9]{11}\b", part))
                if part.startswith("DR   GeneID;"):
                    entrez.add(part.split(";")[1].strip())
            else:
                raise ValueError("truncated UniProtKB record")


def uniprot(path, accession, gene):
    if path.name.removesuffix(".gz").endswith(".json"):
        doc = predicate_core._decode(study_tables.read(path))
        if doc["primaryAccession"] != accession:
            raise ValueError("wrong UniProt accession")
        if not isinstance(doc["genes"], list) or len(doc["genes"]) != 1:
            raise ValueError("ambiguous UniProt gene identity")
        symbol = doc["genes"][0]["geneName"]["value"]
        refs = doc["uniProtKBCrossReferences"]
        target = {k["value"].partition(".")[0] for r in refs if r["database"] == "Ensembl"
                  for k in r.get("properties", ()) if k["key"] == "GeneId"}
        entrez = {str(r["id"]) for r in refs if r["database"] == "GeneID"}
        taxon = {str(doc["organism"]["taxonId"])}
        pe = int(doc["proteinExistence"].partition(":")[0])
    else:
        records = list(_uniprot_flat(path, accession))
        if len(records) != 1:
            raise ValueError("expected one matched UniProtKB entry")
        symbol, target, entrez, taxon, pe = records[0]
    if (target != {gene} or taxon != {"9606"} or len(entrez) != 1 or not symbol or pe not in range(1, 6)
            or not re.fullmatch("[1-9][0-9]*", next(iter(entrez)))):
        raise ValueError("cannot bind one human Ensembl gene, Entrez ID and protein")
    return dict(symbol=symbol, entrez=next(iter(entrez)), existence=pe, accession=accession)


def expression(path, gene, symbol, tissue):
    with _open(path) as stream:
        if next(stream, "").strip() != "#1.2":
            raise ValueError("expected GTEx gene median TPM GCT 1.2")
        n, m = map(int, next(stream, "").strip().split())
        reader = csv.reader(stream, delimiter="\t", strict=True)
        header = next(reader, [])
        if (header[:2] not in (["Name", "Description"], ["gene_id", "Description"]) or tissue not in header[2:]
                or len(header) != len(set(header)) or len(header) != m + 2):
            raise ValueError("invalid GTEx dimensions, headers or tissue")
        values, seen = [], 0
        for row in reader:
            if len(row) != len(header):
                raise ValueError("GTEx table width mismatch")
            seen += 1
            if row[0].partition(".")[0] == gene:
                if row[1] != symbol:
                    raise ValueError("GTEx gene symbol mismatch")
                values.append(predicate_core._cell(row[header.index(tissue)], True, "tpm"))
        if n != seen or len(values) != 1 or values[0] is None or values[0] < 0:
            raise ValueError("GTEx gene missing, repeated or invalid")
        return values[0]


def _patient_groups(path, observations):
    """Use the DepMap mapping only for sensitivity. Never return individual identifiers."""
    with _open(path) as stream:
        reader = csv.reader(stream, strict=True)
        header = next(reader, [])
        if len(set(header)) != len(header) or not {"ModelID", "PatientID"} <= set(header):
            raise ValueError("need unique ModelID and PatientID columns in the DepMap model table")
        model_idx, patient_idx = (header.index(k) for k in ("ModelID", "PatientID"))
        seen, groups, schemes = set(), {}, set()
        for row in reader:
            if len(row) != len(header):
                raise ValueError("invalid DepMap model table width")
            model, patient = row[model_idx], row[patient_idx]
            if not re.fullmatch("ACH-[0-9]+", model) or model in seen:
                raise ValueError("invalid or duplicate DepMap model")
            seen.add(model)
            if model in observations:
                # Public DepMap identifiers are opaque and case-sensitive.
                if not re.fullmatch(r"(?:PT-[a-zA-Z0-9]+|group-[1-9][0-9]*)", patient):
                    raise ValueError("missing or invalid DepMap PatientID")
                schemes.add(patient.partition("-")[0])
                if len(schemes) != 1:
                    raise ValueError("mixed DepMap patient identifiers and local groups")
                bucket = groups.setdefault(patient, [])
                if observations[model] is not None:
                    bucket.append(observations[model])
    if not observations.keys() <= seen:
        raise ValueError("Chronos model missing from DepMap model table")
    # Weight each group once, after computing its within-group median over measured models.
    measured = [v for v in groups.values() if v]
    return dict(observed_groups=len(measured), missing_groups=len(groups) - len(measured),
                multiple_observed_models=sum(len(v) > 1 for v in measured),
                median_gene_effect=median(median(v) for v in measured))


def chronos(path, symbol, entrez, *, models=None):
    with _open(path) as stream:
        reader = csv.reader(stream, strict=True)
        header = next(reader, [])
        choices = [i for i, name in enumerate(header) if name in (entrez, f"{symbol} ({entrez})")]
        if (not header or header[0] not in ("", "ModelID", "DepMap_ID") or len(set(header)) != len(header)
                or len(choices) != 1 or any(v.endswith(f" ({entrez})") and i != choices[0]
                                            for i, v in enumerate(header))):
            raise ValueError("need a single matching Chronos gene column")
        observations = {}
        for row in reader:
            if (len(row) != len(header) or not re.fullmatch("ACH-[0-9]+", row[0]) or row[0] in observations):
                raise ValueError("invalid or duplicate Chronos model")
            observations[row[0]] = predicate_core._cell(row[choices[0]], True, "gene_effect")
    values = [v for v in observations.values() if v is not None]
    if not values:
        raise ValueError("no Chronos observations")
    result = dict(models=len(values), missing=len(observations) - len(values), median_gene_effect=median(values))
    if models is not None:
        result["patient_weighted"] = _patient_groups(models, observations)
    return result


def run(path, sources, settings):
    gene, disease = settings["gene"], settings["disease"]
    if not re.fullmatch("ENSG[0-9]{11}", gene) or not disease or not settings["tissue"] or not settings["protein"]:
        raise ValueError("specify gene, disease, tissue and protein")
    p = uniprot(sources["uniprot"], settings["protein"], gene)
    ot = association(path, gene, disease)
    tpm = expression(sources["gtex"], gene, p["symbol"], settings["tissue"])
    dep = chronos(sources["chronos"], p["symbol"], p["entrez"], models=sources.get("models"))
    checks = dict(association=ot["score"] >= settings["min_score"] and ot["evidence_count"] >= settings["min_evidence"],
                  expression=tpm >= settings["min_tpm"], protein=p["existence"] <= settings["max_existence"],
                  dependency=dep["median_gene_effect"] <= settings["max_effect"]
                  if dep["models"] >= settings["min_models"] else None)
    if "models" in sources:
        grouped = dep["patient_weighted"]
        below = grouped["median_gene_effect"] <= settings["max_effect"]
        grouped["same_side_of_cutoff"] = below == checks["dependency"] if checks["dependency"] is not None else None
    return dict(status=combine("all", checks.values()).name, checks=checks, uniprot=p, opentargets=ot,
                chronos=dep, gtex=dict(tissue=settings["tissue"], median_tpm=tpm))
