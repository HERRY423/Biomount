"""Synthetic public-identifier panel. Values here are software controls, not biological observations."""

import json
from pathlib import Path
from unittest.mock import patch
from urllib.parse import parse_qs, urlsplit

from biomount import fetch
from biomount.config import CONFIG
from biomount.projects import Project
from biomount.snapshots import freeze

ROOT = Path(__file__).resolve().parents[1]


def fixture_project():
    spec = Project.load(ROOT / "examples" / "hematology.project.json").spec()
    return Project.parse({**spec, "name": "hematology-fixture", "variants": [*spec["variants"], "11-5227002-C-A"]})


def response(req):
    parsed = urlsplit(req.url)
    path, query = parsed.path, parse_qs(parsed.query)
    if parsed.hostname == "mygene.info":
        obj = {"hits": [{"symbol": "HBB", "name": "SIMULATED HBB", "ensembl": {"gene": "ENSG_FIXTURE"},
                         "uniprot": {"Swiss-Prot": "P68871"}}]}
    elif path == "/lookup/id/ENSG_FIXTURE":
        obj = {"seq_region_name": "11", "Transcript": [{"id": "ENST_FIXTURE_HBB", "version": 7, "is_canonical": 1}]}
    elif path == "/uniprotkb/search":
        obj = {"results": [{"primaryAccession": "P68871"}]}
    elif path == "/uniprotkb/P68871":
        obj = {"primaryAccession": "P68871", "sequence": {"length": 8},
               "proteinDescription": {"recommendedName": {"fullName": {"value": "Synthetic control"}}}}
    elif path == "/uniprotkb/P68871.fasta":
        return b">P68871 synthetic benchmark fragment\nGATPQKLY\n"
    elif req.source == "gnomAD GraphQL":
        obj = {"data": {"gene": {"symbol": "HBB", "gnomad_constraint": None}}}
    elif path.endswith("/esearch.fcgi"):
        obj = {"esearchresult": {"count": "0"}}
    elif path.endswith("/einfo.fcgi"):
        obj = {"einforesult": {"dbinfo": [{"lastupdate": "synthetic-1", "count": "1", "dbname": query["db"][0]}]}}
    elif path == "/info/data":
        obj = {"releases": ["synthetic-1"]}
    elif path.endswith("/database/version"):
        return b"synthetic-1\n"
    elif path == "/sequence/region/human":
        obj = [{"query": r, "seq": "T"} for r in json.loads(req.body)["regions"]]
    elif path == "/vep/homo_sapiens/region":
        obj = []
        for item in json.loads(req.body)["variants"]:
            chrom, pos, _, ref, alt, *_ = item.split()
            if (ref, alt) != ("T", "A"):
                raise AssertionError("invalid REF reached the VEP fixture")
            locus = {"seq_region_name": chrom, "start": int(pos), "end": int(pos), "strand": 1, "assembly_name": "GRCh38"}
            obj.append({**locus, "input": item, "allele_string": "T/A", "colocated_variants": [
                {**locus, "allele_string": "T/A", "id": "fixture_matched"},
                {**locus, "allele_string": "T/G", "id": "fixture_other_alt"}]})
    else:
        raise ValueError(f"unexpected fixture request: {parsed.hostname}{path}")
    return json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()


def build(store, database):
    cache = fetch.Cache(database)
    try:
        # Isolate fixture identities and requests from deployment environment overrides.
        with patch.object(fetch, "_cache", cache), patch.object(fetch, "_http", side_effect=response), \
                patch.multiple(CONFIG, ensembl_url="https://rest.ensembl.org", gnomad_dataset="gnomad_r4",
                               ncbi_api_key="", contact_email="", clinvar_index=None,
                               hgnc_tsv=None, reference_dir=None, l0_snapshot=None):
            return freeze(store, project=fixture_project(), data_origin="synthetic-fixture")
    finally:
        cache._db.close()
