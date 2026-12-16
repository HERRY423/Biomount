"""UniProt proteins, structures, pathways and compound lookup."""

from __future__ import annotations

import json
import re

from . import local_knowledge, tools
from .assemblies import ToolInputError
from .fetch import LocalMiss, NotFound, Request, UpstreamError, path_quote, q
from .tools import Text, int_arg, need, table, to_tsv


def _local_protein(value):
    ds = tools.selected("uniprot-human")
    if ds:
        count, rows = ds.lookup(value, 2)
        if count == 1:
            if not tools.UNIPROT_ACC.fullmatch(rows[0]["accession"]):
                raise ValueError("invalid accession in the selected UniProt dataset")
            return rows[0]
        if count > 1:
            raise ToolInputError("multiple reviewed entries for this gene; supply a UniProt accession")
    return None


def resolve_uniprot(value: str) -> str:
    """UniProt accession for an accession or a human gene symbol (reviewed entry)."""
    v = value.strip()
    if tools.UNIPROT_ACC.fullmatch(v.upper()):
        return v.upper()
    protein = _local_protein(v)
    if protein:
        return protein["accession"]
    if tools.selected("hgnc"):
        try:
            accessions = local_knowledge.lookup(v)["uniprot_swissprot"]
        except LocalMiss:
            accessions = []
        if len(accessions) == 1 and tools.UNIPROT_ACC.fullmatch(accessions[0]):
            return accessions[0]
    url = q(
        "https://rest.uniprot.org/uniprotkb/search",
        query=f"gene_exact:{v} AND organism_id:9606 AND reviewed:true",
        fields="accession",
        format="json",
        size=1,
    )
    hits = tools.fetch(Request(url, "UniProt REST", input_class=tools.gene_class(v), ttl=30 * 86400)).get("results", [])
    if not hits:
        raise NotFound(f"no reviewed human UniProt entry for gene {v!r}")
    accession = hits[0].get("primaryAccession")
    if not isinstance(accession, str) or not tools.UNIPROT_ACC.fullmatch(accession):
        raise UpstreamError("UniProt returned an invalid accession")
    return accession


def _texts(comment) -> list[str]:
    return [t.get("value", "") for t in comment.get("texts", []) if t.get("value")]


def protein_lookup(args):
    value = need(args, "protein", "accession", "gene")
    protein = _local_protein(value)
    if protein:
        summary = {k: v for k, v in protein.items() if k != "sequence"}
        missing = ("mass_da", "annotation_score", "function", "subcellular_location", "diseases",
                   "domains_regions", "keywords", "pdb_count", "pdb_ids", "alphafold")
        return {**summary, **dict.fromkeys(missing), "url": f"https://www.uniprot.org/uniprotkb/{protein['accession']}/entry",
                "components": {"extended_annotation": {"status": "not_local"}}}
    acc = tools.resolve_uniprot(value)
    base = f"https://rest.uniprot.org/uniprotkb/{path_quote(acc)}"
    core, extra, feats = tools.fetch_many(
        [
            Request(
                q(base, format="json", fields="accession,id,protein_name,gene_names,organism_name,length,mass,cc_function,annotation_score"),
                "UniProt REST", input_class="S0",
            ),
            Request(
                q(base, format="json", fields="accession,cc_subcellular_location,cc_disease,keyword,xref_pdb,xref_alphafolddb"),
                "UniProt REST", input_class="S0",
            ),
            Request(q(base, format="json", fields="accession,ft_domain,ft_region,ft_dna_bind,ft_zn_fing,ft_motif"), "UniProt REST", input_class="S0"),
        ]
    )
    desc = core.get("proteinDescription", {})
    rec = (desc.get("recommendedName") or {}).get("fullName", {}).get("value")
    if not rec and desc.get("submissionNames"):
        rec = desc["submissionNames"][0]["fullName"]["value"]
    function, locations, diseases = [], [], []
    for c in core.get("comments", []) + extra.get("comments", []):
        kind = c.get("commentType")
        if kind == "FUNCTION":
            function += _texts(c)
        elif kind == "SUBCELLULAR LOCATION":
            for loc in c.get("subcellularLocations", []):
                v = loc.get("location", {}).get("value")
                if v and v not in locations:
                    locations.append(v)
        elif kind == "DISEASE" and c.get("disease"):
            d = c["disease"]
            diseases.append(
                {"name": d.get("diseaseId"), "acronym": d.get("acronym"),
                 "omim": (d.get("diseaseCrossReference") or {}).get("id")}
            )
    xrefs = extra.get("uniProtKBCrossReferences", [])
    pdb = [x["id"] for x in xrefs if x.get("database") == "PDB"]
    afdb = [x["id"] for x in xrefs if x.get("database") == "AlphaFoldDB"]
    regions = [
        {
            "type": f.get("type"),
            "description": f.get("description"),
            "start": f.get("location", {}).get("start", {}).get("value"),
            "end": f.get("location", {}).get("end", {}).get("value"),
        }
        for f in feats.get("features", [])
    ]
    genes = core.get("genes") or [{}]
    return {
        "accession": core.get("primaryAccession", acc),
        "entry_name": core.get("uniProtkbId"),
        "protein_name": rec,
        "gene": (genes[0].get("geneName") or {}).get("value"),
        "organism": (core.get("organism") or {}).get("scientificName"),
        "length": (core.get("sequence") or {}).get("length"),
        "mass_da": (core.get("sequence") or {}).get("molWeight"),
        "annotation_score": core.get("annotationScore"),
        "function": " ".join(function) or None,
        "subcellular_location": locations,
        "diseases": diseases,
        "domains_regions": regions,
        "keywords": [k.get("name") for k in extra.get("keywords", [])],
        "pdb_count": len(pdb),
        "pdb_ids": pdb[:50],
        "alphafold": [f"https://alphafold.ebi.ac.uk/entry/{a}" for a in afdb],
        "url": f"https://www.uniprot.org/uniprotkb/{acc}/entry",
    }


def protein_sequence(args):
    value = need(args, "protein", "accession", "gene").upper()
    protein = _local_protein(value)
    if protein:
        seq = protein["sequence"]
        header = f">sp|{protein['accession']}|{protein['entry_name']} {protein['protein_name']}"
        return Text(header + "\n" + "".join(seq[i:i+60] + "\n" for i in range(0, len(seq), 60)), "text/x-fasta")
    if local_knowledge.prefer_snapshot():
        if not tools.UNIPROT_ACC.fullmatch(value):
            gene = local_knowledge.frozen_record("gene", value)
            accessions = (gene or {}).get("gene", {}).get("uniprot_swissprot", [])
            if len(accessions) == 1:
                value = accessions[0]
        frozen = local_knowledge.frozen_record("protein", value)
        if frozen is not None:
            return Text(frozen, "text/x-fasta")
    if tools.CONFIG.restricted:
        raise LocalMiss("Install uniprot-human or select a snapshot containing this protein sequence.")
    acc = tools.resolve_uniprot(need(args, "protein", "accession", "gene"))
    text = tools.fetch(
        Request(
            f"https://rest.uniprot.org/uniprotkb/{path_quote(acc)}.fasta",
            "UniProt REST", input_class="S0",
            headers={"Accept": "text/plain"},
            parse="text",
        )
    )
    return Text(text if text.endswith("\n") else text + "\n", "text/x-fasta")


def structure_search(args):
    acc = tools.resolve_uniprot(need(args, "protein", "accession", "gene"))
    n = int_arg(args, "max", 10, 1, 50)
    search = {
        "query": {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
            "operator": "exact_match", "value": acc}},
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": n},
                            "results_content_type": ["experimental"],
                            "sort": [{"sort_by": "rcsb_entry_info.resolution_combined", "direction": "asc"}]},
    }
    hits, af = tools.fetch_many([
        Request("https://search.rcsb.org/rcsbsearch/v2/query", "RCSB PDB Search", input_class="S0", body=json.dumps(search).encode()),
        Request(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}", "AlphaFold DB", input_class="S0"),
    ])
    ids = [h["identifier"] for h in (hits or {}).get("result_set", [])]
    rows = []
    if ids:
        if not all(isinstance(i, str) and re.fullmatch(r"(?:[0-9][A-Za-z0-9]{3}|pdb_[A-Za-z0-9]{8})", i) for i in ids):
            raise UpstreamError("RCSB returned an invalid entry identifier")
        gq = ("{ entries(entry_ids: %s) { rcsb_id struct { title } exptl { method } "
              "rcsb_entry_info { resolution_combined } rcsb_accession_info { initial_release_date } } }") % json.dumps(ids)
        det = tools.fetch(Request("https://data.rcsb.org/graphql", "RCSB PDB Data", input_class="S0", body=json.dumps({"query": gq}).encode()))
        by_id = {e["rcsb_id"]: e for e in (det.get("data") or {}).get("entries") or []}
        for i in ids:
            e = by_id.get(i, {})
            res = (e.get("rcsb_entry_info") or {}).get("resolution_combined")
            rows.append({
                "pdb_id": i,
                "title": (e.get("struct") or {}).get("title"),
                "method": ";".join(x.get("method", "") for x in e.get("exptl") or []),
                "resolution_A": res[0] if res else None,
                "released": ((e.get("rcsb_accession_info") or {}).get("initial_release_date") or "")[:10] or None,
                "mmcif_url": f"https://files.rcsb.org/download/{i}.cif",
            })
    model = None
    if isinstance(af, list) and af:
        a = af[0]
        model = {"model_id": a.get("modelEntityId") or a.get("entryId"),
                 "mean_plddt": a.get("globalMetricValue"),
                 "version": a.get("latestVersion"),
                 "pdb_url": a.get("pdbUrl"), "cif_url": a.get("cifUrl"), "pae_url": a.get("paeDocUrl")}
    if (args.get("format") or "json") == "tsv":
        return to_tsv(rows, ["pdb_id", "method", "resolution_A", "released", "title", "mmcif_url"])
    return {"accession": acc, "pdb_total": (hits or {}).get("total_count", 0), "pdb": rows, "alphafold": model}


def pathways(args):
    acc = tools.resolve_uniprot(need(args, "protein", "accession", "gene"))
    ds = tools.selected("reactome")
    if ds:
        _, rows = ds.lookup(acc, -1)
        rows.sort(key=lambda row: (row["name"], row["st_id"]))
        return table(rows, args.get("format"), ["st_id", "name", "in_disease", "inferred", "url"], accession=acc)
    data = tools.try_fetch(Request(
        f"https://reactome.org/ContentService/data/mapping/UniProt/{acc}/pathways?species=9606", "Reactome", input_class="S0"), [])
    rows = sorted(
        ({"st_id": p.get("stId"), "name": p.get("displayName"), "in_disease": p.get("isInDisease"),
          "inferred": p.get("isInferred"), "url": f"https://reactome.org/content/detail/{p.get('stId')}"}
         for p in data),
        key=lambda r: r["name"] or "",
    )
    return table(rows, args.get("format"), ["st_id", "name", "in_disease", "inferred", "url"], accession=acc)


def compound_lookup(args):
    base = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"
    input_class = "S3"
    if args.get("cid"):
        cid = str(args["cid"]).strip()
        if not re.fullmatch(r"[1-9][0-9]{0,11}", cid):
            raise ToolInputError("--cid must be a positive integer of at most 12 digits")
        input_class = "S0"
        url = f"{base}/cid/{cid}/property/{tools.PUBCHEM_PROPS}/JSON"
        body = None
    elif args.get("inchikey"):
        if re.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]", str(args["inchikey"]).strip()):
            input_class = "S0"
        url = f"{base}/inchikey/{path_quote(str(args['inchikey']).strip())}/property/{tools.PUBCHEM_PROPS}/JSON"
        body = None
    elif args.get("smiles"):
        url = f"{base}/smiles/property/{tools.PUBCHEM_PROPS}/JSON"
        body = None
        url = q(url, smiles=str(args["smiles"]).strip())
    elif args.get("name"):
        url = f"{base}/name/{path_quote(str(args['name']).strip())}/property/{tools.PUBCHEM_PROPS}/JSON"
        body = None
    else:
        raise ToolInputError("give one of --name, --cid, --inchikey or --smiles")
    props = tools.fetch(Request(url, "PubChem PUG REST", input_class=input_class, body=body)).get("PropertyTable", {}).get("Properties", [])
    if not props:
        raise NotFound("PubChem: no compound found")
    p = props[0]
    return {
        "cid": p.get("CID"),
        "iupac_name": p.get("IUPACName"),
        "formula": p.get("MolecularFormula"),
        "molecular_weight": float(p["MolecularWeight"]) if p.get("MolecularWeight") else None,
        "smiles": p.get("SMILES"),
        "connectivity_smiles": p.get("ConnectivitySMILES"),
        "inchikey": p.get("InChIKey"),
        "xlogp": p.get("XLogP"),
        "tpsa": p.get("TPSA"),
        "hbond_donors": p.get("HBondDonorCount"),
        "hbond_acceptors": p.get("HBondAcceptorCount"),
        "rotatable_bonds": p.get("RotatableBondCount"),
        "other_matches": [x.get("CID") for x in props[1:10]],
        "url": f"https://pubchem.ncbi.nlm.nih.gov/compound/{p.get('CID')}",
    }
