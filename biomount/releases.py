"""Observable upstream release metadata."""

from .assemblies import gnomad_selection
from .config import CONFIG
from .fetch import Request, current, fetch, ncbi, parallel, redact_credentials
from .sources import ensembl_release, entrez_info
from .tools import ensembl as ensembl_host


def _releases(build=None) -> dict:
    if CONFIG.private:
        from .local_knowledge import catalog
        assembly, _ = gnomad_selection(build)
        versions = {"reference_assembly": assembly, "local_gene_catalog_sha256": catalog()[2]}
        current().data_versions.update(versions)
        return {**versions, "mode": "local", "upstream_releases": "unobserved"}

    def ensembl():
        d = fetch(Request(f"{ensembl_host(assembly)}/info/data", "Ensembl REST", ttl=86400,
                          headers={"Content-Type": "application/json"}))
        return {"ensembl_release": ensembl_release(d)}

    def einfo(db):
        def run():
            d = fetch(Request(ncbi("einfo.fcgi", db=db, retmode="json"), f"NCBI {db}", ttl=86400))
            info = entrez_info(d)
            return {f"{db}_last_update": info.get("lastupdate"), f"{db}_records": info.get("count")}
        return run

    def reactome():
        v = fetch(Request("https://reactome.org/ContentService/data/database/version", "Reactome",
                          ttl=86400, headers={"Accept": "text/plain"}, parse="text"))
        return {"reactome_version": v.strip()}

    assembly, dataset = gnomad_selection(build)
    out = {"gnomad_dataset": dataset, "reference_assembly": assembly,
           "gnomad_dataset_scope": "gnomad_variant selection only"}
    for part in parallel(ensembl, einfo("clinvar"), einfo("pubmed"), reactome):
        if isinstance(part, dict):
            out.update(part)
        elif isinstance(part, Exception):
            out.setdefault("errors", []).append(redact_credentials(str(part)))
    current().data_versions.update(reference_assembly=assembly, gnomad_variant_default_dataset=dataset)
    current().data_versions.update({k: v for k, v in out.items()
                                    if k.endswith(("_release", "_last_update", "_version"))})
    return out
