"""Public request parameters and usage notices for Biomount's upstream sources."""

import csv
import re
from importlib import resources
from urllib.parse import parse_qsl, urlencode, urlsplit

from .config import CONFIG

UNIPROT_ACC = re.compile(
    r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})(-[0-9]{1,4})?$"
)

NCBI_HOST = "eutils.ncbi.nlm.nih.gov"
PUBLIC_QUERY = {
    NCBI_HOST: {"db", "term", "retmode", "retmax", "sort", "id", "tool"},
    "mygene.info": {"q", "species", "fields", "size"},
    "rest.uniprot.org": {"query", "fields", "format", "size"},
    "reactome.org": {"species"},
    "pubchem.ncbi.nlm.nih.gov": {"smiles"},
}
ENSEMBL_QUERY = {"expand", "mane", "expand_5prime", "expand_3prime", "mask"}
PUBLIC_POST_FIELDS = {
    "Ensembl REST": {"regions"},
    "Ensembl VEP": {"ids", "hgvs_notations", "variants", "mane", "canonical", "hgvs", "variant_class",
                    "numbers", "af_gnomade", "af_gnomadg", "symbol"},
    "gnomAD GraphQL": {"query"},
    "RCSB PDB Data": {"query"},
    "RCSB PDB Search": {"query", "return_type", "request_options"},
}


def ensembl_release(data):
    releases = data.get("releases") if isinstance(data, dict) else None
    return releases[0] if isinstance(releases, list) and releases else None


def entrez_info(data):
    info = (data.get("einforesult") or {}).get("dbinfo") if isinstance(data, dict) else None
    if isinstance(info, list):
        info = info[0] if info else None
    return info if isinstance(info, dict) else {}


def allowed_query(url):
    host = urlsplit(url).hostname
    if host in {urlsplit(CONFIG.ensembl_url).hostname, urlsplit(CONFIG.ensembl_grch37_url).hostname}:
        return ENSEMBL_QUERY
    return PUBLIC_QUERY.get(host, ())


def public_url(url):
    parts = urlsplit(url)
    allowed = allowed_query(url)
    pairs = parse_qsl(parts.query, keep_blank_values=True)
    # Omit transport-only fields entirely. Cache identity is computed separately.
    if not parts.fragment and "@" not in parts.netloc and all(k in allowed for k, _ in pairs):
        return url
    return parts._replace(netloc=parts.netloc.rsplit("@", 1)[-1], fragment="",
                          query=urlencode([(k, v) for k, v in pairs if k in allowed])).geturl()


def usage_notices(source_names):
    with (resources.files("biomount") / "source-notices.tsv").open(encoding="utf-8") as stream:
        catalog = list(csv.DictReader(stream, delimiter="\t"))
    notices = {}
    for name in sorted(source_names):
        match = next((row for row in catalog if name.casefold() in row["sources"].casefold().split("|")), None)
        if match:
            notices[match["provider"]] = {k: match[k] for k in ("terms", "attribution")}
        else:
            notices[name] = {"terms": None, "attribution": "Check the source provider's terms before redistribution."}
    return notices
