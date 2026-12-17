"""Versioned, read-only local databases selected by a per-call manifest."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import shutil
import sqlite3
import sys
import tempfile
from contextlib import ExitStack, closing, contextmanager
from dataclasses import dataclass
from datetime import datetime, timezone
from functools import lru_cache
from pathlib import Path
from urllib.parse import parse_qsl, urlsplit

from .. import __version__
from ..config import CONFIG, runtime_pin
from ..assemblies import DATASET_BUILDS, gnomad_selection
from ..sources import usage_notices
from ..storage import atomic_json, locked
from .indexes import ADAPTERS, build as build_table

PROVIDERS = {"hgnc": "HGNC", "mane": "MANE", "gnomad-constraint": "gnomAD GraphQL",
             "clinvar": "NCBI ClinVar", "reactome": "Reactome", "uniprot-human": "UniProt REST"}
REFERENCES = {"reference:GRCh37", "reference:GRCh38"}
PROVIDERS.update(dict.fromkeys(REFERENCES, "RefSeq"))
SITE_STRATA = ("exome", "genome", "joint")
SITE_DATASETS = {f"gnomad-sites:{ds}:{k}" for ds in DATASET_BUILDS for k in SITE_STRATA}
PROVIDERS.update(dict.fromkeys(SITE_DATASETS, "gnomAD sites VCF"))
GENE_SPANS = "gene-spans:GRCh38"
PROVIDERS[GENE_SPANS] = "Ensembl REST"
PROVIDERS["inciteful"] = "Inciteful"
LITERATURE_VIEWS = ("similar", "network_similar", "important", "reviews", "recent", "references", "citations")
LITERATURE_MIME = {"bibtex": "application/x-bibtex", "ris": "application/x-research-info-systems"}
PROVIDERS["clinvar-variants"] = "NCBI ClinVar"
PROVIDERS["pubmed-records"] = "NCBI PubMed"
BULK_DATASETS = {"clinvar-variants", "pubmed-records"} | set(ADAPTERS) | REFERENCES | {GENE_SPANS}
PATHWAY_DATASETS = {"reactome", "go-annotations", "ensembl-map"}
PROVIDERS.update({"go-annotations": "Gene Ontology", "ensembl-map": "Ensembl mapping"})
PROVIDERS["spatial-references"] = "Spatial reference"
PROVIDERS["rna-studies"] = "RNA study"
PROJECTIONS = {"spatial-references", "rna-studies"}
DATASETS = BULK_DATASETS | SITE_DATASETS | {"inciteful"} | PROJECTIONS | PATHWAY_DATASETS
URLS = {
    GENE_SPANS: "https://ftp.ensembl.org/pub/release-{release}/gtf/homo_sapiens/Homo_sapiens.GRCh38.{release}.chr.gtf.gz",
    "hgnc": "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
    "clinvar": "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz",
    "reactome": "https://reactome.org/download/{release}/UniProt2Reactome_All_Levels.txt",
    "mane": "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_{version}/MANE.GRCh38.v{version}.summary.txt.gz",
    "uniprot-human": "https://rest.uniprot.org/uniprotkb/stream?query=%28organism_id%3A9606%29+AND+%28reviewed%3Atrue%29"
                     "&format=tsv&fields=accession,reviewed,id,protein_name,gene_primary,organism_id,length,sequence,cc_function",
}


URLS["clinvar-variants"] = URLS["clinvar"]
_pins = runtime_pin("biomount_pinned_datasets", default=None)


_current_only = runtime_pin("biomount_current_releases_only", default=False)


def current_releases_only():
    return _current_only.get()


def pinned():
    return _pins.get() is not None


def release_selection():
    versions = _pins.get()
    return active_versions() if versions is None else dict(versions)


def release_overrides(entries):
    pins = {}
    for entry in entries:
        name, sep, tag = entry.partition("=")
        if not sep or name not in DATASETS or name in pins:
            raise ValueError("--use requires a distinct known DATASET=RELEASE")
        pins[name] = _release(tag)
    return pins


@contextmanager
def pin_releases(overrides, *, current_only=True):
    versions = release_selection()
    requested = dict(overrides)
    if "clinvar" in requested:
        # The public shorthand pins both projections of a release, or just the
        # available one. Never mix a pinned count release with a stale active index.
        tag = _release(requested["clinvar"])
        if "clinvar-variants" not in requested:
            versions.pop("clinvar-variants", None)
            if (_directory("clinvar-variants") / tag).is_dir():
                requested["clinvar-variants"] = tag
        if not (_directory("clinvar") / tag).is_dir() and requested.get("clinvar-variants") == tag:
            requested.pop("clinvar")
            versions.pop("clinvar", None)
    for name, tag in requested.items():
        verify(load(name, tag), rebuild=False)
    versions.update(requested)
    token = _pins.set(versions)
    origin = _current_only.set(current_only or _current_only.get())
    try:
        yield versions
    finally:
        _current_only.reset(origin)
        _pins.reset(token)


@contextmanager
def pin_sources(assemblies, overrides=None):
    """Use one coherent local release selection for a freeze or an MCP session."""
    from . import catalog, vep
    from ..local_knowledge import pin_inputs

    root = CONFIG.data_dir
    pointers = [root / "manifest.json", root / "gene-catalog" / "active.json"]
    pointers.extend(root / "vep" / assembly / "active.json" for assembly in assemblies)
    # Atomically replaced pointer files can change during selection. Retry without
    # holding a writer lock over a long session or requiring a writable store.
    with ExitStack() as pins:
        for _ in range(3):
            before = pointer_stamps(pointers)
            versions = pins.enter_context(pin_releases(overrides or {}, current_only=bool(overrides)))
            workers = pins.enter_context(vep.pin_workers(assemblies))
            path = pins.enter_context(catalog.pin(versions))
            if before == pointer_stamps(pointers):
                break
            pins.close()
        else:
            raise ValueError("local release selections kept changing while acquiring the project lock")
        legacy = pins.enter_context(pin_inputs())
        yield versions, workers, path, legacy


def _release(value):
    if not isinstance(value, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,79}", value) or value.endswith("."):
        raise ValueError("invalid dataset release")
    return value


def _hash(file):
    h = hashlib.sha256()
    with file.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return "sha256:" + h.hexdigest()


def _directory(name):
    if name not in DATASETS:
        raise ValueError("unknown local dataset")
    return CONFIG.data_dir.joinpath(*name.split(":"))


def _source_filename(name):
    if name == "pubmed-records":
        return "source.xml"
    if name == "inciteful" or name in PROJECTIONS:
        return "source.json"
    if name == GENE_SPANS:
        return "source.gtf"
    if name in SITE_DATASETS:
        return "source.jsonl"
    return "source.fa" if name in REFERENCES else "source.tsv"


def _build(name, raw, index, *, complete_release=False, index_format=None):
    if name == "rna-studies" and index_format:
        from . import rna_index
        if index_format != rna_index.FORMAT:
            raise ValueError("unsupported RNA index format")
        return rna_index.build(raw, index)
    if name in PATHWAY_DATASETS and name != "reactome":
        from .pathways import build
        return build(name, raw, index)
    if name == "pubmed-records":
        from .pubmed import build
        return build(raw, index)
    if name in PROJECTIONS:
        from .projections import build
        return build(raw, index)
    if name == "clinvar-variants":
        from ..clinvar_variants import build
        return build(raw, index, complete_release=complete_release)
    if name == "inciteful":
        from .literature import build
        return build(raw, index)
    if name == GENE_SPANS:
        from .indexes import build_gene_spans
        return build_gene_spans(raw, index)
    if name in SITE_DATASETS:
        from .sites import build
        build(name, raw, index)
        return
    if name not in REFERENCES:
        build_table(name, raw, index)
        return
    from ..reference import index_reference
    sequences = index.parent / "sequences"
    result = index_reference(raw, sequences, name.split(":")[1])
    with closing(sqlite3.connect(index)) as db:
        db.execute("CREATE TABLE contigs(accession TEXT PRIMARY KEY, refget TEXT, sha256 TEXT) WITHOUT ROWID")
        db.executemany("INSERT INTO contigs VALUES (?,?,?)",
                       ((acc, refget, _hash(sequences / refget)) for acc, refget in sorted(result["sequences"].items())))
        db.commit()


def active_versions():
    manifest = CONFIG.data_dir / "manifest.json"
    try:
        active = json.loads(manifest.read_bytes())["active"]
    except FileNotFoundError:
        return {}
    if not isinstance(active, dict) or set(active) - DATASETS:
        raise ValueError("invalid local dataset manifest")
    return {name: _release(tag) for name, tag in active.items()}


@dataclass(frozen=True)
class Dataset:
    directory: Path
    meta: dict

    @property
    def index(self):
        return self.directory / "index.sqlite"

    @property
    def version(self):
        version = {"release": self.meta["release"], "files": self.meta["files"],
                   "index_sha256": self.meta["index"]["sha256"]}
        if self.meta["dataset"] in PATHWAY_DATASETS and "complete_release" in self.meta:
            version.update(complete_release=self.meta["complete_release"], source_url=self.meta["source_url"])
        return version

    def track(self):
        from ..fetch import current
        current().data_versions.setdefault("datasets", {})[self.meta["dataset"]] = self.version

    def record(self, value):
        from ..local_knowledge import observe
        name = self.meta["dataset"]
        self.track()
        observe(PROVIDERS[name], self.meta["source_url"], name + " record", value,
                dataset=name, release=self.meta["release"], files=self.meta["files"])

    def connect(self):
        return sqlite3.connect(self.index.resolve().as_uri() + "?mode=ro", uri=True)

    def lookup(self, key, limit=100):
        term = (key.upper(),)
        with closing(self.connect()) as db:
            direct = None
            if self.meta["dataset"] in ("hgnc", "uniprot-human"):
                direct = db.execute("SELECT data FROM records WHERE id=?", term).fetchone()
            if direct:
                rows, count = [json.loads(direct[0])], 1
            else:
                count = db.execute("SELECT count(*) FROM identifiers WHERE term=?", term).fetchone()[0]
                data = db.execute("SELECT data FROM identifiers JOIN records USING(id) "
                                  "WHERE term=? ORDER BY id LIMIT ?", (*term, limit))
                rows = [json.loads(d[0]) for d in data]
        self.record(rows)
        return count, rows


def _stamp(path):
    stat = path.stat()
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def pointer_stamps(paths):
    stamps = []
    for path in paths:
        try:
            stamps.append(_stamp(path))
        except FileNotFoundError:
            stamps.append(None)
    return tuple(stamps)


@lru_cache(maxsize=32)
def _verified_index(path, expected, stamp):
    if _hash(path) != expected or _stamp(path) != stamp:
        raise ValueError(f"local index digest mismatch: {path.name}")


def load(name, release):
    root = _directory(name) / _release(release)
    filename = _source_filename(name)
    meta = json.loads((root / "dataset.json").read_bytes())
    if (meta.get("dataset") != name or meta.get("release") != release
            or set(meta["files"]) not in ({filename}, {filename + ".gz"}) or not (root / "index.sqlite").is_file()):
        raise ValueError(f"incomplete {name} release {release}")
    index = root / "index.sqlite"
    _verified_index(index, meta["index"]["sha256"], _stamp(index))
    return Dataset(root, meta)


def selected(name, *, local_only=False):
    from ..fetch import current
    if not current_releases_only() and not local_only and not CONFIG.restricted and CONFIG.prefer == "remote":
        return None
    versions = _pins.get()
    if versions is not None:
        return load(name, versions[name]) if name in versions else None
    ctx = current()
    if ctx.dataset_root != CONFIG.data_dir:
        with ctx.dataset_lock:
            if ctx.dataset_root != CONFIG.data_dir:
                ctx.datasets = active_versions()
                ctx.dataset_root = CONFIG.data_dir
    tag = ctx.datasets.get(name)
    return load(name, tag) if tag else None


def _select(name, dataset):
    from .updates import activate
    activate(name, dataset)


def verify(dataset, rebuild=True):
    meta = dataset.meta
    filename, expected = next(iter(meta["files"].items()))
    source = dataset.directory / filename
    if _hash(source) != expected or _hash(dataset.index) != meta["index"]["sha256"]:
        raise ValueError(f"{meta['dataset']} {meta['release']}: dataset digest mismatch")
    if meta["dataset"] in REFERENCES:
        with closing(dataset.connect()) as db:
            for refget, expected in db.execute("SELECT refget, sha256 FROM contigs"):
                if _hash(dataset.directory / "sequences" / refget) != expected:
                    raise ValueError("indexed reference sequence digest mismatch")
    if rebuild:
        with tempfile.TemporaryDirectory() as tmp:
            index = Path(tmp) / "index.sqlite"
            _build(meta["dataset"], source, index, complete_release=meta.get("complete_release", False),
                   index_format=meta["index"].get("format"))
            if _hash(index) != meta["index"]["sha256"]:
                raise ValueError(f"{meta['dataset']} {meta['release']}: index rebuild digest mismatch")


def _install(name, release, source, url, expected, downloaded, complete_release=False, *, expected_active=None):
    if complete_release and name not in PATHWAY_DATASETS | {"clinvar-variants"}:
        raise ValueError("--complete-release applies only to clinvar-variants or pathway inputs")
    directory = _directory(name)
    directory.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=directory) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir(mode=0o700 if name in PROJECTIONS or name in SITE_DATASETS else 0o755)
        with source.open("rb") as inp:
            filename = _source_filename(name)
            if inp.read(2) == b"\x1f\x8b":
                filename += ".gz"
        raw = stage / filename
        if downloaded:
            shutil.move(str(source), raw)
        else:
            shutil.copyfile(source, raw)
        digest = _hash(raw)
        if expected and digest != "sha256:" + expected.removeprefix("sha256:").lower():
            raise ValueError("input SHA-256 does not match the expected digest")
        index = stage / "index.sqlite"
        from . import rna_index
        index_format = rna_index.FORMAT if name == "rna-studies" else None
        _build(name, raw, index, complete_release=complete_release, index_format=index_format)
        with closing(sqlite3.connect(index)) as db:
            table = "contigs" if name in REFERENCES else "variants" if name == "clinvar-variants" else "records"
            count = db.execute(f"SELECT count(*) FROM {table}").fetchone()[0]
        meta = {"records": count, "dataset": name, "release": release, "source_url": url, "files": {filename: digest},
                "index": {"sha256": _hash(index), "builder": "biomount " + __version__, "sqlite": sqlite3.sqlite_version},
                "terms": usage_notices({PROVIDERS[name]}), "installed_at": datetime.now(timezone.utc).isoformat()}
        if index_format:
            meta["index"]["format"] = index_format
        if name == "clinvar-variants" or name in PATHWAY_DATASETS:
            meta["complete_release"] = complete_release
        if downloaded:
            meta["retrieved_at"] = meta["installed_at"]
        atomic_json(stage / "dataset.json", meta)
        target = directory / release
        with locked(CONFIG.data_dir / ".catalog.lock"):
            if expected_active is not None and expected_active != active_versions():
                raise ValueError("release selection changed during refresh. Review current releases and retry")
            if target.exists():
                old = load(name, release)
                if (old.meta["files"] != meta["files"] or old.meta["source_url"] != url
                        or old.meta.get("complete_release") != meta.get("complete_release")
                        or old.meta["index"]["sha256"] != meta["index"]["sha256"]):
                    raise ValueError("the same release already identifies different data or a different source")
                verify(old, rebuild=False)
            else:
                stage.rename(target)
            result = load(name, release)
            _select(name, result)
        return result.meta


def _url(name, release, supplied):
    if not supplied and name not in URLS:
        raise ValueError(f"{name} requires the provider URL for the selected release (--source-url)")
    url = supplied or URLS[name].format(release=release, version=release.removeprefix("v"))
    parts = urlsplit(url)
    if parts.scheme != "https" or not parts.hostname or parts.username is not None or parts.fragment:
        raise ValueError("use a public HTTPS source URL without credentials or fragment")
    public_query = {
        "rest.uniprot.org": {"query", "fields", "size", "format", "compressed", "includeIsoform"},
        "eutils.ncbi.nlm.nih.gov": {"db", "id", "rettype", "retmode", "tool"},
    }
    if any(field not in public_query.get(parts.hostname, ()) for field, _ in parse_qsl(parts.query, keep_blank_values=True)):
        raise ValueError("source URL contains unregistered query fields; supply the public release URL")
    return url


def readiness(project=None):
    from .. import policy
    from ..local_knowledge import gene_catalog_info, prepare
    from ..tools import _private_mirror
    prepare()
    active = active_versions()
    mode = policy.current()
    assembly = project.assembly if project else "GRCh38"
    count, _ = gene_catalog_info()
    public = mode.mode == "private" and mode.public_ids
    def coverage(name, detail):
        if name not in active:
            return "BLOCKED", detail
        ds = selected(name)
        return "LOCAL", f"{name} {active[name]}, {ds.meta.get('records', 'unknown')} indexed records"
    protein = coverage("uniprot-human", "install uniprot-human")
    reference = ("PARTIAL", "verified reference store and bundled intervals" if CONFIG.reference_dir else "bundled intervals only")
    ref_name = "reference:" + assembly
    if ref_name in active:
        reference = ("LOCAL", f"{ref_name} {active[ref_name]}, indexed chromosomes only")
    variant = ("PARTIAL", "verified snapshot records") if CONFIG.l0_snapshot else ("BLOCKED", "requires local VEP or a verified snapshot")
    from .vep import configured
    engine = configured(assembly)
    if engine:
        variant = ("PARTIAL", f"offline VEP {engine['engine_version']}, cache {engine['release']}; local REF required")
    elif _private_mirror(assembly):
        variant = ("PARTIAL", "local Ensembl VEP; coordinate inputs also require local reference coverage")
    _, freq_dataset = gnomad_selection(assembly)
    strata = [k for k in SITE_STRATA if f"gnomad-sites:{freq_dataset}:{k}" in active]
    freq = ("PARTIAL", f"{freq_dataset} local regions, strata: {', '.join(strata)}") if strata else ("BLOCKED", "install a compatible gnomAD sites slice")
    from .literature import available
    networks = [n["network"] for n in available(project.literature if project else None)]
    missing = sorted(set(project.literature) - set(networks)) if project else []
    literature = ("PARTIAL", "captured Inciteful networks: " + ", ".join(networks)) if networks else (
        "BLOCKED", "no captured network selected by this project" if project else "import an Inciteful result bundle")
    if missing:
        literature = (literature[0], literature[1] + "; missing: " + ", ".join(missing))
    from .rna import readiness as rna_readiness
    from .spatial import readiness as spatial_readiness
    return {"mode": mode.mode, "datasets": active, "tools": {
        "gene_lookup": ("LOCAL", f"{count} gene identities; MANE {active.get('mane', 'unavailable') if assembly == 'GRCh38' else 'GRCh38 only'}"),
        "gene_search": ("LOCAL", f"{count} gene identities"),
        "protein_lookup": ("REMOTE_S0", "validated public identifier") if public and protein[0] == "BLOCKED" else protein,
        "protein_sequence": ("PARTIAL", "verified snapshot or dataset") if CONFIG.l0_snapshot else protein,
        "region_sequence": reference, "variant_normalize": reference, "variant_annotate": variant,
        "clinvar_search": coverage("clinvar", "install clinvar for structured lookups"),
        "gnomad_constraint": coverage("gnomad-constraint", "install gnomad-constraint") if assembly == "GRCh38" else ("BLOCKED", "local constraint is GRCh38"),
        "gnomad_variant": freq,
        "structure_search": ("REMOTE_S0", "validated public identifier") if public else ("DENIED", "remote structure search"),
        "pathways": coverage("reactome", "install Reactome and use a UniProt accession"),
        "compound_lookup": ("REMOTE_S0", "CID or InChIKey only") if public else ("DENIED", "remote PubChem lookup"),
        "pubmed_search": ("DENIED", "free-text search"),
        **spatial_readiness(project, assembly),
        **rna_readiness(project, assembly),
        **dict.fromkeys(("literature_network", "literature_path", "literature_paper", "literature_export"), literature)}}


def data_command(argv, project=None, *, open_requested=False):
    parser = argparse.ArgumentParser(prog="biomount data")
    sub = parser.add_subparsers(dest="verb", required=True)
    feed = sub.add_parser("feed", help="sync signed public observatory releases")
    sync = feed.add_subparsers(required=True).add_parser(
        "sync", allow_abbrev=False, help="verify and install a weekly ZIP or continuous signed history")
    sync.add_argument("source", help="local ZIP, rolling.json beside observatory-YYYY-MM-DD.zip files, "
                                     "or a dated GitHub asset URL (bm --mode open)")
    sync.add_argument("--expect", required=True, help="independently reviewed ID of the latest release")
    sync.add_argument("--since", metavar="YYYY-MM", help="install continuous history within the latest 12 observation months")
    sync.add_argument("--history-sha256", help="independent SHA-256 of the exact rolling.json file for --since")
    sync.add_argument("--trusted-root", type=Path, required=True, help="local Sigstore trusted_root.json")
    sync.add_argument("--out", type=Path, required=True, help="dedicated release store for bm watch --observatory")
    sync.add_argument("--max-age-days", type=int, default=14, help="maximum age of the latest observation (default 14 days)")
    sub.add_parser("list")
    sub.add_parser("list-networks", help="list the networks and rankings in the active Inciteful release")
    network = sub.add_parser("capture-inciteful", help="capture public paper networks from the Inciteful MCP server")
    if argv and argv[0] == "capture-inciteful":
        from .inciteful_capture import capture_args
        capture_args(network)
    for command, description in (("import-spatial", "local Visium sections"), ("import-rna", "bulk or single-cell RNA studies")):
        adapter = sub.add_parser(command, help=f"index {description} as a versioned release")
        adapter.add_argument("--input", type=Path, action="append", required=True)
        adapter.add_argument("--release", required=True)
        adapter.add_argument("--source-url", required=True)
        if command == "import-rna":
            adapter.add_argument("--reuse", help="reuse matching donor fits and GSEA groups from a verified RNA release")
    refresh = sub.add_parser("refresh-rna", help="adopt the current tracked pathway inputs as a new RNA release")
    refresh.add_argument("--from", dest="base", required=True)
    refresh.add_argument("--release", required=True)
    refresh.add_argument("--source-url", required=True)
    imp = sub.add_parser("import-inciteful", help="install one or more captured Inciteful networks as a release")
    imp.add_argument("--input", type=Path, action="append", required=True)
    imp.add_argument("--release", required=True)
    sub.add_parser("build-catalog", help="materialize local protein-coding gene records from installed releases")
    slice_cmd = sub.add_parser("slice", help="index a public sites-only gnomAD VCF",
                               epilog="Use --project FILE to select panel spans. An explicit --bed selects the exact intervals.")
    slice_cmd.add_argument("provider", choices=["gnomad"])
    slice_cmd.add_argument("--input", type=Path, required=True)
    slice_cmd.add_argument("--stratum", choices=SITE_STRATA, required=True)
    slice_cmd.add_argument("--release", required=True)
    slice_cmd.add_argument("--data-version", help="provider release shared by compatible strata (default: --release)")
    slice_cmd.add_argument("--dataset", choices=sorted(DATASET_BUILDS))
    slice_cmd.add_argument("--source-url", required=True)
    slice_cmd.add_argument("--sha256")
    slice_cmd.add_argument("--bed", type=Path, help="0-based half-open selection, or supply --project")
    slice_cmd.add_argument("--build", choices=["GRCh37", "GRCh38"])
    slice_cmd.add_argument("--complete-regions", action="store_true", help="input covers all records of this stratum in the selected regions")
    slice_cmd.add_argument("--callability-bed", type=Path, help="release-labelled BED4 of per-base allele numbers")
    slice_cmd.add_argument("--min-an", type=int, help="minimum called alleles at every base (default 1 with --callability-bed)")
    vep = sub.add_parser("configure-vep", help="register and check an installed offline Ensembl VEP cache")
    vep.add_argument("--build", choices=("GRCh37", "GRCh38"), required=True)
    vep.add_argument("--release", required=True)
    vep.add_argument("--cache-dir", type=Path, required=True)
    vep.add_argument("--fasta", type=Path, required=True)
    vep.add_argument("--runtime", choices=("auto", "native", "docker", "podman", "apptainer", "singularity"),
                     default="auto", help="native Perl, local OCI engine, or local SIF runtime")
    vep.add_argument("--isolation", choices=("auto", "userns", "fakeroot", "site-net", "node-offline"), default="auto",
                     help="SIF network strategy; node-offline attests that this host blocks external egress")
    vep.add_argument("--image", help="locally installed OCI image or .sif file, pinned on registration")
    check = sub.add_parser("verify")
    check.add_argument("name", choices=sorted(DATASETS | {"vep", "gene-catalog"}), nargs="?")
    use = sub.add_parser("use")
    use.add_argument("name", choices=sorted(DATASETS))
    use.add_argument("release")
    for verb in ("install", "pull"):
        add = sub.add_parser(verb)
        add.add_argument("name", choices=sorted(BULK_DATASETS | PATHWAY_DATASETS if verb == "install" else BULK_DATASETS))
        add.add_argument("--release", required=verb == "install")
        add.add_argument("--source-url", required=verb == "install")
        add.add_argument("--sha256")
        add.add_argument("--complete-release", action="store_true", help="attest full ClinVar release or complete pathway input")
        if verb == "install":
            add.add_argument("--input", type=Path, required=True)
        else:
            add.add_argument("--accept-terms", action="store_true")
    opts = parser.parse_args(argv)
    if opts.verb == "feed":
        from ..feed_sync import sync_release
        result = sync_release(opts.source, opts.out, opts.expect, opts.trusted_root,
                              since=opts.since, history_sha256=opts.history_sha256,
                              max_age_days=opts.max_age_days, open_requested=open_requested)
    elif opts.verb == "capture-inciteful":
        from .inciteful_capture import capture
        result = capture(opts)
    elif opts.verb == "list-networks":
        from ..fetch import start_call
        from .literature import available
        start_call(None, tool="data list-networks")
        result = available(project.literature if project else None)
    elif opts.verb == "import-rna":
        from .rna import install
        result = install(opts.input, opts.release, opts.source_url, opts.reuse)
    elif opts.verb == "refresh-rna":
        from .rna import refresh
        result = refresh(opts.base, opts.release, opts.source_url)
    elif opts.verb == "import-spatial":
        from .spatial import install
        result = install(opts.input, opts.release, opts.source_url)
    elif opts.verb == "import-inciteful":
        from .literature import install
        result = install(opts.input, _release(opts.release))
    elif opts.verb == "slice":
        from .sites import slice_vcf
        result = slice_vcf(opts, project)
    elif opts.verb == "configure-vep":
        from .vep import configure
        result = configure(opts.build, opts.release, opts.cache_dir, opts.fasta, opts.image, opts.runtime, opts.isolation)
    elif opts.verb == "build-catalog":
        from .catalog import build
        result = build()
    elif opts.verb in ("list", "verify"):
        active = active_versions()
        rows = []
        for name in sorted(DATASETS):
            if getattr(opts, "name", None) and opts.name != name:
                continue
            if name in active:
                load(name, active[name])
            for index in sorted(_directory(name).glob("*/dataset.json")):
                if index.parent.name.startswith("."):
                    continue
                ds = load(name, index.parent.name)
                if opts.verb == "verify":
                    verify(ds)
                rows.append({"dataset": name, **ds.version, "records": ds.meta.get("records"), "active": active.get(name) == index.parent.name})
        if getattr(opts, "name", None) in (None, "vep"):
            from .vep import configured, provenance, verify_worker
            for assembly in ("GRCh37", "GRCh38"):
                spec = configured(assembly, maintenance=True)
                if spec:
                    if opts.verb == "verify":
                        verify_worker(spec)
                    rows.append({"dataset": "vep:" + assembly, "active": True, **provenance(spec)})
        if getattr(opts, "name", None) in (None, "gene-catalog"):
            from .catalog import catalog_status
            path, differences = catalog_status(active)
            if opts.verb == "verify" and differences:
                raise ValueError(f"stale gene catalog: {differences}; run biomount data build-catalog")
            if path:
                if opts.verb == "verify" and _hash(path) != "sha256:" + path.stem:
                    raise ValueError("materialized gene catalog digest mismatch")
                rows.append({"dataset": "gene-catalog", "active": not differences, "release_mismatches": differences,
                             "index_sha256": "sha256:" + path.stem})
        if opts.verb == "verify" and opts.name and not rows:
            raise ValueError(f"{opts.name} has no installed releases")
        result = rows
    elif opts.verb == "use":
        with locked(CONFIG.data_dir / ".catalog.lock"):
            ds = load(opts.name, opts.release)
            verify(ds, rebuild=False)
            _select(opts.name, ds)
        result = ds.meta
    else:
        name = opts.name
        release = _release(opts.release) if opts.release else None
        if release is None and name != "uniprot-human":
            raise ValueError(f"{name} requires --release")
        url = _url(name, release or "", opts.source_url)
        if opts.verb == "install":
            result = _install(name, release, opts.input, url, opts.sha256, False, opts.complete_release)
        else:
            from ..fetch import Request, open_stream, start_call
            print(json.dumps(usage_notices({PROVIDERS[name]}), ensure_ascii=False), file=sys.stderr)
            if not opts.accept_terms:
                raise ValueError("review the source terms and supply --accept-terms to download")
            start_call(None, tool="data pull")
            req = Request(url, "bulk:" + name, input_class="S0", headers={"Accept": "*/*"})
            with tempfile.TemporaryDirectory() as tmp:
                source = Path(tmp) / "download"
                with open_stream(req) as response, source.open("wb") as out:
                    shutil.copyfileobj(response, out, length=1024 * 1024)
                    reported = response.headers.get("X-UniProt-Release")
                    if name == "uniprot-human" and reported:
                        if release and reported != release:
                            raise ValueError(f"UniProt returned release {reported}, expected {release}")
                        release = _release(reported)
                    if not release:
                        raise ValueError("no release supplied by the provider; specify --release")
                result = _install(name, release, source, url, opts.sha256, True, opts.complete_release)
    if opts.verb in ("install", "pull", "use", "import-rna", "refresh-rna", "import-spatial", "import-inciteful", "slice", "capture-inciteful"):
        from ..impact import sync_all
        receipts = sync_all()
        if receipts:
            result = {**result, "impact": receipts}
    print(json.dumps(result, indent=2))
    return 0
