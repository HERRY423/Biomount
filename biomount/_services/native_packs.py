"""Closed, data-only policies for reviewing local upstream exports."""

from pathlib import Path

from . import capture, execution, predicate_core, selected_reader
from .local import _stamp
from .storage import json_bytes

SVI = "acmg/clingen-svi-bayesian"
DE = "rnaseq/nf-core-de"
QUALITY = "protein/af3-design"
PAPER = "paper/live-shield"
TARGET = "target/evidence-graph"
SUCCESSORS = {"acmg/clingen-bayesian": SVI, "rnaseq/donor-review": DE, "protein/design-evidence": QUALITY,
              "paper/retraction-shield": PAPER, "target/validation-dossier": TARGET}
SPECS = {
    SVI: (["criteria", "population"], "assembly prior max_faf95 max_observed_af"),
    DE: (["family", "design", "samples", "diagnostics"], "alpha min_effect donor condition model require_design"),
    QUALITY: (["binding", "model", "pae"], "min_iptm max_pae min_plddt max_kd_nm"),
    PAPER: ([], "limit"),
    TARGET: (["uniprot", "gtex", "chronos", "models"],
             "gene protein disease tissue min_score min_evidence min_tpm max_existence max_effect min_models"),
}
_RANGES = {
    "prior": (0, 1), "alpha": (0, 1), "max_faf95": (0, 1), "max_observed_af": (0, 1),
    "min_effect": (0, 1e6), "min_iptm": (0, 1), "max_pae": (0, 100), "min_plddt": (0, 100),
    "max_kd_nm": (0, 1e12), "min_score": (0, 1), "min_evidence": (1, 1e8), "min_tpm": (0, 1e6),
    "max_existence": (1, 5), "max_effect": (-100, 100), "min_models": (1, 1e6), "limit": (1, 100000)
}
_INTEGER = {"limit", "min_models", "max_existence", "min_evidence"}
CONTROLS = Path(__file__).resolve().parents[1] / "data" / "pack-controls"
CONTROL_PIN = "938a20a97e77df2d17f71c38e5438217fe46eddadf504d6b15bd6086a6efa8f2"
_RECEIPTS = {
    SVI: "187eefd3442e2d41c13add701637de9e1be1cd17ddcd49b092548e884b701a30",
    DE: "2f446f4e324041b49122f4ebd1869eb6c7c6ff8831218163b276e5f45ace2a4d",
    QUALITY: "baca71973d83df2d783c45e000e94ac0d2a87ea6e608da9674587efa5a35997a",
    PAPER: "df6fa85ded20c9ffa044adf804ad457094f50e167d59b6f07423d0041521d9ad",
    TARGET: "fe2e056cde54be663867fab2acb687287d0e9034eaa2e3323dc2a5784e75c97d",
}


def _validate(settings):
    for k, value in settings.items():
        if k in _RANGES:
            low, high = _RANGES[k]
            if (not predicate_core.is_number(value) or not low <= value <= high
                    or k in _INTEGER and type(value) is not int
                    or k in ("prior", "alpha", "max_kd_nm") and value == 0 or k == "prior" and value == 1):
                raise ValueError("invalid numeric policy value for " + k)
        elif k == "require_design":
            if type(value) is not bool:
                raise ValueError("require_design must be boolean")
        elif not isinstance(value, str) or not value.isprintable() or len(value) > 255:
            raise ValueError("invalid selection label")
    if settings.get("assembly") not in (None, "", "GRCh37", "GRCh38"):
        raise ValueError("expected a supported assembly")
    if settings.get("model") not in (None, "independent", "pseudobulk", "donor_blocked"):
        raise ValueError("unsupported replication model")


def check(pack, name, version):
    if (name not in SPECS or set(pack) != {"name", "profile", "sources", "settings", "scope", "version"}
            or pack["profile"] != "native" or pack["version"] != version or pack["name"] != name
            or not isinstance(pack["scope"], str) or not 1 <= len(pack["scope"]) <= 500
            or not pack["scope"].isprintable() or pack["sources"] != SPECS[name][0]
            or not isinstance(pack["settings"], dict) or set(pack["settings"]) != set(SPECS[name][1].split())):
        raise ValueError("unexpected native policy or source roles")
    _validate(pack["settings"])


def pairs(items):
    result = {}
    for item in items:
        key, sep, value = item.partition("=")
        if key in result or not key or not sep or not value:
            raise ValueError("expected unique NAME=VALUE pairs")
        result[key] = value
    return result


def evaluate(pack, files, *, sources=None, settings=None, shards=None, registry_pin=None):
    """No paths or dispatch names come from the policy, a table cell or a receipt."""
    name = pack["name"]
    check(pack, name, pack["version"])
    settings = settings or {}
    if not settings.keys() <= pack["settings"].keys():
        raise ValueError("unexpected policy override")
    options = {**pack["settings"], **settings}
    _validate(options)
    paths = list(map(Path, files))
    roles = {k: Path(v) for k, v in (sources or {}).items()}
    if (not paths or len(paths) > 1 and name != PAPER or not roles.keys() <= set(pack["sources"])
            or name == TARGET and not {"uniprot", "gtex", "chronos"} <= roles.keys() or shards and name != PAPER):
        raise ValueError("unexpected or missing inputs, see bm pack lint for the policy and source roles")
    material = {**{f"input{n}": path for n, path in enumerate(paths, 1)}, **roles}
    if any(path.is_symlink() or not path.is_file() for path in material.values()):
        raise ValueError("supply regular local source files")
    stamp = {k: _stamp(p) for k, p in material.items()}
    pins = {k: selected_reader.fingerprint(p) for k, p in material.items()}
    if name == SVI:
        from . import svi_adapter
        report = svi_adapter.run(paths[0], roles, options)
    elif name == DE:
        from . import study_tables
        report = study_tables.review(paths[0], roles, options)
    elif name == QUALITY:
        from . import protein_adapter
        report = protein_adapter.run(paths[0], roles, options)
    elif name == TARGET:
        from . import target_adapter
        report = target_adapter.run(paths[0], roles, options)
    else:
        from . import radar
        if not all(p.name.lower().removesuffix(".gz").endswith(radar.PAPERS) for p in paths):
            raise ValueError("live-shield expects paper or bibliography files")
        report = radar.scan(paths, limit=options["limit"], **(shards or {}))
        # The claim is "this text has a review candidate", never that it is safe.
        report["status"] = "supported" if report["findings"] else "undetermined"
    if stamp != {k: _stamp(p) for k, p in material.items()}:
        raise ValueError("evidence changed during evaluation")
    receipt = dict(name=name, version=pack["version"], scope=pack["scope"], policy_sha256=execution.digest(pack),
                   settings=options, files=pins, result=report)
    if registry_pin is not None:
        receipt["pack_file_sha256"] = registry_pin
    receipt["receipt_sha256"] = execution.digest(receipt)
    return receipt


def _sensitivity(result):
    if result.get("design_only"):
        return dict(design_only=True, replication=result["replication"])
    grouped = result.get("chronos", {}).get("patient_weighted")
    return {"patient_weighting_agrees": grouped["same_side_of_cutoff"]} if grouped else {}


def replay(pack, registry_pin):
    """Run the reviewed public case offline. No sample paths or answers come from a pack."""
    from . import delta_shards, policy
    from .claim_packs import _read
    name = pack["name"]
    raw = _read(CONTROLS / "sources.json")
    delta_shards._pin(raw, CONTROL_PIN)
    for sample, meta in predicate_core._decode(raw).items():
        delta_shards._pin(_read(CONTROLS / sample), meta["sha256"])
    paths = {
        SVI: CONTROLS / "gnomad-genomes.1.vcf",
        DE: delta_shards.BUNDLED / "treatment_mCherry_hND6_.deseq2.results.tsv",
        QUALITY: CONTROLS / "fold_ssipe_1wqj_summary_confidences_3.json",
        PAPER: CONTROLS / "citations.bib",
        TARGET: CONTROLS / "association.jsonl",
    }
    settings, sources = {}, {}
    if name == DE:
        sources = delta_shards.de_control()
    if name == QUALITY:
        sources = dict(model=CONTROLS / "1wqj-model.tsv", binding=CONTROLS / "1wqj-reference.tsv")
    if name == TARGET:
        settings = dict(gene="ENSG00000213281", disease="EFO_0000222", protein="P01111", tissue="Liver")
        sources = dict(gtex=CONTROLS / "expression.gct", chronos=CONTROLS / "CRISPRGeneEffect-NRAS.csv",
                       models=CONTROLS / "model-groups.csv", uniprot=CONTROLS / "protein.dat")
    with policy.mount("offline"):
        receipt = evaluate(pack, [paths[name]], sources=sources, settings=settings, registry_pin=registry_pin)
    if receipt["receipt_sha256"] != _RECEIPTS[name]:
        raise ValueError("native policy replay differs from the reviewed control")
    return receipt


def _mounted(case, root):
    """Recompute what the host approved before starting MCP. Keep paths and raw rows local."""
    from hashlib import sha256
    from tempfile import TemporaryDirectory
    from . import claim_packs, radar
    from .storage import safe_path
    if not isinstance(case, dict) or not case.keys() <= {"pack", "demo", "files", "sources", "settings",
                                                        "sha256", "examples", "catalog"}:
        raise ValueError("invalid screen profile")
    name = case.get("pack", "radar")
    examples, demo = case.get("examples", False), case.get("demo", False)
    if (type(examples) is not bool or type(demo) is not bool or name != "radar" and name not in SPECS
            or examples and name not in (PAPER, "radar")):
        raise ValueError("invalid native screen")
    if name != "radar":
        pin, pack = claim_packs._load(name, claim_packs.bundled_registry(), None, True)
    if demo:
        if not case.keys() <= {"demo", "pack", "examples"}:
            raise ValueError("demo screens have fixed settings")
        if name == "radar":
            with TemporaryDirectory() as tmp:
                receipt = radar.scan_demo(Path(tmp), limit=10)
        else:
            receipt = replay(pack, pin["sha256"])
    else:
        files, inputs, settings = (case.get("files"), case.get("sources", {}), case.get("settings", {}))
        if (not isinstance(files, list) or not 1 <= len(files) <= 100 or not isinstance(inputs, dict)
                or not isinstance(settings, dict) or not isinstance(case.get("sha256"), str)
                or not all(isinstance(s, str) for s in [*files, *inputs.values()])):
            raise ValueError("a screen requires host files and an approved receipt digest")
        paths = [safe_path(root, s) for s in files]
        shards = {}
        if "catalog" in case:
            approved = case["catalog"]
            if (name not in ("radar", PAPER) or not isinstance(approved, dict)
                    or approved.keys() != {"path", "sha256"}
                    or not all(isinstance(v, str) for v in approved.values())):
                raise ValueError("a local screen catalog needs an approved path and manifest digest")
            shards = dict(root=safe_path(root, approved["path"]), expect=approved["sha256"])
        if name == "radar":
            if not inputs.keys() <= {"diagnostics"} or not settings.keys() <= {"assembly", "limit", "clinvar_from"}:
                raise ValueError("only offline scanner settings may be mounted")
            files = {k: safe_path(root, v) for k, v in inputs.items()}
            receipt = radar.scan(paths, **shards, **files, **{"limit": 10, **settings})
        else:
            roles = {k: safe_path(root, v) for k, v in inputs.items()}
            receipt = evaluate(pack, paths, sources=roles, settings=settings, shards=shards, registry_pin=pin["sha256"])
    digest = sha256(json_bytes(receipt)).hexdigest()
    if not demo and digest != case["sha256"]:
        raise ValueError("screen differs from approved receipt")
    report = receipt if name == "radar" else receipt["result"]
    allowed = ("status", "checks", "counts", "unique_records", "missing", "tested", "total",
               "precision", "confidence", "binding", "metrics", "directions", "replication")
    result = {k: report[k] for k in allowed if k in report}
    result.update(_sensitivity(report))
    if "release" in report:
        result["catalog"] = {k: report["release"][k] for k in ("observed", "manifest_sha256", "clinvar_window")
                             if k in report["release"]}
        clinical = report["release"]["coverage"].get("clinvar", {})
        if "history_months" in clinical:
            result["catalog"]["history_months"] = clinical["history_months"]
        result["coverage"] = [{k: v for k, v in row.items() if k in
                               ("file", "type", "sites", "assembly", "bh_valid", "tested", "total", "matched_keys")}
                              for row in report["inputs"]]
        if examples:
            fields = ("file", "line", "source", "kind", "id", "action", "review_url", "temporary_removal",
                      "reported_kind", "notice_identity", "related_url")
            result["examples"] = [{k: r[k] for k in fields if k in r} for r in report["findings"][:5]]
    return dict(result, pack=name, receipt_file_sha256=digest, demo=demo,
                scope=receipt["scope"], snapshot="verified_at_mount")


def mount_screens(root, cases):
    from . import policy
    from csv import Error
    import zlib
    if not isinstance(cases, dict) or not 1 <= len(cases) <= 12:
        raise ValueError("expected one to twelve named screens")
    try:
        with policy.mount("offline"):
            return {predicate_core.claim_id(k): _mounted(v, root) for k, v in cases.items()}
    except (Error, OSError, EOFError, zlib.error, AttributeError, IndexError, KeyError,
            TypeError, OverflowError, RecursionError) as exc:
        raise ValueError("invalid host screen or evidence") from exc


def command(pack, args, registry_pin):
    settings = {}
    for k, value in pairs(args.settings).items():
        settings[k] = predicate_core._decode(value) if k in _RANGES or k == "require_design" else value
    if args.installed:
        from .claim_packs import _read
        if _read(args.installed) != json_bytes(pack):
            raise ValueError("installed policy differs from registry")
    from . import delta_shards
    options = delta_shards.options(args)
    if args.demo:
        if args.files or args.source or settings or options:
            raise ValueError("the pinned demo uses only its own evidence and settings")
        receipt = replay(pack, registry_pin)
    else:
        receipt = evaluate(pack, args.files, sources=pairs(args.source), settings=settings, shards=options,
                           registry_pin=registry_pin)
    if args.check:
        capture._check_receipt(args.check, receipt)
    if args.out:
        capture._publish(args.out, receipt)
    if args.summary:
        return dict(name=receipt["name"], status=receipt["result"]["status"],
                    receipt_sha256=receipt["receipt_sha256"], checked=bool(args.check),
                    **_sensitivity(receipt["result"]))
    return receipt
