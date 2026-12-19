"""Review reported confidence summaries and provenance-bound affinity measurements."""

from hashlib import sha256
import math
import re

from . import predicate_core, study_tables
from .belnap import combine

_UNITS = {"M": 1e9, "mM": 1e6, "uM": 1e3, "µM": 1e3, "nM": 1., "pM": .001}


def _number(x, upper):
    if not predicate_core.is_number(x) or not 0 <= x <= upper:
        raise ValueError("invalid confidence measurement")
    return x


def _off_diagonal(matrix, upper, reduce):
    if not isinstance(matrix, list) or not 2 <= len(matrix) <= 1000:
        raise ValueError("expected a multichain confidence matrix")
    if any(not isinstance(row, list) or len(row) != len(matrix) for row in matrix):
        raise ValueError("expected a square confidence matrix")
    for i, row in enumerate(matrix):
        if row[i] is not None:
            _number(row[i], upper)
    return reduce(_number(x, upper) for i, row in enumerate(matrix) for j, x in enumerate(row) if i != j)


def _boltz_pairs(summary):
    pairs = summary["pair_chains_iptm"]
    if (not isinstance(pairs, dict) or not 2 <= len(pairs) <= 1000
            or any(not isinstance(row, dict) or row.keys() != pairs.keys() for row in pairs.values())
            or "chain_pair_iptm" in summary):
        raise ValueError("inconsistent Boltz chain identities")
    if "chains_ptm" in summary:
        chains = summary["chains_ptm"]
        if not isinstance(chains, dict) or chains.keys() != pairs.keys():
            raise ValueError("inconsistent Boltz chain identities")
        for score in chains.values():
            _number(score, 1)
    return [[row[key] for key in pairs] for row in pairs.values()]


def _components(items):
    # Preserve repeated chains. A dimer must not compare equal to a monomer.
    if not 2 <= len(items) <= 1000 or any(
            not re.fullmatch(r"(?:protein:[1-9][0-9]{0,6}|ligand):[0-9a-f]{64}", item) for item in items):
        raise ValueError("expected a complete list of model or assay component digests")
    return sorted(items)


def _model(path, digest):
    """An unmodified AF Server protein job, or an independently prepared component inventory."""
    components = []
    if path.name.lower().removesuffix(".gz").endswith(".json"):
        raw = study_tables.read(path, 4 << 20)
        job = predicate_core._decode(raw)
        if (not isinstance(job, list) or len(job) != 1 or not isinstance(job[0], dict)
                or not isinstance(job[0].get("sequences"), list)):
            raise ValueError("expected one AlphaFold Server job")
        for entry in job[0]["sequences"]:
            chain = entry.get("proteinChain") if isinstance(entry, dict) else None
            if (not isinstance(chain, dict) or set(entry) != {"proteinChain"}
                    or set(chain) != {"sequence", "count"} or type(chain["count"]) is not int
                    or not 1 <= chain["count"] <= 1000 - len(components)
                    or not isinstance(chain["sequence"], str) or not re.fullmatch("[A-Z]+", chain["sequence"])):
                raise ValueError("use a reviewed inventory for modified or non-protein components")
            seq = chain["sequence"].encode("ascii")
            components.extend([f"protein:{len(seq)}:{sha256(seq).hexdigest()}"] * chain["count"])
        pin = sha256(raw).hexdigest()
    else:
        _, records = study_tables.table(path, ("component_id",))
        pin = None
        for _, row in records.values():
            if (set(row) != {"component_id", "summary_sha256", "job_sha256", "component"}
                    or row["summary_sha256"] != digest or not re.fullmatch("[a-f0-9]{64}", row["job_sha256"])
                    or pin is not None and pin != row["job_sha256"]):
                raise ValueError("component inventory must identify a single job and confidence summary")
            components.append(row["component"])
            pin = row["job_sha256"]
    return dict(job_sha256=pin, components=_components(components))


def _binding(path, digest, model, cutoff):
    """Only identified, measured Kd observations enter the replicate agreement check."""
    _, rows = study_tables.table(path, ("assay_id",))
    evidence, values = [], []
    required = {"assay_id", "summary_sha256", "unit", "relation", "kd"}
    optional = {"endpoint", "components", "job_sha256", "identity", "reference"}
    for line, row in rows.values():
        if (not required <= row.keys() <= required | optional or row.get("endpoint", "Kd") != "Kd"
                or row["summary_sha256"] != digest or row["unit"] not in _UNITS or row["relation"] != "="):
            raise ValueError("binding data require matching summary bytes, exact Kd and molar units")
        kd = predicate_core._cell(row["kd"], True, "kd")
        if kd is None or kd <= 0:
            raise ValueError("invalid Kd")
        nm = kd * _UNITS[row["unit"]]
        if not math.isfinite(nm) or nm <= 0:
            raise ValueError("invalid Kd conversion")
        match = "missing_identity"
        if row.keys() & {"components", "job_sha256", "identity"}:
            if (not optional <= row.keys() or not row["reference"].strip()
                    or row["identity"] not in ("assayed", "reference")
                    or not re.fullmatch("[a-f0-9]{64}", row["job_sha256"])):
                raise ValueError("incomplete binding identity evidence")
            observed = _components(row["components"].split(","))
            if model is not None:
                if row["job_sha256"] != model["job_sha256"]:
                    raise ValueError("binding model digest mismatch")
                if observed != model["components"]:
                    match = "component_mismatch"
                elif row["identity"] == "reference":
                    match = "reference_only"
                else:
                    match = "matched"
                    evidence.append(nm <= cutoff)
        values.append(dict(line=line, kd_nm=nm, identity=match))
    if not evidence:
        return "undetermined", values
    return combine("merge", evidence).name, values


def run(path, sources, settings):
    raw = study_tables.read(path, 4 << 20)
    summary = predicate_core._decode(raw)
    if not isinstance(summary, dict) or "iptm" not in summary:
        raise ValueError("expected an AF3 or Boltz confidence summary with iptm")
    iptm = summary["iptm"]
    if iptm is not None:
        iptm = _number(iptm, 1)
    fields = {"iptm": iptm}
    pairs = _boltz_pairs(summary) if "pair_chains_iptm" in summary else summary.get("chain_pair_iptm")
    if pairs is not None and iptm is not None:
        fields["weakest_pair_iptm"] = _off_diagonal(pairs, 1, min)
        if "chain_pair_pae_min" in summary and (not isinstance(summary["chain_pair_pae_min"], list)
                                                or len(pairs) != len(summary["chain_pair_pae_min"])):
            raise ValueError("inconsistent chain counts")
    if "chain_pair_pae_min" in summary and iptm is not None:
        fields["worst_pair_min_pae_angstrom"] = _off_diagonal(summary["chain_pair_pae_min"], 1000, max)
    if "pae" in summary:
        fields["reported_pae_angstrom"] = _number(summary["pae"], 1000)
    if "plddt" in summary:
        fields["plddt_100"] = _number(summary["plddt"], 100)
    if "complex_plddt" in summary:
        if "plddt" in summary:
            raise ValueError("ambiguous pLDDT scale")
        fields["plddt_100"] = _number(summary["complex_plddt"], 1) * 100
    if "has_clash" in summary:
        if summary["has_clash"] not in (0, 1):
            raise ValueError("invalid clash flag")
        fields["clash"] = bool(summary["has_clash"])
    if "complex_ipde" in summary:
        fields["interface_pde"] = _number(summary["complex_ipde"], 1000)
    digest = sha256(raw).hexdigest()
    model = _model(sources["model"], digest) if "model" in sources else None
    if model is not None:
        for vector in (pairs, *(summary.get(k) for k in ("chain_pair_pae_min", "chain_iptm", "chain_ptm"))):
            if vector is not None and (not isinstance(vector, list) or len(vector) != len(model["components"])):
                raise ValueError("model and summary disagree about the number of components")
    if "pae" in sources:
        evidence = predicate_core._decode(study_tables.read(sources["pae"], 4 << 20))
        if evidence["summary_sha256"] != digest:
            raise ValueError("PAE summary digest mismatch")
        fields["bound_pae_angstrom"] = _number(evidence["interface_pae_angstrom"], 1000)
    pae = [v for k, v in fields.items() if k.endswith("pae_angstrom")]
    checks = dict(iptm=iptm >= settings["min_iptm"] if iptm is not None else None,
                  pae=max(pae) <= settings["max_pae"] if pae else None)
    if "clash" in fields:
        checks["no_clash"] = not fields["clash"]
    if "plddt_100" in fields:
        checks["plddt"] = fields["plddt_100"] >= settings["min_plddt"]
    if "weakest_pair_iptm" in fields:
        checks["pair_iptm"] = fields["weakest_pair_iptm"] >= settings["min_iptm"]
    confidence = combine("all", checks.values()).name
    binding, assays = (_binding(sources["binding"], digest, model, settings["max_kd_nm"])
                       if "binding" in sources else ("undetermined", []))
    return dict(status=combine("all", [confidence, binding]).name, confidence=confidence, binding=binding,
                checks=checks, metrics=fields, summary_sha256=digest, model=model, assays=assays)
