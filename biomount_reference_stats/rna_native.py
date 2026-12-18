"""Run the packaged R adapters only at import time, never on MCP reads."""

import csv
import hashlib
from importlib import resources
import math
from pathlib import Path
import shutil
import subprocess
import tempfile


def _script(mode):
    # A change to the Seurat reader must not invalidate a fitted bulk model, or vice versa.
    package = resources.files("biomount_reference_stats")
    adapter = "rna_seurat.R" if mode == "seurat" else "rna_native.R"
    return b"".join(package.joinpath(name).read_bytes().replace(b"\r\n", b"\n")
                    for name in ("rna_versions.R", adapter))


def run(root, mode, *args):
    binary = shutil.which("Rscript")
    if not binary:
        raise ValueError(f"{mode} requires Rscript on PATH")
    code = _script(mode)
    script = root / "adapter.R"
    script.write_bytes(code)
    try:
        proc = subprocess.run([binary, "--vanilla", str(script), mode, *args], cwd=root, stdin=subprocess.DEVNULL,
                              capture_output=True, timeout=1800, check=False)
    except subprocess.TimeoutExpired:
        raise ValueError(f"{mode} import timed out") from None
    if proc.returncode:
        # R tracebacks can contain sample labels and user paths.
        if args[0] == "version":
            raise ValueError(f"Rscript cannot load the requested Bioconductor package {mode}")
        if mode == "seurat":
            error = root / "seurat-error.txt"
            if error.exists():
                message = {
                    "missing_assay": "requested RNA assay is missing",
                    "missing_counts": "raw counts layer is missing or empty",
                    "split_counts": "a single raw counts layer is required, split layers are unsupported",
                    "cell_identity": "cell identifiers or ordering differ between counts and metadata",
                    "missing_fields": "one or more requested metadata fields are missing",
                    "invalid_counts": "counts must be finite nonnegative integers in the R integer range",
                }.get(error.read_bytes().strip().decode("ascii", errors="replace"))
                if message:
                    raise ValueError("Seurat import failed. " + message)
            raise ValueError("Seurat import failed. Check SeuratObject, a single RNA counts layer and metadata columns.")
        raise ValueError(f"{mode} model failed. Check raw counts, residual degrees of freedom and dispersion fit.")
    info = dict(csv.reader((root / "versions.tsv").read_text().splitlines(), delimiter="\t"))
    return {"packages": info, "script_sha256": hashlib.sha256(code).hexdigest()}


def environment(engine):
    with tempfile.TemporaryDirectory() as tmp:
        return run(Path(tmp), engine, "version")


def _number(raw):
    if not raw:
        return None
    v = float(raw)
    if not math.isfinite(v):
        raise ValueError("nonfinite model output")
    return v


def fit(used, features, design, rows, summary):
    libs = [r for arm in used for r in arm]
    eligible = []
    for row, (feature, _, _) in zip(rows, features):
        counts = [lib["counts"][feature] for lib in libs]
        if max(counts) > 2**31 - 1:
            raise ValueError("counts exceed native R integer range")
        if sum(counts) < design["min_total"]:
            row["status"] = "low_count"
        else:
            eligible.append((row, counts))
    engine = design["engine"]
    summary.update(method=engine)
    if not eligible:
        summary.update(status="no_eligible_genes")
        return summary, rows
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        with (root / "counts.tsv").open("w") as f:
            for _, values in eligible:
                f.write("\t".join(map(str, values)) + "\n")
        donors, batches = {}, {}
        with (root / "design.tsv").open("w") as f:
            f.write("arm\tdonor\tbatch\n")
            for r in libs:
                donor = donors.setdefault(r["donor_id"], len(donors))
                batch = batches.setdefault(r["batch"], len(batches))
                f.write(f'{int(r["condition"] == design["numerator"])}\t{donor}\t{batch}\n')
        actual = run(root, engine, "fit", "paired" if design["paired"] else "independent")
        if actual != design["runtime"]:
            raise ValueError("native RNA runtime changed during analysis")
        if (root / "blocked").exists():
            summary["status"] = (root / "blocked").read_text().strip()
            for row, _ in eligible:
                row["status"] = summary["status"]
            return summary, rows
        formula, fit_type, *factors = (root / "fit.txt").read_text().splitlines()
        if len(factors) != len(libs):
            raise ValueError("incomplete normalization results")
        summary.update(formula=formula, fit=fit_type, normalization_factors={
            r["library_id"]: _number(f) for r, f in zip(libs, factors)})
        result = list(csv.DictReader((root / "results.tsv").read_text().splitlines(), delimiter="\t"))
        if len(result) != len(eligible):
            raise ValueError("incomplete model results")
        for (row, _), observation in zip(eligible, result):
            values = {k: _number(v) for k, v in observation.items()}
            if any(values[k] is None for k in ("p_value", "q_value", "statistic", "log2_fold_change")):
                row["status"] = "model_not_tested"
                continue
            if not 0 <= values["p_value"] <= values["q_value"] <= 1:
                raise ValueError("invalid model probabilities")
            row.update(**values, status="tested")
            summary["tested"] += 1
    summary["status"] = "tested" if summary["tested"] else "no_eligible_genes"
    return summary, rows
