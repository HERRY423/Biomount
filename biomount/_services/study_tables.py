"""Read local research tables with the same identities and missing-value checks as sessions."""

from collections import Counter
import csv
import gzip
import hashlib
import io
import re

from . import methodology, observed_facts, predicate_core
from .local import _stamp

MAX_TABLE = 128 << 20


def read(path, limit=MAX_TABLE):
    if path.is_symlink() or not path.is_file():
        raise ValueError("supply a regular local file")
    before = _stamp(path)
    with (gzip.open if path.suffix == ".gz" else open)(path, "rb") as f:
        data = f.read(limit + 1)
    if not data or len(data) > limit or before != _stamp(path):
        raise ValueError("input empty, changing or over the decoded size limit")
    return data


def table(path, keys):
    raw = read(path)
    delim = "," if path.name.lower().removesuffix(".gz").endswith(".csv") else "\t"
    header = next(csv.reader(io.StringIO(raw.decode("utf-8-sig")), delimiter=delim, strict=True), [])
    key = next((k for k in keys if k in header), None)
    if not key:
        raise ValueError("missing identifier column, expected " + " or ".join(keys))
    _, rows = observed_facts.table(raw, dict(key=key, where={}, identity=[], delimiter=delim, check_bh=False))
    if not rows:
        raise ValueError("no observations")
    return hashlib.sha256(raw).hexdigest(), rows


def _diagnostics(path, digest, rows):
    """Check both DESeq2 ablations against every row of the exact unmodified export."""
    pin, comparisons = table(path, ("gene_id",))
    fields = {"gene_id", "table_sha256", "deseq2_version", "baseMean", "pvalue", "padj", "pvalue_no_cook",
              "padj_no_filter", "max_cook", "cook_cutoff", "filter_threshold"}
    first = next(iter(comparisons.values()))[1]
    if comparisons.keys() != rows.keys() or first.keys() != fields:
        raise ValueError("diagnostics need one comparison per result and all diagnostic columns")
    version = first["deseq2_version"]
    if not re.fullmatch(r"[0-9]{1,3}(?:\.[0-9]{1,4}){2,3}", version):
        raise ValueError("invalid diagnostic DESeq2 version")
    number = predicate_core._cell
    cutoff = number(first["cook_cutoff"], True, "cook_cutoff")
    threshold = number(first["filter_threshold"], True, "filter_threshold")
    if cutoff is None or cutoff <= 0 or threshold is None or threshold < 0:
        raise ValueError("invalid diagnostic thresholds")
    # nf-core prints baseMean to eight places and may trim trailing
    # zeroes. For probabilities use the precision of the whole column.
    precise = {name: methodology._precision(number(r.get(name, ""), True, name) or 0. for _, r in rows.values())
               for name in ("pvalue", "padj")}
    ablations, unfiltered, original = {}, [], []
    for key, (line, d) in comparisons.items():
        row = rows[key][1]
        if (d["table_sha256"] != digest or d["deseq2_version"] != version
                or d["cook_cutoff"] != first["cook_cutoff"] or d["filter_threshold"] != first["filter_threshold"]):
            raise ValueError("diagnostics refer to a different table or analysis")
        for name in ("baseMean", "pvalue", "padj"):
            value = number(row.get(name, ""), True, name)
            ref = number(d[name], True, name)
            if value is None or ref is None:
                if name == "baseMean" or value != ref:
                    raise ValueError("diagnostic missingness disagrees with the table")
                continue
            tolerance = 5e-9 if name == "baseMean" else methodology._rounding(ref, precise[name])
            if (ref < 0 or (value == 0) != (ref == 0)
                    or abs(value - ref) > tolerance + 1e-12 * max(value, ref)):
                raise ValueError("diagnostics differ beyond printed precision")
        p, q = methodology.probabilities(d)
        restored_p = number(d["pvalue_no_cook"], True, "pvalue")
        restored_q = number(d["padj_no_filter"], True, "padj")
        distance = number(d["max_cook"], True, "max_cook")
        mean = number(d["baseMean"], True, "baseMean")
        if (distance is not None and distance < 0 or p is None and q is not None
                or (p is None) != (restored_q is None)
                or p is not None and (restored_p != p or (q is None) != (mean < threshold))):
            raise ValueError("inconsistent DESeq2 comparison")
        if p is not None:
            unfiltered.append((p, restored_q))
        if q is not None:
            original.append((p, q))
        if p is None and restored_p is not None:
            if distance is None or distance <= cutoff or mean == 0:
                raise ValueError("restored probability without a qualifying Cook distance")
            ablations[key] = dict(reason="cook_outlier_replayed", diagnostic_line=line,
                                  max_cook=distance, cook_cutoff=cutoff, pvalue_no_cook=restored_p)
        elif q is None and restored_q is not None:
            ablations[key] = dict(reason="independent_filter_replayed", diagnostic_line=line,
                                  base_mean=mean, filter_threshold=threshold, padj_no_filter=restored_q)
    for tests in (original, unfiltered):
        if tests:
            methodology.adjustment(tests)
    return ablations, dict(decoded_sha256=pin, deseq2_version=version, rows=len(rows), cook_cutoff=cutoff,
                           filter_threshold=threshold, tested_no_filter=len(unfiltered))


def de(path, *, family=None, diagnostics=None, alpha=.05, min_effect=0.):
    """Audit the observed BH universe, optionally against a separate complete row inventory."""
    digest, rows = table(path, ("gene_id", "gene", "gene_name", "feature_id", "Geneid"))
    if family is not None:
        identifiers = read(family).decode("utf-8-sig").splitlines()
        if len(identifiers) != len(set(identifiers)) or set(identifiers) != rows.keys():
            raise ValueError("DE table differs from the independent family inventory")
    evidence, meta = _diagnostics(diagnostics, digest, rows) if diagnostics is not None else ({}, None)
    excluded, pairs, unresolved = {}, [], False
    directions = Counter()
    for key, (line, row) in rows.items():
        p, q = methodology.probabilities(row)
        reason = methodology.missing_reason(row, p, q)
        if "baseMean" in row:
            mean = predicate_core._cell(row["baseMean"], True, "baseMean")
            if mean is not None and (mean < 0 or mean == 0 and (p is not None or reason == "cook_outlier_reported")):
                raise ValueError("invalid or inconsistent mean count")
        if key in evidence:
            proof = evidence[key]
            cook = proof["reason"] == "cook_outlier_replayed"
            flags = (("cook_outlier", "cooksOutlier") if cook else
                     ("independent_filter", "independentFilteringExcluded"))
            if any(row.get(name, "").strip().lower() in ("no", "false", "0") for name in flags):
                raise ValueError("reported flags disagree with diagnostic comparisons")
            excluded[key] = dict(line=line, **proof)
            continue
        if meta and reason in ("cook_outlier_reported", "independent_filter_reported"):
            raise ValueError("reported exclusion did not reproduce")
        if reason:
            excluded[key] = dict(line=line, reason=reason)
            unresolved |= reason == "adjusted_missing_unexplained"
            continue
        if p > q:
            raise ValueError("adjusted probability below raw p-value")
        pairs.append((p, q))
        if "log2FoldChange" in row:
            effect = predicate_core._cell(row["log2FoldChange"], True, "log2FoldChange")
            if effect is not None and q < alpha and effect and abs(effect) >= min_effect:
                directions["positive" if effect > 0 else "negative"] += 1
    checked = bool(pairs) and not unresolved
    precision = list(methodology.adjustment(pairs)) if checked else None
    return dict(decoded_sha256=digest, total=len(rows), tested=len(pairs), bh_valid=True if checked else None,
                family="inventory_matched" if family else "observed_rows", precision=precision,
                missing=dict(Counter(v["reason"] for v in excluded.values())),
                directions=dict(directions) if checked else None,
                excluded=excluded, **({"diagnostics": meta} if meta else {}))


def design(path, settings, samples=None):
    donor, condition = settings["donor"], settings["condition"]
    if any(k.casefold() in ("", "cell_id", "barcode", "_index") for k in (donor, condition)):
        raise ValueError("do not use a cell identity as the experimental unit")
    if path.suffix == ".h5ad":
        from .selected_reader import _annotations, _obs_fields, _var
        if any(k in ("", ".", "..", "_index") or "/" in k for k in (donor, condition)):
            raise ValueError("choose two direct observation fields")
        if donor == condition:
            raise ValueError("choose distinct donor and condition fields")
        labels = {donor, condition}
        with _var(path, "obs") as (obs, _):
            available = _obs_fields(obs)
        missing = labels - available
        wanted = labels & available
        if samples is not None and ("sample" not in available or "sample" in labels):
            raise ValueError("need sample identifiers and separate experimental labels")
        if samples is not None or missing and "sample" in available:
            wanted.add("sample")
        sheet = table(samples, ("sample",))[1] if samples is not None else None
        stream = _annotations(path, "_index", None, wanted | {"_index"}, axis="obs")
        fields = next(stream)
        rows, observed = {}, set()
        for i, values in enumerate(stream, 1):
            record = dict(zip(fields, values))
            key = record["_index"]
            if not key or key in rows or key == "NA" or i > 1_000_000:
                raise ValueError("invalid or duplicate cell identity or too many cells")
            if "sample" in wanted:
                sample = predicate_core._cell(record["sample"], False, "sample")
                if not sample or "," in sample or sample != sample.strip():
                    raise ValueError("ambiguous observation sample")
                observed.add(sample)
                if sheet is not None:
                    if sample not in sheet:
                        raise ValueError("unmatched observation sample")
                    row = sheet[sample][1]
                    for k in labels:
                        if k not in row or k in record and row[k] != record[k]:
                            raise ValueError("sample sheet disagrees with observations or lacks design fields")
                        record[k] = row[k]
            rows[key] = (i, record)
        if not rows or sheet is not None and observed != sheet.keys():
            raise ValueError("empty observations or incomplete sample join")
        if missing and sheet is None:
            return dict(check="replication", passed=None, reasons=["missing_design_labels"],
                        missing=sorted(missing), cells=len(rows), samples=len(observed) or None,
                        model=settings["model"])
    else:
        if samples is not None:
            raise ValueError("a sample sheet join requires an H5AD design")
        _, rows = table(path, ("cell_id", "barcode", "sample_id", "sample", "library_id"))
    # nf-core/scrnaseq joins repeated sample metadata using commas. A list of
    # donor IDs cannot establish the biological unit of the individual cell.
    for _, row in rows.values():
        for name in (donor, condition):
            label = row.get(name, "")
            if "," in label or label != label.strip() or not label or label.casefold() in ("none", "null", "nan"):
                raise ValueError("missing or ambiguous donor or condition label")
    result = methodology.replication(rows, donor=donor, condition=condition, model=settings["model"])
    if result["passed"] and result["repeated_rows"] and settings["model"] == "donor_blocked":
        # A connected donor + condition design can still have many cells per
        # donor and condition. Blocking alone says nothing about those residuals.
        result.update(passed=None, reasons=["within_unit_replication_unverified"])
    if path.suffix == ".h5ad":
        result["cells"] = len(rows)
        if samples is not None:
            result["samples"] = len(observed)
    return result


def review(path, sources, settings):
    from .belnap import combine
    if path.suffix == ".h5ad":
        if set(sources) - {"samples"}:
            raise ValueError("a standalone H5AD design accepts only an optional sample sheet")
        replication = design(path, settings, sources.get("samples"))
        checks = dict(adjustment=None, family_inventory=None, replication=replication["passed"])
        return dict(design_only=True, replication=replication, checks=checks,
                    status=combine("all", checks.values()).name)
    result = de(path, family=sources.get("family"), diagnostics=sources.get("diagnostics"),
                alpha=settings["alpha"], min_effect=settings["min_effect"])
    checks = {"adjustment": result["bh_valid"],
              "family_inventory": True if "family" in sources else None}
    if "samples" in sources and "design" not in sources:
        raise ValueError("supply the H5AD design when joining a sample sheet")
    if "design" in sources:
        result["replication"] = design(sources["design"], settings, sources.get("samples"))
        checks["replication"] = result["replication"]["passed"]
    elif settings["require_design"]:
        checks["replication"] = None
    if "raw_and_adjusted_missing" in result["missing"]:
        checks["missing_causes"] = None
    return dict(result, checks=checks, status=combine("all", checks.values()).name)
