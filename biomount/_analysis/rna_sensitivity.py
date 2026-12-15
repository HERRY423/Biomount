"""Opt-in, donor-level sensitivity analyses. Keep individual fits and missing tests visible."""

from collections import Counter
from importlib import resources
import io
import math

from . import execution, rna_stats
from .local.rna import _design, _fields, _settings

METHOD = ["cell_type", "engine", "feature_id", "symbol", "gene_id", "n_numerator", "n_denominator",
          "status", "effect_scale", "effect", "se", "statistic", "p_value", "q_value", "passes"]
OMISSION = ["omitted_donor", *METHOD]
STABILITY = ["cell_type", "feature_id", "symbol", "gene_id", "status", "primary_effect", "primary_q",
             "full_tested", "full_passes", "fits", "tested", "same_sign", "passes", "shared_significant",
             "all_tested", "direction_retained", "significance_retained"]
TABLES = {"methods.tsv": METHOD, "leave-one-out.tsv": OMISSION, "stability.tsv": STABILITY}


def configure(spec, record, samples):
    params = _fields(spec["sensitivity"], (), ("methods", "leave_one_donor_out", "max_q"))
    if not record["design"]:
        raise ValueError("sensitivity requires a contrast")
    primary = record["design"].get("engine", "permutation")
    methods = params.get("methods", [primary])
    leave = params.get("leave_one_donor_out", False)
    if (not isinstance(methods, list) or not methods or not all(m in ("permutation", "DESeq2", "edgeR") for m in methods)
            or len(set(methods)) != len(methods) or type(leave) is not bool):
        raise ValueError("specify unique sensitivity methods and a boolean leave_one_donor_out")
    methods = [primary] + sorted(set(methods) - {primary})
    if len(methods) == 1 and not leave:
        raise ValueError("sensitivity requires another method or leave_one_donor_out")
    limit = _settings({"max_q": params.get("max_q", 0.05)}, {"max_q": 0.05})
    designs = {primary: record["design"]}
    for engine in methods[1:]:
        designs[engine] = _design({**spec["contrast"], "engine": engine}, samples)
    record["sensitivity"] = {"settings": {"methods": methods, "leave_one_donor_out": leave, **limit},
                             "designs": designs, "groups": {}, "unit": "donor",
                             "correction": "BH separately within each method, omission and cell type"}


def _omissions(group, design):
    arms = [{r["donor_id"] for r in group if r["condition"] == side and r["status"] == "ok"}
            for side in (design["numerator"], design["denominator"])]
    return sorted(arms[0] & arms[1] if design["paired"] else arms[0] | arms[1])


def _sign(value):
    return (value > 0) - (value < 0)


class Sensitivity:
    """Retain O(features) counters between fits. Never pool p values or average unlike effects."""

    def __init__(self, record, features, reuse):
        from .rna_analysis import _model_context
        self.info = record["sensitivity"]
        self.features, self.reuse = features, reuse
        self.options = self.info["settings"]
        self.code = resources.files("biomount").joinpath("_analysis").joinpath("rna_sensitivity.py").read_text(encoding="utf-8")
        context = _model_context(record, record["qc"]["thresholds"], features)
        self.fit_context = execution.digest([self.code, context, features])
        self.tables = {k: io.StringIO() for k in TABLES}
        for k, columns in TABLES.items():
            self.tables[k].write("\t".join(columns) + "\n")

    def _reuse(self, cell, key):
        if not self.reuse:
            return False
        old = self.reuse.old.get("sensitivity", {}).get("groups", {}).get(cell)
        if not old or old.get("inputs_sha256") != key:
            return False
        for k, columns in TABLES.items():
            for row in self.reuse.rows(k, "cell_type", cell):
                if list(row) != columns:
                    raise ValueError("invalid cached sensitivity table schema")
                self.tables[k].write("\t".join(row.values()) + "\n")
        self.info["groups"][cell] = old
        self.reuse.reused["sensitivity"] += 1
        return True

    def _previous_fit(self, cell, donor, engine, fingerprint):
        """An omitted donor's data and the reporting threshold are not inputs of the retained fit."""
        if not self.reuse:
            return None
        from .rna_tools import _typed
        group = self.reuse.old.get("sensitivity", {}).get("groups", {}).get(cell, {})
        prior = [fit for fit in group.get("fits", []) if fit.get("inputs_sha256") == fingerprint]
        if not prior:
            return None
        if len(prior) != 1 or (prior[0]["engine"], prior[0]["omitted_donor"]) != (engine, donor):
            raise ValueError("ambiguous cached sensitivity fit")
        table = "methods.tsv" if donor is None else "leave-one-out.tsv"
        columns, values = ("cell_type", "engine"), (cell, engine)
        if donor is not None:
            columns, values = (*columns, "omitted_donor"), (*values, donor)
        results = []
        scale = "delta_log2_cpm" if engine == "permutation" else "log2_fold_change"
        for raw in self.reuse.rows(table, columns, values):
            row = _typed(raw)
            if row["effect_scale"] != scale:
                raise ValueError("incorrect cached effect scale")
            row[scale] = row["effect"]
            results.append(row)
        self.reuse.reused_fits[engine] += 1
        return prior[0], results

    def add(self, cell, group, primary, rows):
        key = execution.digest([self.code, primary, self.options, self.info["designs"]])
        if self._reuse(cell, key):
            return
        from .rna_analysis import _records, _sha, _table, DIFF
        methods = self.options["methods"]
        designs = self.info["designs"]
        omit = _omissions(group, designs[methods[0]]) if self.options["leave_one_donor_out"] else []
        main = {r["feature_id"]: r for r in rows}
        tested, same, passes, full_tested, full_passes = (Counter() for _ in range(5))
        fits = []
        stamps = [(r["donor_id"], execution.digest({k: v for k, v in r.items() if k != "cell_fraction"}))
                  for r in group]
        for donor in [None, *omit]:
            libraries = [r for r in group if r["donor_id"] != donor]
            for method in methods:
                fingerprint = execution.digest([self.fit_context, cell, method, donor, designs[method],
                                                [sha for k, sha in stamps if k != donor]])
                previous = None
                if donor is None and method == methods[0]:
                    summary, results = primary, rows
                else:
                    previous = self._previous_fit(cell, donor, method, fingerprint)
                    if previous:
                        fit, results = previous
                        summary = fit["summary"]
                    else:
                        summary, results = rna_stats.differential(libraries, self.features, designs[method], cell_type=cell)
                scale = "delta_log2_cpm" if method == "permutation" else "log2_fold_change"
                destination = "methods.tsv" if donor is None else "leave-one-out.tsv"
                columns = TABLES[destination]
                output = self.tables[destination]
                for r in sorted(results, key=lambda r: r["feature_id"]):
                    feature = r["feature_id"]
                    effect = r.get(scale)
                    significant = None
                    if r["status"] == "tested":
                        if effect is None or not math.isfinite(effect) or r["q_value"] is None:
                            raise ValueError("invalid tested sensitivity result")
                        significant = int(r["q_value"] <= self.options["max_q"])
                        tested[feature] += 1
                        passes[feature] += significant
                        if main[feature]["status"] == "tested":
                            same[feature] += int(_sign(effect) == _sign(rna_stats.effect(main[feature])))
                        if donor is None:
                            full_tested[feature] += 1
                            full_passes[feature] += significant
                    values = {**r, "engine": method, "omitted_donor": donor, "effect": effect,
                              "effect_scale": scale, "passes": significant}
                    output.write("\t".join("" if values.get(k) is None else str(values[k]) for k in columns) + "\n")
                fit_hash = _sha(_records(DIFF, sorted(results, key=lambda r: (
                    r["q_value"] if r["q_value"] is not None else 2, r["feature_id"]))))
                if previous and fit_hash != fit["results_sha256"]:
                    raise ValueError("cached sensitivity fit differs from its verified summary")
                fits.append({"engine": method, "omitted_donor": donor, "summary": summary,
                             "inputs_sha256": fingerprint, "results_sha256": fit_hash})

        n, m = len(fits), len(methods)
        stats = Counter(common_tested=0, union_significant=0, shared_significant=0, shared_all_tested=0,
                        shared_direction_retained=0, shared_significance_retained=0, all_tested=0)

        def stability():
            for f, symbol, gene in self.features:
                reference = main[f]
                effect = rna_stats.effect(reference) if reference["status"] == "tested" else None
                shared = full_passes[f] == m
                complete = tested[f] == n
                consistent = complete and same[f] == n
                significant = complete and passes[f] == n
                stats.update(common_tested=int(full_tested[f] == m), union_significant=int(full_passes[f] > 0),
                             shared_significant=int(shared), shared_all_tested=int(shared and complete),
                             shared_direction_retained=int(shared and consistent),
                             shared_significance_retained=int(shared and significant), all_tested=int(complete))
                yield (cell, f, symbol, gene, "tested" if complete else "incomplete" if tested[f] else "untested",
                       effect, reference["q_value"], full_tested[f], full_passes[f], n, tested[f], same[f], passes[f],
                       int(shared), int(complete), int(consistent) if complete else None, int(significant) if complete else None)

        self.tables["stability.tsv"].write(_table(STABILITY, stability()).partition("\n")[2])
        self.info["groups"][cell] = {"inputs_sha256": key, "fits": fits, **dict(stats), "tested": stats["all_tested"],
                                    "status": "tested" if stats["all_tested"] else "no_common_coverage",
                                    "results_sha256": execution.digest([r["results_sha256"] for r in fits])}

    def write(self, tables):
        from .rna_analysis import _sha
        for k, stream in self.tables.items():
            tables[k] = stream.getvalue()
        self.info["tested"] = sum(g["tested"] for g in self.info["groups"].values())
        self.info["tables_sha256"] = {k: _sha(tables[k]) for k in TABLES}
