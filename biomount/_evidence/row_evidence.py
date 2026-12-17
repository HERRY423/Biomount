"""Citable rows in verified scientific tables, keyed by biological identity, never by offset."""

from collections import Counter, defaultdict
from collections.abc import Mapping
from functools import lru_cache
from importlib import import_module
import csv
import io
import math
import operator
import re

from . import execution
from .projects import json_bytes


# Rule parsing needs field names but not the statistical implementations.
# Only an actual keyed table selection resolves a producer's column definitions.
_LAYOUTS = {
    "rna.differential": ("differential.tsv", "rna_analysis.DIFF", ("cell_type", "feature_id")),
    "rna.gsea": ("gsea.tsv", "rna_gsea.FIELDS", ("cell_type", "pathway")),
    "rna.enrichment": ("enrichment.tsv", "rna_analysis.ORA", ("cell_type", "pathway", "direction")),
    "rna.sensitivity": ("stability.tsv", "rna_sensitivity.STABILITY", ("cell_type", "feature_id")),
    "rna.interactions": ("interactions.tsv", "rna_interaction.FIELDS", ("comparison", "feature_id")),
    "rna.interaction_gsea": ("interaction-gsea.tsv", "rna_interaction.PATHWAYS", ("comparison", "pathway")),
    "spatial.expression": ("genes.tsv", "spatial_analysis.GENE", ("feature_id",)),
    "spatial.regional_expression": ("expression.tsv", "spatial_analysis.GENE", ("region_id", "feature_id")),
    "spatial.registration": ("coordinates.tsv", "spatial_frames.COLUMNS", ("barcode",)),
}


class _Tables(Mapping):
    def __iter__(self):
        return iter(_LAYOUTS)

    def __len__(self):
        return len(_LAYOUTS)

    def __contains__(self, field):
        return field in _LAYOUTS

    @staticmethod
    @lru_cache(maxsize=len(_LAYOUTS))
    def __getitem__(field):
        table, source, keys = _LAYOUTS[field]
        module, attribute = source.split(".")
        producer = import_module("." + module, __package__)
        fields = getattr(producer, attribute)
        if field == "spatial.expression":
            fields = [*fields, *producer.MORAN]
        elif field == "spatial.regional_expression":
            fields = ["region_id", *fields]
        return table, fields, keys


TABLES = _Tables()
OPS = {"le": operator.le, "lt": operator.lt, "ge": operator.ge, "gt": operator.gt, "eq": operator.eq, "ne": operator.ne}


@lru_cache(maxsize=1)
def _spatial_types():
    from .spatial_analysis import STATS
    from .spatial_frames import COLUMNS
    return ({*STATS, "gene_umi", "detected", "n", "edges", "isolates"},
            {"moran_i", "pooled_cp10k", "detection_fraction", *COLUMNS[1:]})


def __getattr__(name):
    # Preserve direct access for callers inspecting the type sets.
    if name == "SPATIAL_INT":
        return _spatial_types()[0]
    if name == "SPATIAL_FLOAT":
        return _spatial_types()[1]
    raise AttributeError(name)


def selector(field, row, column=None, *, hashed=False):
    if field not in TABLES:
        raise ValueError("field has no keyed scientific table")
    _, columns, keys = TABLES[field]
    if hashed:
        if not isinstance(row, str) or not re.fullmatch("[0-9a-f]{64}", row):
            raise ValueError("invalid private row digest")
    elif (not isinstance(row, dict) or set(row) != set(keys)
          or not all(isinstance(v, str) and (v or k == "region_id") and v.isprintable() for k, v in row.items())):
        raise ValueError("expected exact row keys " + ", ".join(keys))
    if column is not None and (column not in columns or column in keys):
        raise ValueError("expected a measured column of the selected table")
    return {"field": field, "row_sha256" if hashed else "row": row, "column": column}


def from_path(path, row, column):
    base, _, name = path.rpartition("/")
    for field, (table, _, _) in _LAYOUTS.items():
        if table == name and base.startswith("transcriptome/" if field.startswith("rna.") else "spatial/"):
            return base + "/record.json", selector(field, row, column)
    raise ValueError("select a supported frozen TSV path with --row")


def predicate(rule):
    from .rna_tools import INTEGER, NUMBER
    if (not isinstance(rule, dict) or set(rule) != {"op", "value", "column"}
            or not isinstance(rule["op"], str) or rule["op"] not in OPS or not isinstance(rule["column"], str)):
        raise ValueError("expected a column, comparison op and value")
    col, target = rule["column"], rule["value"]
    integers, floats = _spatial_types()
    if col in INTEGER | NUMBER | integers | floats:
        if type(target) not in (float, int) or not math.isfinite(target):
            raise ValueError("predicate requires a finite number")
        if col in ("p_value", "q_value") and not 0 <= target <= 1:
            raise ValueError("probability threshold outside [0, 1]")
    elif rule["op"] not in ("eq", "ne") or not isinstance(target, str) or not target:
        raise ValueError("text fields allow only eq and ne on nonempty values")
    return rule


def _typed(raw, is_rna):
    if is_rna:
        from .rna_tools import _typed as rna_row
        row = rna_row(raw)
    else:
        integers, floats = _spatial_types()
        row = {k: None if not v else int(v) if k in integers else float(v) if k in floats else v
               for k, v in raw.items()}
    if any(isinstance(v, float) and not math.isfinite(v) for v in row.values()):
        raise ValueError("non-finite value in evidence table")
    return row


def _read(snapshot, path, record, name, fields):
    table = path.rpartition("/")[0] + "/" + name
    if table not in snapshot.files or record["tables_sha256"].get(name) != snapshot.files[table]["sha256"]:
        raise ValueError("incomplete or inconsistent evidence table")
    raw = snapshot.read(table)[1]
    stream = io.StringIO(raw.decode())
    if path.startswith("spatial/"):
        rows = csv.reader(stream, delimiter="\t", strict=True)
    else:
        rows = (line.rstrip("\n").split("\t") for line in stream)
    if not raw.endswith(b"\n") or next(rows, []) != fields:
        raise ValueError("incomplete table or unrecognized schema")
    for values in rows:
        if len(values) != len(fields):
            raise ValueError("incomplete evidence row")
        yield dict(zip(fields, values))


def _axes(snapshot, path, record, field, keys):
    """Validate every represented key, including rows outside the selection, without a Cartesian product."""
    def keys_from(name, fields):
        seen = set()
        for row in _read(snapshot, path, record, name, fields):
            key = row[fields[0]]
            if key in seen or not key and fields[0] != "region_id":
                raise ValueError("duplicate or missing key in supporting table")
            seen.add(key)
        return seen

    if "barcode" in keys:
        # Registration is independently checked against every native barcode on snapshot verification.
        return {}, record["total_spots"]
    if field.startswith("spatial."):
        axes = {"feature_id": {r["id"] for r in record["expression"]["features"]}}
        if "region_id" in keys:
            from .spatial_analysis import STATS
            axes["region_id"] = keys_from("regions.tsv", ["region_id", *STATS, "median_umi", "median_detected_genes"])
    else:
        axes = {keys[0]: record[field[4:]]["groups"].keys()}
        if "feature_id" in keys:
            axes["feature_id"] = keys_from("features.tsv", ["feature_id", "symbol", "gene_id"])
            if len(axes["feature_id"]) != record["expression"]["features"]:
                raise ValueError("incomplete feature identifiers")
        else:
            axes["pathway"] = keys_from("gene_sets.tsv", ["pathway", "member_ids"])
            if len(axes["pathway"]) != record["gene_sets"]["count"]:
                raise ValueError("incomplete pathway identifiers")
            if "direction" in keys:
                axes["direction"] = {"up", "down"}
    return axes, math.prod(map(len, axes.values()))


def _check_adjustment(families):
    """Check each advertised BH family independently of TSV order and R's decimal output precision."""
    for probabilities in families.values():
        q = 1.0
        n = len(probabilities)
        for i, (p, observed) in enumerate(sorted(probabilities, reverse=True)):
            q = min(q, p * n / (n - i))
            if not math.isclose(q, observed, rel_tol=1e-12):
                raise ValueError("inconsistent BH adjustment in tested family")


def _context(snapshot, path, record, field, key):
    if field == "spatial.registration":
        return [record["section_identity"], record["frame"], record["registration"]]
    if field.startswith("spatial."):
        names = ["section_identity", "reference", "frame", "geometry_sha256", "tissue_mask_sha256", "pipeline_version"]
        if field == "spatial.regional_expression":
            names.append("regions")
        else:
            names.append("neighborhood")
        return [record.get(n) for n in names]
    kind = field[4:]
    pair = "comparison" in key
    cell = key["comparison"] if pair else key["cell_type"]
    group = record["interactions" if pair else "differential"]["groups"][cell]
    context = [record["study_identity"], record["reference"], record["assay"], record["design"],
               group["inputs_sha256"], record["mapping"]]
    if kind == "sensitivity":
        return [*context, record[kind]["groups"][cell]["inputs_sha256"]]
    if kind in ("differential", "interactions"):
        return context
    matches = [r["member_ids"] for r in _read(snapshot, path, record, "gene_sets.tsv", ["pathway", "member_ids"])
               if r["pathway"] == key["pathway"]]
    if len(matches) != 1 or not matches[0]:
        raise ValueError("missing or ambiguous pathway")
    context.extend([record["gene_sets"]["name"], sorted(matches[0].split(";"))])
    if kind in ("gsea", "interaction_gsea"):
        context.extend([record[kind]["settings"], record[kind]["groups"][cell]["ranks_sha256"]])
    else:
        fields = ["cell_type", "gene_id", "eligible", "selected_direction"]
        context.extend([{k: v for k, v in record["selection"].items() if k != "selected_sha256"},
                        sorted((r["gene_id"], r["selected_direction"]) for r in _read(
                            snapshot, path, record, "background.tsv", fields)
                               if r["cell_type"] == cell and r["eligible"] == "1")])
    return context


def resolve(snapshot, path, record, chosen):
    field = chosen["field"]
    expected = selector(field, chosen.get("row", chosen.get("row_sha256")), chosen["column"],
                        hashed="row_sha256" in chosen)
    if expected != chosen:
        raise ValueError("unexpected row selector fields")
    name, fields, keys = TABLES[field]
    is_rna = field.startswith("rna.")
    if not path.startswith("transcriptome/" if is_rna else "spatial/"):
        raise ValueError("field and table type differ")
    target = chosen.get("row")
    axes, total_rows = _axes(snapshot, path, record, field, keys)
    probabilities = defaultdict(list)
    seen, counts, tested, family = set(), Counter(), Counter(), {}
    selected = key = None
    for raw in _read(snapshot, path, record, name, fields):
        identify = tuple(raw[k] for k in keys)
        if identify in seen or any(not raw[k] and k != "region_id" for k in keys):
            raise ValueError("missing or duplicate biological row key")
        if any(raw[k] not in values for k, values in axes.items()):
            raise ValueError("unexpected biological row key")
        seen.add(identify)
        if target is None and execution.digest(dict(zip(keys, identify))) == chosen["row_sha256"]:
            target = dict(zip(keys, identify))
        if is_rna:
            cell = raw[keys[0]]
            counts[cell] += 1
            if raw["status"] == "tested":
                tested[cell] += 1
            if raw["status"] == "tested" and field != "rna.sensitivity":
                p, q = float(raw["p_value"]), float(raw["q_value"])
                if not (0 <= p <= q <= 1):
                    raise ValueError("invalid probability in tested family")
                family[identify] = p
                probabilities[None if "comparison" in keys else cell].append((p, q))
            elif field != "rna.sensitivity" and (raw["p_value"] or raw["q_value"]):
                raise ValueError("untested row has a probability")
        if target and all(target[k] == raw[k] for k in keys):
            selected, key = _typed(raw, is_rna), target
    if selected is None:
        raise ValueError("selected row missing from the table")
    if len(seen) != total_rows:
        raise ValueError("incomplete scientific table or statistical family")
    if is_rna:
        info = record[field[4:]]
        if (counts.keys() != info["groups"].keys() or sum(tested.values()) != info["tested"]
                or any(tested[c] != g["tested"] for c, g in info["groups"].items())):
            raise ValueError("incomplete scientific table or statistical family")
        _check_adjustment(probabilities)
    column = chosen["column"]
    context = _context(snapshot, path, record, field, key)
    family = sorted((k, v) for k, v in family.items() if "comparison" in key or k[0] == key.get("cell_type"))
    if field == "rna.sensitivity":
        family = [fit["results_sha256"] for fit in info["groups"][key["cell_type"]]["fits"]]
    evidence = {"table": name, "table_sha256": record["tables_sha256"][name],
                "schema_sha256": execution.digest(fields), "row_sha256": execution.digest(selected),
                "context_sha256": execution.digest(context), "family_sha256": execution.digest(family),
                "family_size": len(family)}
    return {"identity": key, "row": selected, "value": selected[column] if column else selected, "evidence": evidence}


def public_selector(chosen, private):
    if private and "row" in chosen:
        return selector(chosen["field"], execution.digest(chosen["row"]), chosen["column"], hashed=True)
    return chosen


def read(snapshot, path, record, chosen, private):
    selected = resolve(snapshot, path, record, chosen)
    return {"selector": public_selector(chosen, private), **selected["evidence"]}, json_bytes(selected["value"])


def decision(selection, rule):
    row, value = selection["row"], selection["value"]
    if (("cell_type" in row or "comparison" in row) and row.get("status") != "tested") or value is None:
        raise ValueError("untested or undefined observation")
    if rule:
        value = OPS[rule["op"]](value, rule["value"])
    return execution.digest([selection["identity"], selection["evidence"]["context_sha256"], rule, value]), value


def assess(result, before, after, chosen, rule, private):
    old, left = decision(before, rule)
    new, right = decision(after, rule)
    change = "reuse" if old == new else "rerun"
    family_changed = before["evidence"]["family_sha256"] != after["evidence"]["family_sha256"]
    same_context = before["evidence"]["context_sha256"] == after["evidence"]["context_sha256"]
    details = {"selector": public_selector(chosen, private), "selection_sha256": new,
               "baseline_evidence": before["evidence"], "current_evidence": after["evidence"],
               "family_changed": family_changed, "context_changed": not same_context}
    if not private:
        details.update(before=before["value"], after=after["value"])
        if rule:
            details.update(predicate=rule, baseline_pass=left, current_pass=right)
    if not same_context:
        reason = "selected hypothesis or analysis inputs changed"
    elif rule:
        reason = "predicate changed" if left != right else "predicate unchanged"
    elif family_changed and before["row"].get("p_value") == after["row"].get("p_value") and (
            before["row"].get("q_value") != after["row"].get("q_value")):
        reason = "BH family changed, raw p unchanged and adjusted q changed"
    else:
        reason = "selected value unchanged" if change == "reuse" else "selected value changed"
    return {**result, **details, "action": change, "reason": reason}


def selection_for(dep, cited=None):
    """A rule may narrow a delivered whole row, never move to an undelivered column."""
    if dep.keys() & {"stratum", "pointer", "cell_type", "pathway", "material_only", "value_only"}:
        raise ValueError("use only one table selector")
    rule = predicate(dep["predicate"]) if "predicate" in dep else None
    if "column" in dep and (rule or not isinstance(dep["column"], str)):
        raise ValueError("choose one numeric/text predicate or one raw column")
    column = rule["column"] if rule else dep.get("column")
    if cited is not None:
        if ("row" in dep or cited["field"] != dep["field"] or
                (column and cited["column"] is not None and column != cited["column"])):
            raise ValueError("dependency differs from the cited table or column")
        return selector(dep["field"], cited.get("row", cited.get("row_sha256")), column or cited["column"],
                        hashed="row_sha256" in cited)
    return selector(dep["field"], dep.get("row"), column)


def extract(current, path, record, dep, private):
    path = current.evidence_path(path)
    if path is None:
        raise ValueError("ambiguous or absent table source")
    selection = resolve(current, path, record, dep["selector"])
    if selection["evidence"] != dep["current_evidence"]:
        raise ValueError("selected table observation differs from the plan")
    if private:
        return "recorded"
    observed, _ = decision(selection, dep.get("predicate"))
    if observed != dep["selection_sha256"]:
        raise ValueError("selected decision differs from the plan")
    return selection["value"]
