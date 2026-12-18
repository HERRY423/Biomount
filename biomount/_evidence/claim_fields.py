"""Typed additions to the v2 evaluator. Never follow a pointer supplied by a rule."""

from collections import defaultdict
import re

from . import claims, observations, row_evidence
from .discovery import at
from .workspace import SIDES

COUNTS = {"gnomad.an", "gnomad.ac"}
FAF = "gnomad.faf95_popmax"
FREQUENCY_FIELDS = COUNTS | {FAF}
CONSTRAINT = {"constraint.LOEUF", "constraint.pLI", "constraint.mis_z"}
TX = set(observations.TRANSCRIPT_COLUMNS)
RETRACTION = "literature.retraction"
MANE = "mane.select"
DIRECT = CONSTRAINT | TX | {RETRACTION, MANE, "vep.consequence", "gene.symbol"}
TABLES = row_evidence.TABLES
OPS = {"eq": "==", "ne": "!=", "lt": "<", "le": "<=", "gt": ">", "ge": ">="}
ABS_FIELDS = {"rna.differential.log2fc", "rna.differential.delta_log2_cpm", "constraint.mis_z"}


def _valid(field, value):
    if field == RETRACTION:
        return type(value) is bool
    if field in CONSTRAINT:
        if not claims.VALID["rna.differential.log2fc"](value):
            return False
        return (field == "constraint.mis_z" or
                (value >= 0 and (field != "constraint.pLI" or value <= 1)))
    return isinstance(value, str) and 0 < len(value) <= 500 and value.isprintable()


def validate(term):
    if not isinstance(term, dict) or not isinstance(term.get("field"), str):
        raise ValueError("expected a typed observation")
    field, path = term["field"], term.get("record")
    if "transform" in term:
        if term["transform"] != "abs" or field not in ABS_FIELDS:
            raise ValueError("abs requires a signed effect or mis_z")
        term = {k: v for k, v in term.items() if k != "transform"}
    if field == "workflow.cell":
        target, op = term.get("value"), term.get("op")
        if (set(term) != {"field", "record", "key", "row_id", "column", "op", "value"}
                or path != "workflow/selection.json" or term["column"] == term["key"]
                or not all(isinstance(v, str) and v.isprintable() and 0 < len(v) <= 256 and
                           not set(v).intersection("⟦⟧|{}") for v in (term["key"], term["row_id"], term["column"]))
                or not isinstance(op, str) or op not in OPS.values()
                or not (claims.VALID["rna.differential.log2fc"](target)
                        or (op in ("==", "!=") and _valid(field, target)))):
            raise ValueError("expected a finite workflow threshold or literal equality")
        if term["column"] in ("pvalue", "padj", "q_value", "FDR", "AF") and not claims.VALID[claims.AF](target):
            raise ValueError("expected probability threshold")
    elif field in COUNTS:
        if ("template" in term or type(term.get("value")) is not int or not 0 <= term["value"] <= 2**53
                or term.get("op") == "in"):
            raise ValueError("expected a nonnegative count comparison")
        claims._validate({**term, "field": claims.AF, "value": 0})
    elif field == FAF:
        if "template" in term or term.get("stratum") not in ("exome", "genome"):
            raise ValueError("FAF95 requires a measured exome or genome stratum")
        claims._validate({**term, "field": claims.AF})
    elif field in TABLES:
        pattern = (r"transcriptome" if field.startswith("rna.") else r"spatial") + r"/[a-z0-9][a-z0-9-]{0,95}/record\.json"
        if (set(term) != {"record", "field", "row", "predicate"} or not isinstance(path, str)
                or not re.fullmatch(pattern, path)):
            raise ValueError("expected a keyed workflow table predicate with an explicit record")
        if type(term["predicate"]) is dict and type(term["predicate"].get("value")) is int:
            if abs(term["predicate"]["value"]) > 2**53:
                raise ValueError("table threshold outside exact integer range")
        row_evidence.selection_for(term)
    elif field in DIRECT:
        keys = {"record", "field", "op", "value"}
        if field in TX:
            keys.add("transcript")
            if not isinstance(term.get("transcript"), str) or not re.fullmatch(r"ENST[0-9]{11}", term["transcript"]):
                raise ValueError("expected a stable ENST identifier")
        if field == RETRACTION:
            keys.add("pmid")
            if not isinstance(term.get("pmid"), str) or not re.fullmatch("[1-9][0-9]{0,11}", term["pmid"]):
                raise ValueError("expected an explicit PMID as digits")
            pattern = (r"literature/[A-Za-z0-9][A-Za-z0-9_.-]{0,95}/network\.json|"
                       + rf"paper/{term['pmid']}/record\.json")
        else:
            pattern = claims.RECORD
        op = term.get("op")
        if (set(term) != keys or not isinstance(path, str) or not re.fullmatch(pattern, path)
                or ".." in path.split("/") or not isinstance(op, str)
                or op not in ("==", "!=", ">", ">=", "<", "<=")
                or (field not in CONSTRAINT and op not in ("==", "!=")) or not _valid(field, term["value"])):
            raise ValueError("invalid typed field comparison")
    else:
        claims._validate(term)


def truth(term, value):
    if term["field"] in TABLES:
        rule = term["predicate"]
        return claims.OPS[OPS[rule["op"]]](value, rule["value"])
    if "transform" in term:
        value = abs(value)
    return claims.OPS[term["op"]](value, term["value"])


def _missing(reason):
    return {"baseline": None, "current": None, "reason": reason}


class Comparison(claims._Comparison):
    def __init__(self, snaps, report):
        super().__init__(snaps, report)
        self.report = report
        self.extra = defaultdict(list)
        for number, item in enumerate(report["items"]):
            field, ref = item["evidence"], item["baseline_ref"]
            if not (field in TABLES or field in DIRECT) or not ref or not item["current_ref"]:
                continue
            path, record = self.resolve("baseline", ref)
            key = None
            if field in TX or field == RETRACTION:
                if not ref.get("pointer") or "source_sha256" in ref:
                    continue
                row = at(record, ref["pointer"])
                key = (str(row.get("pmid")) if field == RETRACTION else
                       observations.stable_id(row.get("transcript_id")))
            self.extra[path, field, key].append((number, item))

    def _frequency(self, term, claim):
        proof = super().observation({**term, "field": claims.AF}, claim)
        if proof.get("reason"):
            return proof
        item = self.report["items"][proof["drift_item"]]
        population = None
        for side in SIDES:
            path, record = self.resolve(side, item[side + "_ref"])
            obs = proof[side]
            base = obs["pointer"].rsplit("/", 1)[0]
            if term["field"] == FAF:
                stratum = at(record, base)
                faf = stratum.get("faf95")
                if (stratum.get("filters") != [] or not isinstance(faf, dict)
                        or not claims.VALID[claims.AF](faf.get("popmax"))
                        or not isinstance(faf.get("popmax_population"), str)
                        or not faf["popmax_population"].strip()):
                    return _missing("missing_or_filtered_faf95")
                if population is not None and population != faf["popmax_population"]:
                    return _missing("different_popmax_population")
                population = faf["popmax_population"]
                pointer = base + "/faf95/popmax"
            else:
                pointer = base + "/" + term["field"].split(".")[1]
            value, key = self.reads[side].measure(path, pointer, claim)
            obs.update(actual=value, pointer=pointer, af_receipt=obs["receipt"], receipt=key)
        return proof

    def _table(self, term, targets, claim):
        selected, result = {}, {}
        chosen = row_evidence.selection_for(term)
        for side, (path, record) in targets.items():
            try:
                row = row_evidence.resolve(self.reads[side].snapshot, path, record, chosen)
            except ValueError as exc:
                if str(exc) == "selected row missing from the table":
                    return _missing("missing_row")
                raise
            if row["value"] is None or (term["field"].startswith("rna.") and row["row"].get("status") != "tested"):
                return _missing("untested_or_undefined")
            if term["field"].startswith("rna."):
                design = record.get("design") or {}
                engine = design.get("engine", "permutation")
                if engine != "permutation":
                    runtime = design.get("runtime") or {}
                    if (engine not in ("DESeq2", "edgeR") or not runtime.get("packages", {}).get(engine)
                            or not re.fullmatch("[0-9a-f]{64}", str(runtime.get("script_sha256")))):
                        return _missing("missing_engine_provenance")
            selected[side] = row
        a, b = (selected[s] for s in SIDES)
        if a["row"].get("gene_id") != b["row"].get("gene_id"):
            return _missing("identity_changed")
        if a["evidence"]["context_sha256"] != b["evidence"]["context_sha256"]:
            return _missing("analysis_context_changed")
        for side, (path, _) in targets.items():
            row = selected[side]
            table = path.rsplit("/", 1)[0] + "/" + row["evidence"]["table"]
            value, receipt = self.reads[side].measure(table, None, claim, row=term["row"], column=chosen["column"])
            if value != row["value"]:
                raise ValueError("table changed during delivery")
            result[side] = {"actual": value, "receipt": receipt, **row["evidence"]}
        return result

    def observation(self, term, claim):
        field = term["field"]
        if field == "workflow.cell":
            result = {}
            for side, reads in self.reads.items():
                record = getattr(reads.snapshot, "artifact", None)
                if not record or (term["key"], term["row_id"]) != (record["key"], record["row"]):
                    return _missing("missing_workflow_row")
                name = term["column"]
                if record["cells"].get(name) is None:
                    return _missing("missing_workflow_cell")
                pointer = "/cells/" + name.replace("~", "~0").replace("/", "~1")
                value, receipt = reads.measure(term["record"], pointer, claim)
                result[side] = {"actual": value, "receipt": receipt, "pointer": pointer,
                                "table_sha256": record["table_sha256"], "row_sha256": record["row_sha256"]}
            return result
        if field in FREQUENCY_FIELDS:
            return self._frequency(term, claim)
        if field not in TABLES and field not in DIRECT:
            return super().observation(term, claim)
        path = self.baseline.evidence_path(term["record"])
        key = term.get("pmid", term.get("transcript"))
        matches = self.extra.get((path, field, key), ())
        if len(matches) != 1:
            return _missing("ambiguous_field" if matches else "missing_field")
        number, item = matches[0]
        if item["status"] == "NOT_COMPARABLE":
            return _missing("not_comparable")
        targets = {s: self.resolve(s, item[s + "_ref"]) for s in SIDES}
        if field in TABLES:
            return {"drift_item": number, **self._table(term, targets, claim)}
        result = {"drift_item": number}
        for side, (path, record) in targets.items():
            if field == MANE:
                rows = (record.get("gene") or {}).get("mane") or []
                hits = [i for i, row in enumerate(rows) if
                        (row.get("type") or "").replace("_", " ").casefold() == "mane select"]
                if len(hits) != 1:
                    return _missing("missing_or_ambiguous_mane_select")
                pointer = f"/gene/mane/{hits[0]}/ensembl_transcript"
            else:
                pointer = observations.field_pointer(item, side, record)
                if not pointer:
                    return _missing("missing_field")
                if field == RETRACTION and str(at(record, item[side + "_ref"]["pointer"]).get("pmid")) != key:
                    return _missing("identity_changed")
            value, receipt = self.reads[side].measure(path, pointer, claim)
            if not _valid(field, value):
                return _missing("invalid_value")
            result[side] = {"actual": value, "receipt": receipt, "pointer": pointer}
        return result
