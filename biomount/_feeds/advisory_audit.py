"""Join imported evidence changes to one private, verified local baseline. Never activate a release."""

from collections import Counter, defaultdict
import gzip
import hashlib
import re
from urllib.parse import unquote

from . import advisory, claims, drift_compare, execution, impact, impact_report, workflow
from .drift_records import Side
from .drift_schema import RULES, settings
from .observations import ROW_COLUMNS
from .projects import json_bytes

GUARDS = ("clinvar.membership", "clinvar.variation_id")
MENTION = re.compile(
    r"(?<![A-Za-z0-9_])(?:VCV[0-9]{9,12}(?:\.[0-9]+)?|HGNC:[0-9]+|"
    r"PMID:\s*[0-9]+|ENSG[0-9]{11}(?:\.[0-9]+)?|ga4gh:VA\.[A-Za-z0-9_-]{32})(?![A-Za-z0-9_]|[.][0-9])"
)


_TRANSCRIPT = re.compile(r"(?<![\w.])(?:N[MR]_\d{1,15}|ENST\d{1,15})(?:\.\d{1,8})?(?!\w|\.\d)")
_DOI = re.compile(r"(?<![\w.])(?:doi:\s*|https://doi.org/)(10\.\d{4,9}/[-._;()/:a-z0-9+]{1,240})(?!\w)", re.I)

_BUILD = re.compile(
    r"(?<![a-z0-9])(?:grch(?:37|38)(?:\.p[0-9]+)?|hg19|hg38|b37|b38|hs37d5|hs38dh|"
    r"human_g1k_v37|assembly37|assembly38)(?![a-z0-9])", re.I)
_CONTIG = re.compile(r'(?:^|,)\s*([\w.]+)\s*=\s*("(?:[^"\\]|\\.)*"|[^,]*)')


def _vcf_build(line, selected, explicit):
    """Read declarations as text only. Never open paths or echo sample metadata."""
    from .reference import CONTIGS
    key, _, value = line.partition("=")
    builds = set()
    if key == "##contig":
        fields = {}
        if not (value.startswith("<") and value.endswith(">")):
            raise ValueError("invalid VCF contig declaration")
        for name, field in _CONTIG.findall(value[1:-1]):
            name = name.lower()
            if name in fields:
                raise ValueError("duplicate VCF contig assembly or attribute")
            fields[name] = field.strip().strip('"')
        chrom = fields.get("id", "").upper().removeprefix("CHR")
        # Truncated chromosomes in public test panels do not identify a build.
        if chrom.isdecimal() or chrom in ("X", "Y"):
            for build in ("GRCh37", "GRCh38"):
                contig = CONTIGS.get((build, chrom))
                if contig and fields.get("length") == str(contig.length):
                    builds.add(build)
        value = fields.get("assembly")
    if value is not None:
        tokens = _BUILD.findall(unquote(value).partition("?")[0].partition("#")[0])
        if not tokens and explicit:
            raise ValueError("unrecognized VCF assembly declaration")
        for token in tokens:
            builds.add("GRCh37" if token.lower() == "hg19" or "37" in token.split(".")[0] else "GRCh38")
    if selected:
        builds.add(selected)
    if len(builds) > 1:
        raise ValueError("VCF reference and contig declarations must agree with --assembly")
    return next(iter(builds), None)


def _references(path, vcf, checksum, resolver=None, *, public_delta=False):
    """Only explicit identifiers unless a local reference assembly was selected."""
    header = clinvar = False
    assembly = resolver.assembly if resolver else None
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    with opener(path, "rb") as stream:
        for number, raw in enumerate(stream, 1):
            checksum.update(raw)
            line = raw.decode("utf-8").rstrip("\r\n")
            if vcf:
                if line.startswith("##"):
                    if header:
                        raise ValueError("unexpected metadata after the VCF header")
                    clinvar |= line.lower() == "##source=clinvar"
                    if line.startswith(("##reference=", "##assembly=", "##contig=")):
                        assembly = _vcf_build(line, assembly, resolver is not None)
                    continue
                columns = line.split("\t", 8)
                if line.startswith("#CHROM\t"):
                    if header:
                        raise ValueError("repeated VCF header")
                    if columns[:8] != "#CHROM POS ID REF ALT QUAL FILTER INFO".split():
                        raise ValueError("invalid VCF header")
                    header = True
                    continue
                if header and resolver and len(columns) < 8:
                    yield number, assembly, resolver.resolve(columns, [])
                    continue
                if not header or len(columns) < 8:
                    raise ValueError("expected an annotated VCF with eight required columns")
                refs = columns[2].split(";")
                if clinvar:
                    refs = [f"VCV{int(k):09d}" if re.fullmatch("[0-9]{1,12}", k) else k for k in refs]
                info = columns[7]
                parts = info.split(";") if ("VCV=" in info or "VRS_ID=" in info or "VariationID=" in info) else ()
                for part in parts:
                    key, _, data = part.partition("=")
                    if key in ("VCV", "VRS_ID"):
                        refs.extend(data.split(","))
                    if key == "VariationID":
                        refs.extend(f"VCV{int(k):09d}" for k in data.split(",") if re.fullmatch("[0-9]{1,12}", k))
                line = " ".join(refs)
            found = {"".join(k.split()) for k in MENTION.findall(line)}
            if public_delta and not vcf:
                found.update(_TRANSCRIPT.findall(line))
                found.update("doi:" + k.lower().rstrip(".;") for k in _DOI.findall(line))
            refs = sorted(found)
            if vcf and resolver:
                refs = resolver.resolve(columns[:8], refs)
            if vcf or refs:
                yield number, assembly, refs
    if vcf and not header:
        raise ValueError("missing VCF header")


def _details(finding, change):
    finding.update(
        keys=change["keys"],
        before=change["before"],
        after=change["after"],
        severity=change["severity"],
        versions=[change["versions"][k]["release"] for k in ("from", "to")],
    )


def _pointer(item):
    field = item["evidence"]
    if field in ROW_COLUMNS or field in GUARDS:
        ref = item["baseline_ref"]
        if "source_sha256" in ref:
            return None
        base = ref.get("pointer")
        return base + "/" + ROW_COLUMNS[field] if base and field in ROW_COLUMNS else base
    if field.startswith("gnomad."):
        group = item["stratum"]
        path = "/population_frequency/" + ("combined" if group == "joint" else group)
        return path + "/af" if field == "gnomad.af" else path
    return {"gene.symbol": "/gene/symbol", "mane.select": "/gene/mane"}.get(field)


def _overlap(a, b):
    if a is None or a == "":
        return True
    return bool(isinstance(a, str) and b and (a == b or a.startswith(b + "/") or b.startswith(a + "/")))


def _material(record, change):
    rule = change["rule"]
    if rule == "gnomad.af.value":
        rules = drift_compare._frequency_rules(record)
        if rules is None:
            return True
        for group in rules.values():
            for condition in group.values():
                before, after = (drift_compare._meets(change[k], condition) for k in ("before", "after"))
                if None not in (before, after) and before != after:
                    rule = "gnomad.af.threshold"
    override = record.side.spec.get("drift_rules", {}).get(rule)
    return override["material_when"] == "always" if override else RULES[rule][2]


class Index:
    """One lookup per stable key. Never infer release ordering from a label or a number in it."""

    def __init__(self, feed, *, observations=None):
        self.feed = feed
        self.observations = observations
        if observations is not None:
            self.sources = {"clinvar", "mane", "hgnc", "literature"}
            return
        self.rows = {}
        self.sources = set()
        for row in feed["coverage"]:
            self._add(row, None)
        for notice in feed["advisories"]:
            self._add(notice["database_specific"], notice["id"])

    def _add(self, row, ident):
        self.sources.add(advisory.source(row["field"]))
        for key in row["keys"]:
            self.rows[key, row["field"], execution.digest(row["scope"])] = row, ident

    def match(self, record, item):
        target = advisory.target(item, record)
        if not target:
            return "uncovered", None, None
        scope = execution.digest(target["scope"])
        rows = [
            self.rows[k, target["field"], scope] for k in target["keys"] if (k, target["field"], scope) in self.rows
        ]
        if not rows:
            return "uncovered", None, None
        row, ident = rows[0]
        # Contradictory aliases must never inherit an effect from just one matching ID.
        if any(other != rows[0] for other in rows) or any(
            a[:4] == b[:4] and a != b for a in target["keys"] for b in row["keys"]
        ):
            return "ambiguous_identity", None, None
        val = advisory.value(target["field"], item["from"])
        if ident is None:
            if row["value_sha256"] is None:
                return "coverage_gap", row, None
            if item["status"] == "NOT_COMPARABLE" or row["value_sha256"] != execution.digest(val):
                return "uncovered", None, None
            return "unchanged", None, None
        if item["status"] == "NOT_COMPARABLE":
            return "unknown_local_value", row, ident
        version = advisory.version(item, record)
        token = advisory.version_token(version) if version else None
        old, new = (advisory.version_token(row["versions"][side]) for side in ("from", "to"))
        if token == new and val == row["after"]:
            return "current", None, None
        if token == old and val == row["before"]:
            return "matched", row, ident
        if (
            token
            and old.startswith("VCV")
            and old.partition(".")[0] == new.partition(".")[0] == token.partition(".")[0]
        ):
            first, last, local = (int(t.partition(".")[2]) for t in (old, new, token))
            if first < local < last and val == row["before"]:
                return "in_range", row, ident
        if token in (old, new):
            return "value_mismatch", row, ident
        return "release_unverified", row, ident

    def scan(self, snapshot, graph=None, reads=None, *, bindings=None, labels=False, rules=None):
        snapshot.verify()
        selectors = workflow.Selectors(snapshot, reads)
        side = Side(snapshot)
        config = settings(side.spec)
        # A public notice can select a local rule for review. Only a verified
        # second snapshot can supply evidence for evaluating that rule.
        linked, missing = defaultdict(set), set()
        if rules is not None:
            for name, terms in claims.predicates(claims.read_rules(json_bytes(rules))).items():
                for term in terms:
                    path = snapshot.evidence_path(term["record"])
                    ident = term.get("variation_id", term.get("stratum"))
                    missing.add((path, term["field"], ident))
                    guards = GUARDS if "variation_id" in term else (
                        ("gnomad.af.context",) if term["field"] == claims.AF else ()
                    )
                    for field in (term["field"], *guards):
                        linked[path, field, ident].add(name)
        counts, findings = Counter(), []
        for record in side.records:
            considered = False
            for item in advisory.observations(record):
                if advisory.source(item["evidence"]) not in self.sources:
                    continue
                considered = True
                key = record.path, item["evidence"], item.get("variation_id", item.get("stratum"))
                missing.discard(key)
                reason, change, ident = self.match(record, item)
                if reason == "uncovered" and item["evidence"] in GUARDS:
                    continue
                counts[reason] += 1
                if reason in ("unchanged", "uncovered", "current"):
                    continue
                matched = reason in ("matched", "in_range")
                guard = item["evidence"] in GUARDS
                pointer = item["baseline_ref"].get("pointer") if guard else _pointer(item)
                finding = {
                    "advisory_id": ident,
                    "field": item["evidence"],
                    "record": record.path,
                    "pointer": pointer,
                    "stratum": item.get("stratum"),
                    "state": "match" if matched else "review",
                    "reason": reason,
                    "material": not matched or _material(record, change),
                    "claims": {k: "REVIEW" for k in linked.get(key, ())},
                    "outputs": set(),
                    "steps": [],
                }
                if labels and ident:
                    local = advisory.version(item, record)
                    finding["local_release"] = local["release"] if local else None
                    _details(finding, change)
                for claim in config.get("claims", []):
                    effect = _effect(claim, change if matched else None, item, record)
                    if effect:
                        finding["claims"][claim["id"]] = effect
                findings.append(finding)
            if not considered:
                counts["unassessed_records"] += 1
        unresolved = _link(findings, selectors, graph, bindings) + len(missing)
        dependencies = [graph, bindings, rules] if rules is not None else [graph, bindings]
        return self._report(
            snapshot.id,
            "snapshot",
            labels,
            counts,
            findings,
            unresolved,
            execution.digest(dependencies) if graph or rules is not None else None,
            execution.digest(selectors.readset) if reads else None,
        )

    def mentions(self, path, *, vcf=False, labels=False, resolver=None, bindings=None):
        """A manuscript mention is a review lead. It cannot prove a claim's dependence or polarity."""
        index = self.observations
        if index is None:
            index = defaultdict(list)
            for (key, _, _), (change, ident) in self.rows.items():
                index[key].append((change, ident))
        checksum, counts, findings = hashlib.sha256(), Counter(), []
        for number, assembly, refs in _references(path, vcf, checksum, resolver, public_delta=self.observations is not None):
            if refs is None:  # verified single substitution outside the placement index
                counts["uncovered"] += 1
                continue
            seen = {}
            if not refs:
                counts["unassessed_records"] += 1
            for ref in refs:
                linked = bindings.on_reference(number, ref) if bindings else ()
                key = ref.partition(".")[0] if ref.startswith(("ENSG", "VCV", "NM_", "NR_", "ENST")) else ref
                candidates = [
                    (c, i) for c, i in index.get(key, ()) if not assembly or c["scope"].get("assembly", assembly) == assembly
                ]
                if not candidates:
                    counts["uncovered"] += 1
                for row, ident in candidates:
                    token = ident or execution.digest(row)
                    # One line can mention both an old and an already-current
                    # revision. Only the former belongs to this review lead.
                    if (ident and ref.startswith("VCV") and ref == row["versions"]["to"]["release"] and
                            (self.observations is None or ref != row["versions"]["from"]["release"])):
                        counts["current"] += 1
                        continue
                    if token in seen:
                        if seen[token]:
                            _link_labels(seen[token], linked)
                        continue
                    seen[token] = None
                    if ident is None and row["value_sha256"] is not None:
                        counts["unchanged"] += 1
                        continue
                    finding = {
                        "advisory_id": ident,
                        "state": "review",
                        "reason": "identifier_only" if ident else "coverage_gap",
                        "record": f"line-{number}",
                        "pointer": None,
                        "field": row["field"],
                        "stratum": row["scope"].get("stratum"),
                        "claims": {},
                        "steps": [],
                        "outputs": set(),
                    }
                    if ident and labels:
                        _details(finding, row)
                    _link_labels(finding, linked)
                    seen[token] = finding
                    findings.append(finding)
        if bindings:
            bindings.finish(checksum.hexdigest())
        if not findings and not counts:
            counts["unassessed_records"] += 1
        return self._report(checksum.hexdigest(), "vcf" if vcf else "manuscript", labels, counts, findings,
                            dependencies=bindings.digest if bindings else None,
                            normalization=resolver.stats if resolver else None)

    def _report(self, baseline, kind, labels, counts, findings, unresolved=0, dependencies=None, readset=None,
                normalization=None):
        for finding in findings:
            _render(finding, labels)
        matches = counts["matched"] + counts["in_range"]
        result = {
            "format": "biomount.advisory-audit.v1",
            "feed_id": self.feed["feed_id"],
            "baseline": baseline,
            "input_kind": kind,
            "local_labels": labels,
            "dependencies_sha256": dependencies,
            "readset_sha256": readset,
            "software_sha256": execution.implementation().software_sha256,
            "summary": {
                "matches": matches,
                "review": len(findings) - matches,
                "unassessed_records": counts["unassessed_records"],
                "unchanged": counts["unchanged"],
                "already_current": counts["current"],
                "uncovered": counts["uncovered"],
                "unresolved_dependencies": unresolved,
                "advisories": len({f["advisory_id"] for f in findings if f["advisory_id"]}),
                **{k: len({x for f in findings for x in f[k]}) for k in ("claims", "steps", "outputs")},
            },
            "findings": findings,
        }
        if self.observations is not None:
            result["observatory"] = self.observations.info
        if normalization is not None:
            result["normalization"] = normalization
        return {**result, "audit_id": execution.digest(result)}

    def subscription(self, name, *, labels=False):
        root = impact._tracker(name)
        reg, baseline = impact.registered_baseline(root)
        return self.scan(
            baseline,
            reg["graph"],
            root / "reads.json" if reg["readset_sha256"] else None,
            bindings=reg["bindings"],
            rules=reg.get("claim_rules"),
            labels=labels,
        )


def _effect(claim, change, item, record):
    field = item["evidence"]
    paths = {record.path}
    if field.startswith("clinvar."):
        paths.add(record.path.rpartition("/")[0] + "/clinvar.json")
    if not paths.intersection(claim["evidence"]):
        return None
    if field in GUARDS:
        return "REVIEW" if claim["axis"] in ("pathogenicity", "stars", "membership", "date", "submitters") else None
    axis = change["axis"] if change else item["axis"]
    if claim["axis"] != axis:
        return None
    if not change:
        return "REVIEW"
    if change["severity"] in ("RETRACTED", "CONFLICT"):
        return change["severity"]
    if change["direction"] in ("up", "down"):
        return "STRENGTHENED" if claim["supports"] == change["direction"] else "WEAKENED"
    return "REVIEW"


def _depends(dep, pointer, f):
    field = dep["field"]
    guard = f["field"] in GUARDS and field.startswith("clinvar.")
    context = f["field"] == "gnomad.af.context" and field == "gnomad.af" and not dep.get("value_only")
    if not (field == f["field"] or guard or context):
        return False
    if dep.get("stratum") and dep["stratum"] != f["stratum"]:
        return False
    return _overlap(pointer, f["pointer"]) and (f["material"] or not dep.get("material_only"))


def _link(findings, selectors, graph, bindings):
    table = workflow._table(graph) if graph is not None else {}
    scoped = {d["claim"] for deps, _ in table.values() for d in deps if isinstance(d, dict) and "claim" in d}
    records = defaultdict(list)
    for n, finding in enumerate(findings):
        records[finding["record"]].append(n)
    for claim, ids in selectors.readset.get("citations", {}).items():
        if claim in scoped:
            continue
        for key in ids:
            selection = selectors.readset["reads"][key]["selection"]
            if "selector" in selection:
                continue
            path = selectors.baseline.evidence_path(selection["path"])
            for n in records[path]:
                f = findings[n]
                if _overlap(selection["pointer"], f["pointer"]):
                    f["claims"].setdefault(claim, "REVIEW")
    if graph is None:
        return 0
    if bindings is None:
        bindings = {s["id"]: s for s in graph["steps"]}
    affected, unresolved = {}, 0
    for name in workflow.step_order(table):
        deps, after = table[name]
        linked = {i for parent in after for i in affected[parent]}
        for dep in deps:
            selections = selectors.selectors(dep)
            if not selections:
                unresolved += 1
            for ref, pointer in selections:
                path = selectors.baseline.evidence_path(ref)
                if path is None:
                    unresolved += 1
                for n in records[path]:
                    if _depends(dep, pointer, findings[n]):
                        linked.add(n)
                        if "claim" in dep:
                            findings[n]["claims"].setdefault(dep["claim"], "REVIEW")
        affected[name] = linked
        for n in linked:
            f = findings[n]
            f["steps"].append(name)
            f["outputs"].update(bindings[name].get("outputs", ()))
            inputs = {d["claim"] for d in deps if "claim" in d}
            for claim in set(bindings[name].get("claims", ())) - inputs:
                f["claims"].setdefault(claim, "REVIEW")
    return unresolved


def _link_labels(finding, linked):
    for claim, output in linked:
        finding["claims"][claim] = "REVIEW"
        finding["outputs"].add(output)


def _render(finding, labels):
    def label(raw):
        return impact_report._label(raw, not labels)

    finding["record"] = label(finding["record"])
    if not labels:
        finding.pop("pointer")
    finding["claims"] = {label(k): v for k, v in sorted(finding["claims"].items())}
    finding["steps"] = [label(s) for s in finding["steps"]]
    finding["outputs"] = sorted(label(p) for p in finding["outputs"])
