"""Deterministic, direction-aware comparison of two independently verified snapshots."""

from collections import Counter, defaultdict

from . import __version__, drift_compare, execution
from .drift_records import Side, unique_matches
from .drift_schema import RULES, STATUSES, VERSION, settings
from .projects import json_bytes
from .snapshots import digest


class Pair:
    def __init__(self, left, right, options, items, claims):
        self.left, self.right = left, right
        self.options, self.items, self.claims = options, items, claims
        self.record = left or right
        self.version_pairs = {}

    def relocated(self, vid):
        key = self.record.kind, vid
        old = self.left.side.clinical_locations.get(key, ())
        new = self.right.side.clinical_locations.get(key, ())
        if len(old) == len(new) == 1:
            (a, before), (b, after) = old[0], new[0]
            if a.path in a.side.compared_paths and b.path in b.side.compared_paths:
                return Pair(a, b, self.options, self.items, self.claims), before, after
        return None

    def versions(self, source):
        if source not in self.version_pairs:
            values = [r.version(source) if r and source else None for r in (self.left, self.right)]
            if self.record.side.private:
                values = [digest(json_bytes(v)) if v is not None else None for v in values]
            self.version_pairs[source] = dict(zip(("from", "to"), values))
        return self.version_pairs[source]

    def thresholds(self, field, symbol):
        table = self.options.get(field, {})
        return {**table.get("default", {}), **table.get(symbol, {})}

    def emit(self, rule, evidence, a, b, *, status=None, direction=None, reason=None, pointers=None, **context):
        axis, source, material = RULES[rule]
        if self.record.kind == "paper" and rule == "literature.retraction":
            source = "pubmed-records"
        if source == "gnomad-sites" and context.get("stratum"):
            source += ":" + context["stratum"]
        versions = self.versions(source)
        va, vb = versions["from"], versions["to"]
        if status is None and (va is None) != (vb is None):
            status, reason = "NOT_COMPARABLE", "one snapshot did not record the evidence version"
        status = status or ("VERSION_ONLY" if va != vb else "UNCHANGED")
        if (rule == "clinvar.gene_counts" and self.options["material_gene_counts"] and self.left
                and self.left.key in self.left.side.spec.get("genes", [])):
            material = True
        override = self.options.get("drift_rules", {}).get(rule)
        if override:
            material = override["material_when"] == "always"
        material = status == "NOT_COMPARABLE" or (material and status not in ("UNCHANGED", "VERSION_ONLY"))
        if context.get("coverage_lost") or context.get("coverage") == "lost":
            context.update(coverage="lost", coverage_lost=True)
        if context.get("coverage") == "missing_both" or (status == "NOT_COMPARABLE" and self.left and self.right
                                                        and self.left.side.snap.id == self.right.side.snap.id):
            # Persistent gaps and ambiguities still block reuse, but are not new events.
            material = False
        record = self.record
        refs = [r.ref if r else None for r in (self.left, self.right)]
        if "variation_id" in context:
            ids = (context["variation_id"], context.get("current_variation_id", context["variation_id"]))
            refs = [r.clinical_pointers.get(vid, r.ref) if r else None for r, vid in zip((self.left, self.right), ids)]
        elif pointers:
            refs = [{**ref, "pointer": pointer} for ref, pointer in zip(refs, pointers)]
        if record.side.private:
            public_classes = (*drift_compare.RANK, "conflicting", None)
            free_text = evidence == "clinvar.classification" and (a not in public_classes or b not in public_classes)
            if record.kind in ("spatial", "transcriptome") or axis in ("identity", "annotation", "version") or evidence == "clinvar.variation_id" or free_text:
                a, b = ("recorded" if v is not None else None for v in (a, b))
            context = {k: v for k, v in context.items() if k in (
                "stratum", "threshold", "unmatched_side", "coverage_lost", "coverage", "scope")}
        item = {"entity": record.entity, "evidence": evidence, "axis": axis, "status": status, "direction": direction,
                "material": material, "from": a, "to": b, "rule": rule, "versions": versions,
                "baseline_ref": refs[0], "current_ref": refs[1],
                **context}
        if reason:
            item["reason"] = reason
        self.items.append(item)
        if status == "CHANGED" and direction in ("up", "down") and self.left:
            path = self.left.path
            for n, claim in enumerate(self.options.get("claims", []), 1):
                refs = claim["evidence"]
                # A virtual clinvar.json in the v1 contract refers only to ClinVar projections in this record.
                alias = path.rpartition("/")[0] + "/clinvar.json"
                if claim["axis"] == axis and (path in refs or (evidence.startswith("clinvar.") and alias in refs)):
                    self.claims.append({"id": f"claim-{n}" if record.side.private else claim["id"],
                                        "effect": "STRENGTHENED" if claim["supports"] == direction else "WEAKENED",
                                        "item": len(self.items) - 1})


def _source_versions(side):
    raw = side.snap.manifest.get("data_versions", {})
    if side.private:
        return {"sha256": digest(json_bytes(raw))}
    return raw


def compare(baseline, current, *, material_gene_counts=False):
    baseline.verify()
    if current.root != baseline.root:
        current.verify()
    return compare_verified(baseline, current, material_gene_counts=material_gene_counts)


def compare_verified(baseline, current, *, material_gene_counts=False):
    """Compare snapshots already verified by the caller within this batch."""
    private = baseline.contains_sample_data or current.contains_sample_data
    x, y = Side(baseline, private), Side(current, private)
    if x.assembly == y.assembly and any(x.references[k] != y.references[k] for k in x.references.keys() & y.references.keys()):
        raise ValueError("reference refget digest mismatch between snapshots")
    options = {**settings(x.spec), "material_gene_counts": material_gene_counts}
    rule_hash = digest(json_bytes({"version": VERSION, "rules": RULES, "options": options,
                                   "implementation": execution.claim_kernel().rules_sha256}))
    drift_id = digest(json_bytes({"baseline": baseline.id, "current": current.id, "rules": rule_hash, "semantics": execution.CLAIM_SEMANTICS}))
    items, unmatched, claims = [], [], []
    for kind in ("gene", "variant", "protein", "literature", "paper", "spatial", "transcriptome"):
        a, b = ([r for r in side.records if r.kind == kind] for side in (x, y))
        matched, missing, added = unique_matches(a, b, lambda r: r.keys())
        for old, new in matched:
            if (kind in ("gene", "variant") and x.assembly == y.assembly
                    and old.clinical is not None and new.clinical is not None
                    and "local_miss" not in (old.data.get("status"), new.data.get("status"))):
                x.compared_paths.add(old.path)
                y.compared_paths.add(new.path)
        for old, new in matched:
            pair = Pair(old, new, options, items, claims)
            if kind in ("gene", "variant", "spatial", "transcriptome") and x.assembly != y.assembly:
                pair.emit("entity.coverage", "entity.assembly", x.assembly, y.assembly, status="NOT_COMPARABLE",
                          reason="different reference assemblies")
            elif old.data.get("status") == "local_miss" or new.data.get("status") == "local_miss":
                pair.emit("entity.coverage", "entity.coverage", old.data.get("status", "recorded"), new.data.get("status", "recorded"),
                          status="NOT_COMPARABLE", reason="local evidence unavailable",
                          **drift_compare.coverage_change(old.data.get("status") != "local_miss",
                                                          new.data.get("status") != "local_miss"))
            elif kind == "paper":
                drift_compare.literature(pair)
            elif kind == "protein":
                drift_compare.field(pair, "uniprot.sequence", "protein.sequence_sha256", old.protein_digest(), new.protein_digest(),
                                    status="IDENTITY_CHANGED")
            else:
                getattr(drift_compare, kind)(pair)
        for old, new in [(r, None) for r in missing] + [(None, r) for r in added]:
            pair = Pair(old, new, options, items, claims)
            reason = "different reference assemblies" if x.assembly != y.assembly and kind in ("gene", "variant") else (
                "no unique matching identity in the other snapshot")
            pair.emit("entity.coverage", "entity.match", "recorded" if old else None, "recorded" if new else None,
                      status="NOT_COMPARABLE", reason=reason)
            unmatched.append({"side": "baseline" if old else "current", "entity": pair.record.entity,
                              "ref": pair.record.ref, "reason": reason})
    for i, item in enumerate(items):
        side = item.get("unmatched_side")
        if item["evidence"] == "clinvar.membership":
            side = "baseline" if item["from"] == "present" else "current"
        if side:
            unmatched.append({"side": side, "entity": item["entity"], "evidence": item["evidence"],
                              "item": i, "ref": item[side + "_ref"], "reason": item.get("reason")})
    counts = Counter(item["status"] for item in items)
    coverage = Counter(item.get("coverage") for item in items)
    by_claim = defaultdict(lambda: defaultdict(list))
    for impact in claims:
        by_claim[impact["id"]][impact["effect"]].append(impact["item"])
    equality = baseline.compare_content(current)
    return {"format": "biomount.drift.v1", "drift_id": "sha256:" + drift_id, "biomount": __version__,
            "baseline": {"snapshot_id": baseline.id, "data_versions": _source_versions(x)},
            "current": {"snapshot_id": current.id, "data_versions": _source_versions(y)},
            "archive_equal": equality["archive_equal"], "scientific_content_equal": equality["scientific_content_equal"],
            "evidence_equal": equality["evidence_equal"], "execution_equal": equality["execution_equal"],
            "rules": {"version": VERSION, "sha256": rule_hash}, "contains_sample_data": bool(private),
            "summary": {"material": sum(i["material"] for i in items), "by_status": {k: counts[k] for k in STATUSES},
                        "coverage": {k: coverage[k] for k in ("missing_both", "lost", "gained")}},
            "items": items, "unmatched": unmatched, **({"claims": claims, "claim_summary": dict(by_claim)} if options.get("claims") else {})}
