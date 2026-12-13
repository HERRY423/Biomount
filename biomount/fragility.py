"""Rank local research rules for review using monthly, verified snapshot history."""

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from datetime import date
import json
from pathlib import Path
import tempfile

from . import claims, drift, execution, policy, review, temporal, workflow
from .projects import json_bytes
from .recheck import _atomic
from .snapshots import Snapshot, digest, safe_path

FORMAT = "biomount.fragility.v1"
MINIMUM = {"months": 2, "subjects": 5, "observed": 10}
KINDS = ("claim", "evidence")
SCORES = ["state", "reason", "group", "subjects", "months", "observed", "flips", "censored",
          "risk_1m", "history_observed", "history_flips", "history_censored"]
QUEUE = ["rank", "action", "claim", "synthetic", "steps", "outputs", "impact", "expected_loss", *SCORES]
EVIDENCE = ["evidence", "field", "first_rule", "premise", "synthetic", *SCORES]
ATLAS = ["origin", "end", "synthetic", "group", "field", "scope", "complete_release",
         "op", "target", "stars", "submitters",
         "at_risk", "observed", "flips", "censored", "reasons"]


def _reach(dependencies, match):
    """Accumulate declared claim dependencies through the workflow DAG, counting diamonds once."""
    table = workflow._table(dependencies)
    steps = {s["id"]: s for s in dependencies["steps"]}
    impacted = defaultdict(set)
    roots = {}
    for name in workflow.step_order(table):
        depends, parents = table[name]
        if not all(isinstance(d, dict) and isinstance(d.get("field"), str) and d["field"] and
                   len(d.keys() & {"claim", "record", "entity"}) == 1 for d in depends):
            raise ValueError("expected workflow dependency objects")
        step = steps[name]
        ids = {d["claim"] for d in depends if "claim" in d}
        for dep in depends:
            if "claim" not in dep:
                ids.update(match(dep))
        ids.update(step.get("claims", []))
        ids.update(step.get("illustrates", []))
        for parent in parents:
            ids.update(roots[parent])
        roots[name] = ids
        for key in ids:
            impacted[key].add(name)
    return {key: (len(names), len({out for n in names for out in steps[n].get("outputs", [])}))
            for key, names in impacted.items()}


def _panel(rules):
    """Evaluate each distinct comparison independently, then combine with the v2 all-or-unknown gate."""
    terms, subjects = {}, []
    for i, rule in enumerate(rules["claims"], 1):
        refs = []
        for j, term in enumerate(rule["all"], 1):
            if term.get("op") == "in":
                term = {**term, "value": sorted(set(term["value"]))}
            key = execution.digest(term)
            if key not in terms:
                name = f"evidence-{len(terms) + 1}"
                terms[key] = {"id": name, "all": [term]}
                subjects.append(("evidence", {"evidence": name, "field": term["field"],
                                              "first_rule": i, "premise": j}, (key,)))
            refs.append(key)
        subjects.append(("claim", {"claim": rule["id"], "number": i}, tuple(sorted(set(refs)))))
    return subjects, terms


def _evaluate(a, b, terms):
    snapshots = {"baseline": a, "current": b}
    spec = {"format": claims.FORMAT, "claims": list(terms.values())}
    _, files = claims.evaluate(snapshots, drift.compare(a, b), spec)
    result = json.loads(files["claims.json"])
    return result["evaluation_id"], result["redacted"], dict(zip(terms, result["claims"]))


def _context(term, record, path, rows):
    """Separate exchangeable metadata, predictor values at the origin, and release identity."""
    field = term["field"]
    if field.startswith("clinvar."):
        data = record.get("clinvar_variants") or {}
        if path not in rows:
            rows[path] = {r["variation_id"]: r for r in data.get("rows", [])}
        row = rows[path].get(term["variation_id"], {})
        n = row.get("submitters")
        features = {"stars": row.get("stars"), "submitters": None if type(n) is not int else "0-1" if n < 2
                    else "2-5" if n <= 5 else "6+"}
        frame = {k: data.get(k) for k in ("format", "assembly", "scope", "complete_release")}
        return data.get("release"), frame, features, term["variation_id"]
    if field == claims.AF:
        data = record.get("population_frequency") or {}
        stratum = term["stratum"]
        counts = data.get("combined" if stratum == "joint" else stratum) or {}
        keys = ("population", "pop", "ancestry", "cohort", "subset", "method", "filters")
        frame = {k: data.get(k) for k in (*keys, "reference_assembly", "dataset", "scope")}
        frame["stratum_context"] = {k: counts.get(k) for k in keys}
        frame["coverage"] = (data.get("coverage") or {}).get(stratum)
        return data.get("gnomad_sites_release"), frame, {}, data.get("variant") or path
    return None, {}, {}, path


@dataclass
class Observation:
    state: object
    reason: str
    release: object
    frame: dict
    features: dict
    template: dict
    unit: str


def _observations(snapshot, terms, evaluations):
    records, rows, observations = {}, {}, {}
    for key, definition in terms.items():
        term = definition["all"][0]
        result = evaluations[key]
        path = snapshot.evidence_path(term["record"])
        if path and path not in records:
            records[path] = json.loads(snapshot.read(path)[1])
        release, frame, features, identity = _context(term, records.get(path, {}), path, rows)
        template = {k: v for k, v in term.items() if k not in ("record", "variation_id", "vrs_id")}
        reason = result["premises"][0].get("reason", "")
        if not reason and (not isinstance(release, str) or not release):
            reason = "missing_release" if features or term["field"] == claims.AF else "unsupported_source"
        observations[key] = Observation(result["current"], reason, release, frame, features, template,
                                        execution.digest([identity, template]))
    return observations


def _origin(refs, observations):
    values = [observations[k] for k in refs]
    state = None if any(v.state is None for v in values) else all(v.state for v in values)
    reason = next((v.reason for v in values if v.reason), "")
    # No identifiers or dates in the pooling stratum. The unit key de-duplicates aliases per month.
    group = tuple(sorted(execution.digest([v.template, v.frame, v.features]) for v in values))
    unit = tuple(sorted(v.unit for v in values))
    return state, reason, group, unit


def _interval(a, b, watermark):
    if a.known < watermark or b.known <= a.known or b.corrects:
        return "late_or_revised"
    start, end = date.fromisoformat(a.effective), date.fromisoformat(b.effective)
    if a.until != b.effective:
        return "gap"
    if start.day != end.day or (end.year - start.year) * 12 + end.month - start.month != 1:
        return "irregular_interval"
    return ""


def _endpoint(refs, observations, following, paired, seen_releases):
    for k in refs:
        a, b = observations[k], following[k]
        if b.reason:
            return None, b.reason
        if a.frame != b.frame:
            return None, "incompatible_context"
        if a.release == b.release:
            return None, "unchanged_release"
        if (k, b.release) in seen_releases:
            return None, "reused_release"
        if paired[k]["current"] is None:
            return None, paired[k]["premises"][0]["reason"]
        if a.unit != b.unit or paired[k]["baseline"] is not True or paired[k]["current"] != b.state:
            return None, "identity_changed"
    return int(not all(following[k].state for k in refs)), ""


@dataclass
class RiskSet:
    months: set = field(default_factory=set)
    subjects: set = field(default_factory=set)
    observed: int = 0
    flips: int = 0
    censored: int = 0

    def counts(self):
        return dict(months=len(self.months), subjects=len(self.subjects), observed=self.observed,
                    flips=self.flips, censored=self.censored)

    def estimate(self):
        counts = self.counts()
        if all(counts[key] >= limit for key, limit in MINIMUM.items()):
            return self.flips / self.observed
        return None

    def update(self, month, unit, outcome):
        if outcome is None:
            self.censored += 1
        else:
            self.months.add(month)
            self.subjects.add(unit)
            self.observed += 1
            self.flips += outcome


def _metrics(predicted):
    """Concordance only between cases and controls at the same forecast origin, half credit for ties."""
    by_score = defaultdict(Counter)
    squared_error = 0
    for score, flip in predicted:
        by_score[score][flip] += 1
        squared_error += (score - flip) ** 2
    cases = stable = concordant = 0
    for _, counts in sorted(by_score.items()):
        concordant += counts[1] * (stable + counts[0] * 0.5)
        cases += counts[1]
        stable += counts[0]
    bins = [dict(risk_1m=score, flips=c[1], stable=c[0]) for score, c in sorted(by_score.items())]
    return dict(scored=len(predicted), scored_flips=cases, squared_error=squared_error,
                pairs=cases * stable, concordant=concordant, by_score=bins)


def _aggregate(folds, kind):
    total = Counter()
    reasons = Counter()
    for fold in folds:
        for key, value in fold[kind].items():
            if key == "censor_reasons":
                reasons.update(value)
            elif key != "by_score":
                total[key] += value
    n, pairs = total["scored"], total["pairs"]
    return {"status": "evaluated" if pairs else "no_comparable_pairs" if n else "insufficient_follow_up",
            **{k: total[k] for k in ("at_risk", "already_false", "unobserved", "duplicates", "observed",
                                    "flips", "censored", "scored", "scored_flips", "pairs")},
            "censor_reasons": dict(reasons), "c_index_1m": total["concordant"] / pairs if pairs else None,
            "brier_1m": total["squared_error"] / n if n else None}


class _Analysis:
    def __init__(self, rules, dependencies, synthetic):
        self.synthetic = synthetic
        self.dependencies = dependencies
        self.seen_releases = set()
        self.subjects, self.terms = _panel(rules)
        self.strata = defaultdict(RiskSet)
        self.groups, self.history = {}, defaultdict(Counter)
        self.folds, self.atlas, self.versions = [], [], []
        self.private = False

    def snapshot(self, version):
        snap = Snapshot(version.path, version.sha256)
        check, private, rows = _evaluate(snap, snap, self.terms)
        self.private |= private
        self.rows = rows
        self.versions.append(dict(release_id=version.release_id, effective=version.effective, until=version.until,
                                  known=version.known, snapshot_id=version.sha256, evaluation_id=check))
        return snap, _observations(snap, self.terms, rows)

    def reach(self, snap):
        # A step can cite a claim explicitly or use the same latest frozen field.
        selectors = workflow.Selectors(snap, None)
        by_field = defaultdict(list)
        for kind, label, refs in self.subjects:
            if kind == "claim":
                for k in refs:
                    term = self.terms[k]["all"][0]
                    path = snap.evidence_path(term["record"])
                    proof = self.rows[k]["premises"][0]["current"] or {}
                    if path:
                        by_field[path, term["field"]].append((label["claim"], term.get("stratum"), proof.get("pointer")))

        def match(dep):
            for record, pointer in selectors.selectors(dep):
                path = snap.evidence_path(record)
                for key, stratum, field in by_field[path, dep["field"]]:
                    if dep.get("stratum") not in (None, stratum):
                        continue
                    if pointer is None or field and pointer in (field, field.rpartition("/")[0]):
                        yield key

        return _reach(self.dependencies, match)

    def predict(self, observations):
        for kind, label, refs in self.subjects:
            state, reason, group, unit = _origin(refs, observations)
            key = (kind, group)
            alias = self.groups.setdefault(key, f"group-{len(self.groups) + 1}")
            pool = self.strata[key]
            risk = pool.estimate() if state and not reason else None
            yield kind, label, refs, state, reason, alias, unit, pool, risk

    def follow(self, a, b, snap, observations, watermark):
        # Freeze every forecast before opening B. No current-month label updates another score in this fold.
        forecasts = list(self.predict(observations))
        self.seen_releases.update((k, v.release) for k, v in observations.items() if isinstance(v.release, str))
        next_snap, following = self.snapshot(b)
        blocked = _interval(a, b, watermark)
        fold = dict(origin=a.effective, end=b.effective, origin_known=a.known, end_known=b.known, blocked=blocked)
        paired = None
        if not blocked:
            fold["evaluation_id"], _, paired = _evaluate(snap, next_snap, self.terms)
        counts, reasons, scored = defaultdict(Counter), defaultdict(Counter), defaultdict(list)
        seen, atlas = set(), {}
        for kind, label, refs, state, reason, group, unit, pool, risk in forecasts:
            if state is not True or reason:
                counts[kind]["already_false" if state is False else "unobserved"] += 1
                continue
            # A missing record alias must never suppress an available at-risk observation.
            if (kind, unit) in seen:
                counts[kind]["duplicates"] += 1
                continue
            seen.add((kind, unit))
            counts[kind]["at_risk"] += 1
            outcome, why = (None, blocked) if blocked else _endpoint(
                refs, observations, following, paired, self.seen_releases)
            pool.update(a.effective, unit, outcome)
            subject = self.history[kind, unit]
            if why:
                reasons[kind][why] += 1
                counts[kind]["censored"] += 1
                subject["censored"] += 1
            else:
                counts[kind]["observed"] += 1
                counts[kind]["flips"] += outcome
                subject["observed"] += 1
                subject["flips"] += outcome
                if risk is not None:
                    scored[kind].append((risk, outcome))
            if kind == "evidence" and label["field"].startswith("clinvar."):
                observation = observations[refs[0]]
                row = atlas.setdefault(group, dict(
                    origin=a.effective, end=b.effective, synthetic=self.synthetic,
                    group=group, field=label["field"], op=observation.template["op"],
                    scope=observation.frame["scope"], complete_release=observation.frame["complete_release"],
                    target=observation.template["value"], **observation.features, at_risk=0, observed=0,
                    flips=0, censored=0, reasons=Counter()))
                row["at_risk"] += 1
                if why:
                    row["censored"] += 1
                    row["reasons"][why] += 1
                else:
                    row["observed"] += 1
                    row["flips"] += outcome
        self.atlas.extend(atlas.values())
        for kind in KINDS:
            fold[kind] = {**counts[kind], **_metrics(scored[kind]), "censor_reasons": dict(reasons[kind])}
        self.folds.append(fold)
        return next_snap, following

    def files(self, versions):
        snap, observations = self.snapshot(versions[0])
        watermark = versions[0].known
        for a, b in zip(versions, versions[1:]):
            snap, observations = self.follow(a, b, snap, observations, watermark)
            watermark = max(watermark, b.known)
        reach = self.reach(snap)
        queue, evidence = [], []
        for kind, label, _, state, reason, group, unit, pool, risk in self.predict(observations):
            own = self.history[kind, unit]
            row = dict(group=group, synthetic=self.synthetic,
                       state={True: "holds", False: "false", None: "undetermined"}[state],
                       reason=reason or ("already_false" if not state else "insufficient_history" if risk is None else ""),
                       risk_1m=risk, **pool.counts(), history_observed=own["observed"], history_flips=own["flips"],
                       history_censored=own["censored"])
            if kind == "evidence":
                evidence.append({**label, **row})
                continue
            key = label["claim"]
            steps, outputs = reach.get(key, (0, 0))
            action = "review_now" if not state else "check_coverage" if risk is None else "ranked"
            queue.append(dict(claim=f"claim-{label['number']}" if self.private else key,
                              steps=steps, outputs=outputs, impact=steps + outputs, action=action,
                              expected_loss=None if risk is None else risk * (steps + outputs), **row))
        queue.sort(key=lambda r: (("review_now", "check_coverage", "ranked").index(r["action"]),
                                  -(r["expected_loss"] or 0), -r["impact"], r["claim"]))
        for i, row in enumerate(queue, 1):
            row["rank"] = i
        if self.private:
            for row in self.atlas:
                for key in ("op", "target", "stars", "submitters", "scope", "complete_release"):
                    row[key] = None
        validation = dict(format="biomount.fragility-validation.v1", synthetic=self.synthetic,
                          method="retrospective_expanding_window", horizon="one_calendar_month",
                          minimum=MINIMUM, folds=self.folds,
                          **{k: _aggregate(self.folds, k) for k in KINDS})
        files = {"fragility.tsv": review._tsv(QUEUE, queue), "evidence.tsv": review._tsv(EVIDENCE, evidence),
                 "clinvar-atlas.tsv": review._tsv(ATLAS, self.atlas), "validation.json": json_bytes(validation)}
        return files, validation["claim"]


def command(argv):
    parser = argparse.ArgumentParser(prog="bm claim fragility", description=__doc__, allow_abbrev=False)
    parser.add_argument("--history", type=Path, required=True, help="timeline of monthly verified snapshots")
    parser.add_argument("--known-at", help="transaction cutoff, ISO date or UTC timestamp")
    parser.add_argument("--rules", type=Path, required=True, help="biomount.claim.v2 JSON")
    parser.add_argument("--dependencies", type=Path, required=True, help="biomount.dependencies.v1 JSON")
    parser.add_argument("--synthetic", action="store_true", help="mark a simulated cohort")
    target = parser.add_mutually_exclusive_group(required=True)
    target.add_argument("--out", type=Path, help="new private output directory")
    target.add_argument("--verify", type=Path, help="replay and compare an existing analysis")
    parser.add_argument("--expect", help="independently pinned analysis ID")
    args = parser.parse_args(argv)
    with policy.mount("offline"):
        dest = temporal._output(args.out or args.verify)
        if args.out and (dest.exists() or dest.is_relative_to(args.history.resolve())):
            raise ValueError("choose a new output directory outside the timeline")
        rules = claims.parse(args.rules.read_bytes())
        dependencies = json.loads(args.dependencies.read_bytes(), object_pairs_hook=claims._unique)
        cutoff = args.known_at
        if args.verify and cutoff is None:
            manifest = json.loads(safe_path(dest, "manifest.json").read_bytes())
            if not isinstance(manifest, dict) or not isinstance(manifest.get("known_at"), str):
                raise ValueError("missing fragility replay cutoff")
            cutoff = manifest["known_at"]
        versions = temporal.history(args.history, "snapshot", known_at=cutoff)
        if not versions:
            raise ValueError("no known snapshots at the requested cutoff")
        analysis = _Analysis(rules, dependencies, args.synthetic)
        files, summary = analysis.files(versions)
        manifest = dict(format=FORMAT, synthetic=args.synthetic, redacted=analysis.private,
                        known_at=cutoff or max(v.known for v in versions),
                        versions=analysis.versions, rules_sha256=execution.digest(rules),
                        dependencies_sha256=execution.digest(dependencies),
                        software_sha256=execution.implementation().software_sha256,
                        files={name: digest(data) for name, data in files.items()})
        identity = manifest["analysis_id"] = execution.digest(manifest)
        files["manifest.json"] = json_bytes(manifest)
        if args.expect is not None and args.expect != identity:
            raise ValueError("unexpected fragility analysis ID")
        if args.verify:
            if ({p.name for p in dest.iterdir()} != set(files)
                    or any(safe_path(dest, k).read_bytes() != raw for k, raw in files.items())):
                raise ValueError("fragility results differ from replay")
        else:
            dest.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
            with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
                for k, raw in files.items():
                    _atomic(Path(tmp) / k, raw)
                Path(tmp).rename(dest)
    print(json.dumps(dict(analysis_id=identity, synthetic=args.synthetic, versions=len(versions),
                          validation=summary), sort_keys=True))
    return 0
