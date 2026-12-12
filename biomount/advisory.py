"""Public, snapshot-backed evidence advisories. Only the typed projection crosses the boundary."""

from datetime import date
import json
import re

from . import drift, drift_compare, workflow
from .assemblies import DATASET_BUILDS
from .discovery import at
from .drift_records import Side, body, stable_id
from .drift_schema import RULES
from .execution import digest
from .projects import json_bytes
from .snapshots import safe_path

FORMAT = "biomount.advisory.v1"
FEED = "biomount.drift-feed.v1"
LIMIT = 64 * 1024 * 1024
SHA = re.compile("[a-f0-9]{64}")
# No arbitrary local release names, source URLs or paths in a portable bulletin.
RELEASE = re.compile(r"(?:VCV[0-9]{9,12}\.[0-9]+|[Rrv]?[0-9]+(?:[._-][0-9]+){0,4}|sha256:[a-f0-9]{64})")
FIELDS = {
    "clinvar.classification": ("clinvar.classification.cross_category", "clinvar.classification.conflict"),
    "clinvar.review_status": ("clinvar.review.stars",),
    "clinvar.submitters": ("clinvar.submitters",),
    "clinvar.last_evaluated": ("clinvar.last_evaluated",),
    "clinvar.membership": ("clinvar.record.membership",),
    "clinvar.variation_id": ("clinvar.record.membership",),
    "gene.symbol": ("hgnc.symbol",),
    "mane.select": ("mane.select.transcript", "mane.select.version"),
    "literature.retraction": ("literature.retraction",),
    "gnomad.af": ("gnomad.af.value",),
    "gnomad.af.context": ("gnomad.af.context",),
}
SOURCES = {"clinvar", "gnomad", "hgnc", "mane", "literature"}


def source(field):
    return "hgnc" if field == "gene.symbol" else field.partition(".")[0]


def version(item, record, side="from"):
    raw = item["versions"][side]
    if item.get("variation_id"):
        ref = item["baseline_ref" if side == "from" else "current_ref"]
        if ref and ref.get("pointer") and "source_sha256" not in ref:
            row = at(record.data, ref["pointer"])
            if row.get("vcv"):
                if not re.fullmatch(rf"VCV{row['variation_id']:09d}\.[1-9][0-9]{{0,8}}", row["vcv"]):
                    raise ValueError("invalid ClinVar revision in frozen evidence")
                return {"release": row["vcv"], "sha256": digest(raw)}
    if not raw:
        return None
    name = raw.get("release") or raw.get("data_version") if isinstance(raw, dict) else raw
    if not name:
        return None
    label = str(name)
    if (
        len(label) > 80
        or not RELEASE.fullmatch(label)
        or (
            label.startswith("VCV")
            and (not item.get("variation_id") or not label.startswith(f"VCV{item['variation_id']:09d}."))
        )
    ):
        label = "sha256:" + digest(name)
    return {"release": label, "sha256": digest(raw)}


def version_token(version):
    # A versioned ClinVar accession can be shared by two differently packaged slices.
    name = version["release"]
    return name if name.startswith("VCV") else "sha256:" + version["sha256"]


def target(item, record):
    """Only identifiers at the observation's resolution. A gene never stands in for a VCV."""
    field = item["evidence"]
    if field not in FIELDS:
        return None
    scope = {"assembly": record.side.assembly}
    if field.startswith("clinvar."):
        vid = item.get("variation_id")
        keys = [f"VCV{vid:09d}"] if type(vid) is int and vid > 0 else []
    elif field == "literature.retraction":
        keys = ["PMID:" + str(item.get("paper", ""))]
        scope = {}
    elif field.startswith("gnomad."):
        keys = [record.identity.get("vrs_id")]
        scope.update(
            stratum=item.get("stratum"), dataset=(record.data.get("population_frequency") or {}).get("dataset")
        )
    else:
        keys = [record.identity.get("hgnc_id"), (record.identity.get("ensembl_gene_id") or "").split(".")[0]]
    keys = sorted(k for k in keys if k)
    if valid_target(field, keys, scope):
        return {"field": field, "keys": keys, "scope": scope}
    return None


def valid_target(field, keys, scope):
    if field not in FIELDS or not keys or keys != sorted(set(keys)):
        return False
    if field == "literature.retraction":
        return scope == {} and len(keys) == 1 and re.fullmatch(r"PMID:[1-9][0-9]{0,11}", keys[0])
    if scope.get("assembly") not in ("GRCh37", "GRCh38"):
        return False
    if field.startswith("gnomad."):
        return (
            set(scope) == {"assembly", "dataset", "stratum"}
            and scope["stratum"] in ("exome", "genome", "joint")
            and DATASET_BUILDS.get(scope["dataset"]) == scope["assembly"]
            and len(keys) == 1
            and re.fullmatch(r"ga4gh:VA\.[a-zA-Z0-9_-]{32}", keys[0])
        )
    if set(scope) != {"assembly"}:
        return False
    if field.startswith("clinvar."):
        return len(keys) == 1 and re.fullmatch("VCV[0-9]{9,12}", keys[0])
    return len({k[:4] for k in keys}) == len(keys) and all(
        re.fullmatch(r"HGNC:[1-9][0-9]{0,8}|ENSG[0-9]{11}", k) for k in keys
    )


def value(field, raw):
    if raw is None:
        return None
    if field == "gene.symbol":
        return digest(raw)
    if field == "clinvar.last_evaluated":
        # variant_summary also uses English month names. Avoid process-global locale changes.
        try:
            if match := re.fullmatch(r"([A-Z][a-z]{2}) ([0-9]{1,2}), ([0-9]{4})", raw):
                months = "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split()
                return date(int(match[3]), 1 + months.index(match[1]), int(match[2])).isoformat()
            return date.fromisoformat(raw).isoformat()
        except (TypeError, ValueError):
            return None
    if field == "gnomad.af.context":
        # Local decision rules (e.g. PM2) are not upstream changes.
        other = {k: v for k, v in raw.items() if k not in ("rules_sha256", "ac", "an")}
        return {"ac": raw.get("ac"), "an": raw.get("an"), "context_sha256": digest(other)}
    return raw


def _valid_value(field, v):
    if field == "gene.symbol":
        return SHA.fullmatch(v)
    if field == "mane.select":
        return isinstance(v, list) and all(
            len(row) == 2
            and re.fullmatch(r"ENST[0-9]+(?:\.[0-9]+)?", row[0])
            and re.fullmatch(r"N[MR]_[0-9]+(?:\.[0-9]+)?", row[1])
            for row in v
        )
    if field == "literature.retraction":
        return type(v) is bool
    if field == "clinvar.classification":
        return v in (*drift_compare.RANK, "conflicting")
    if field == "clinvar.last_evaluated":
        return date.fromisoformat(v).isoformat() == v
    if field == "clinvar.membership":
        return v in ("present", "absent")
    if field == "gnomad.af":
        return v == "absent" or (type(v) in (float, int) and 0 <= v <= 1)
    if field == "gnomad.af.context":
        return (
            set(v) == {"ac", "an", "context_sha256"}
            and SHA.fullmatch(v["context_sha256"])
            and (v["ac"] is v["an"] is None or (type(v["ac"]) is type(v["an"]) is int and 0 <= v["ac"] <= v["an"]))
        )
    return type(v) is int and 0 <= v <= (4 if field == "clinvar.review_status" else 10**12)


def _severity(field, direction, after):
    if field == "literature.retraction" and after:
        return "RETRACTED"
    if field == "clinvar.classification" and after == "conflicting":
        return "CONFLICT"
    # The ordered scale is public. The sign of support for a claim is decided locally.
    return {"up": "STRENGTHENED", "down": "WEAKENED"}.get(direction, "REVIEW")


def _transition(field, a, b):
    rule = FIELDS[field][0]
    if field == "clinvar.classification":
        return drift_compare.classification_change(a, b)
    if field == "mane.select":
        old, new = ([[stable_id(t) for t in row] for row in values] for values in (a, b))
        if old == new:
            return "mane.select.version", "CHANGED", "lateral"
    if field in ("gene.symbol", "mane.select", "clinvar.variation_id"):
        return rule, "IDENTITY_CHANGED", "lateral"
    if field == "clinvar.membership":
        if (a, b) != ("present", "absent"):
            raise ValueError("unsupported ClinVar membership change")
        return rule, "WITHDRAWN_OR_MERGED", "lateral"
    if field == "literature.retraction" and b:
        return rule, "CONTRADICTED", "lateral"
    ordered = field in ("clinvar.review_status", "clinvar.submitters") or (
        field == "gnomad.af" and "absent" not in (a, b)
    )
    return rule, "CHANGED", drift_compare.direction(a, b) if ordered else "lateral"


def _notice(row, observed):
    field, a, b = row["field"], row["before"], row["after"]
    versions = row["versions"]
    if (
        set(row) != {"field", "keys", "scope", "versions", "before", "after", "rule", "direction", "status"}
        or not all(_valid_value(field, v) for v in (a, b))
        or a == b
        or version_token(versions["from"]) == version_token(versions["to"])
        or (row["rule"], row["status"], row["direction"]) != _transition(field, a, b)
        or (field == "clinvar.variation_id" and row["keys"] != [f"VCV{a:09d}"])
    ):
        raise ValueError("invalid evidence change")
    # A document revision has its own name. Other inputs require an exact provenance fingerprint.
    old, new = (version_token(versions[k]) for k in ("from", "to"))
    for token in (old, new):
        if token.startswith("VCV"):
            key = f"VCV{b:09d}" if field == "clinvar.variation_id" and token == new else row["keys"][0]
            if not token.startswith(key + "."):
                raise ValueError("wrong VCV accession for public observation")
    if old.startswith("VCV") and new.startswith("VCV") and old.split(".")[0] == new.split(".")[0]:
        if int(old.split(".")[1]) >= int(new.split(".")[1]):
            raise ValueError("public observation predates the VCV baseline")
    # Unrelated changes elsewhere in a panel must not rename a versioned VCV bulletin.
    identity = {**row, "versions": [old, new]}
    affected = [
        {
            "package": {"ecosystem": "Biomount", "name": key},
            "versions": [old],
            "ranges": [{"type": "ECOSYSTEM", "events": [{"introduced": old}, {"limit": new}]}],
        }
        for key in row["keys"]
    ]
    return {
        "id": "BM-" + digest(identity),
        "modified": observed + "T00:00:00Z",
        "summary": field + " " + row["status"],
        "affected": affected,
        "database_specific": {
            **row,
            "format": FORMAT,
            "axis": RULES[row["rule"]][0],
            "severity": _severity(field, row["direction"], b),
        },
    }


def _project(item, record, current):
    if item.get("coverage") == "missing_both" or item.get("unmatched_side") == "current":
        return None
    selection = target(item, record)
    if not selection or (item["evidence"] == "clinvar.membership" and item["from"] != "present"):
        return None
    field = item["evidence"]
    versions = {"from": version(item, record), "to": version(item, current, "to")}
    before, after = (value(field, item[k]) for k in ("from", "to"))
    if (
        item["status"] == "NOT_COMPARABLE"
        or before is None
        or after is None
        or None in versions.values()
        or (before != after and version_token(versions["from"]) == version_token(versions["to"]))
    ):
        return {**selection, "value_sha256": None}
    if before == after:
        return {**selection, "value_sha256": digest(before)}
    rule = "gnomad.af.value" if field == "gnomad.af" else item["rule"]
    return {
        **selection,
        "versions": versions,
        "before": before,
        "after": after,
        "rule": rule,
        "direction": item["direction"],
        "status": item["status"],
    }


def observations(record):
    """Use the same normalizers as recheck. Raw observations never leave this process."""
    if record.kind not in ("gene", "variant", "paper", "literature") or record.data.get("status") == "local_miss":
        return
    items = []
    pair = drift.Pair(record, record, {"material_gene_counts": False}, items, [])
    if record.kind == "variant":
        drift_compare.clinvar(pair)
        drift_compare.frequency(pair)
    elif record.kind == "gene":
        drift_compare.gene(pair)
    else:
        drift_compare.literature(pair)
    for item in items:
        if item["evidence"] not in FIELDS or item.get("coverage") == "missing_both":
            continue
        yield item
        if item["evidence"] == "clinvar.classification":
            # The self-comparison emits no membership changes. Index row guards explicitly.
            for field, raw in (("clinvar.membership", "present"), ("clinvar.variation_id", item["variation_id"])):
                yield {**item, "evidence": field, "from": raw, "status": "UNCHANGED"}


def _envelope(stream, observed, baseline, current, anchor, rules, rows):
    workflow._step_id(stream)
    if date.fromisoformat(observed).isoformat() != observed or not all(
        SHA.fullmatch(v) for v in (baseline, current, anchor, rules)
    ):
        raise ValueError("invalid public feed metadata")
    seen, changes, coverage = set(), [], []
    for row in sorted(rows, key=digest):
        if not valid_target(row["field"], row["keys"], row["scope"]):
            raise ValueError("invalid advisory target")
        for key in row["keys"]:
            token = (key, row["field"], digest(row["scope"]))
            if token in seen:
                raise ValueError("ambiguous public observation")
            seen.add(token)
        if "value_sha256" in row:
            if set(row) != {"field", "keys", "scope", "value_sha256"} or (
                row["value_sha256"] is not None and not SHA.fullmatch(row["value_sha256"])
            ):
                raise ValueError("invalid observation coverage")
            coverage.append(row)
        else:
            if set(row["versions"]) != {"from", "to"} or not all(
                set(v) == {"release", "sha256"}
                and len(v["release"]) <= 80
                and RELEASE.fullmatch(v["release"])
                and SHA.fullmatch(v["sha256"])
                for v in row["versions"].values()
            ):
                raise ValueError("invalid advisory release")
            changes.append(_notice(row, observed))
    if not seen:
        raise ValueError("no supported public observations")
    data = {
        "format": FEED,
        "stream": stream,
        "observed": observed,
        "baseline": baseline,
        "current": current,
        "anchor_sha256": anchor,
        "rules_sha256": rules,
        "advisories": changes,
        "coverage": coverage,
    }
    return {**data, "feed_id": digest(data)}


def build(baseline, current, stream, observed, *, public=False, sources=None):
    if not public:
        raise ValueError("explicit --public confirmation required for two public reference snapshots")
    selected = set(sources or SOURCES)
    if not selected <= SOURCES:
        raise ValueError("unknown public evidence source")
    for snap in (baseline, current):
        snap.verify()
        project = body(snap, "project.json")
        if (
            snap.contains_sample_data
            or project.get("privacy") == "private"
            or any(project.get(k) for k in ("claims", "transcriptomes", "spatial"))
        ):
            raise ValueError("public feeds reject claims, private, sample-derived or study snapshots")
    report = drift.compare_verified(baseline, current)
    records = {r.path: r for r in Side(baseline).records}
    latest = {r.path: r for r in Side(current).records}
    rows = {}
    for item in report["items"]:
        if item["baseline_ref"] and item["current_ref"] and source(item["evidence"]) in selected:
            row = _project(item, records[item["baseline_ref"]["record"]], latest[item["current_ref"]["record"]])
            if row:
                rows[digest(row)] = row
    # Bind the fixed public reference to observations and their sources. A new build of
    # the monitor can change the snapshot's execution ID without changing the panel.
    covered = {(tuple(r["keys"]), r["field"], digest(r["scope"])) for r in rows.values()}
    lost = {key for key, field, _ in covered if field == "clinvar.membership"}
    anchor = set()
    for record in records.values():
        for item in observations(record):
            selection = target(item, record)
            if (
                not selection
                or source(item["evidence"]) not in selected
                or item["evidence"] in ("clinvar.membership", "clinvar.variation_id")
            ):
                continue
            anchor.add(digest([selection, version(item, record), value(item["evidence"], item["from"])]))
            key = tuple(selection["keys"])
            if key not in lost and (key, item["evidence"], digest(selection["scope"])) not in covered:
                # A whole record or data source can disappear before per-row comparison.
                row = {**selection, "value_sha256": None}
                rows[digest(row)] = row
    if not anchor:
        raise ValueError("no supported public reference observations")
    return _envelope(
        stream, observed, baseline.id, current.id, digest(sorted(anchor)), report["rules"]["sha256"], rows.values()
    )


def decode(raw, expected=None):
    if len(raw) > LIMIT:
        raise ValueError("public feed exceeds size limit")
    try:
        feed = json.loads(raw)
        rows = list(feed["coverage"])
        for item in feed["advisories"]:
            fields = item["database_specific"]
            rows.append({k: v for k, v in fields.items() if k not in ("format", "axis", "severity")})
        checked = _envelope(
            feed["stream"],
            feed["observed"],
            feed["baseline"],
            feed["current"],
            feed["anchor_sha256"],
            feed["rules_sha256"],
            rows,
        )
        if raw != json_bytes(checked) or (expected is not None and expected != checked["feed_id"]):
            raise ValueError("content or pin mismatch")
        return checked
    except (KeyError, IndexError, TypeError, ValueError, AttributeError, RecursionError, OverflowError) as exc:
        raise ValueError("invalid public feed or digest mismatch") from exc


def verify(root, expected=None):
    path = safe_path(root, "feed.json")
    if set(root.iterdir()) != {path} or not path.is_file() or path.stat().st_size > LIMIT:
        raise ValueError("expected a directory containing only feed.json")
    return decode(path.read_bytes(), expected)
