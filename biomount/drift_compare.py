"""Scientific field comparisons. Every observation is traceable to the two frozen records."""

from . import variants
from .clinvar_variants import FORMAT as VARIANTS
from .drift_records import stable_id, unique_matches
from .drift_schema import threshold
from .local.callability import supports_absence

RANK = {"B": (0, 0), "B/LB": (0, 1), "LB": (1, 1), "VUS": (2, 2),
        "LP": (3, 3), "P/LP": (3, 4), "P": (4, 4)}


def direction(a, b):
    return "up" if b > a else "down" if b < a else "lateral"


def field(pair, rule, name, a, b, *, status="CHANGED", ordered=False, **context):
    if a is None or b is None:
        reason = ("neither snapshot recorded this field" if a is None and b is None else
                  "baseline did not record this field" if a is None else "current did not record this field")
        pair.emit(rule, name, a, b, status="NOT_COMPARABLE", reason=reason, **context)
    elif a == b:
        pair.emit(rule, name, a, b, **context)
    else:
        pair.emit(rule, name, a, b, status=status, direction=direction(a, b) if ordered else "lateral", **context)


def _classifications(pair, old, new):
    context = {"variation_id": old["variation_id"]}
    if old["variation_id"] != new["variation_id"]:
        context["current_variation_id"] = new["variation_id"]
        field(pair, "clinvar.record.membership", "clinvar.variation_id", old["variation_id"], new["variation_id"],
              status="IDENTITY_CHANGED", **context)
    prev, now = old.get("clnsig_class"), new.get("clnsig_class")
    rule = "clinvar.classification.cross_category"
    if prev is None or now is None:
        pair.emit(rule, "clinvar.classification", old.get("clnsig_raw"), new.get("clnsig_raw"),
                  status="NOT_COMPARABLE", reason="classification is missing or outside the supported germline scale", **context)
    elif prev == now:
        pair.emit(rule, "clinvar.classification", prev, now, **context)
    elif "conflicting" in (prev, now):
        pair.emit("clinvar.classification.conflict", "clinvar.classification", prev, now,
                  status="CONTRADICTED" if now == "conflicting" else "CHANGED", direction="lateral", **context)
    else:
        x, y = RANK[prev], RANK[now]
        trend = "up" if x[1] < y[0] else "down" if x[0] > y[1] else "lateral"
        pair.emit(rule, "clinvar.classification", prev, now, status="CHANGED", direction=trend, **context)
    for key, rule, name in (("stars", "clinvar.review.stars", "clinvar.review_status"),
                            ("submitters", "clinvar.submitters", "clinvar.submitters"),
                            ("last_evaluated", "clinvar.last_evaluated", "clinvar.last_evaluated")):
        field(pair, rule, name, old.get(key), new.get(key), ordered=key != "last_evaluated", **context)


def clinvar(pair):
    a, b = pair.left.clinical, pair.right.clinical
    if a is None or b is None:
        field(pair, "clinvar.record.membership", "clinvar.records",
              "recorded" if a is not None else None, "recorded" if b is not None else None)
        return
    for evidence in (a, b):
        ids = [r["variation_id"] for r in evidence["rows"]]
        if len(ids) != len(set(ids)):
            raise ValueError("duplicate VariationID in a frozen projection")
    # A merge can replace an ID. Resolve it only when the remaining VRS match is one-to-one.
    shared, lost, added = unique_matches(a["rows"], b["rows"], lambda row: (row["variation_id"],))
    merged, lost, added = unique_matches(lost, added, lambda row: (row.get("vrs_id"),))
    for old, new in shared + merged:
        _classifications(pair, old, new)
    for row in lost:
        vid = row["variation_id"]
        relocated = pair.relocated(vid)
        if relocated:
            _classifications(*relocated)
            continue
        absent = pair.right.proves_absent(vid)
        pair.emit("clinvar.record.membership", "clinvar.membership", "present", "absent" if absent else None,
                  status="WITHDRAWN_OR_MERGED" if absent else "NOT_COMPARABLE", direction="lateral" if absent else None,
                  reason="absent from all IDs in the complete current release" if absent else
                  "current projection cannot establish release-wide absence", variation_id=vid)
    for row in added:
        vid = row["variation_id"]
        if pair.relocated(vid):
            continue
        absent = pair.left.proves_absent(vid)
        pair.emit("clinvar.record.added", "clinvar.membership", "absent" if absent else None, "present",
                  status="CHANGED" if absent else "NOT_COMPARABLE", direction="lateral" if absent else None,
                  reason="first recorded in the compared releases" if absent else
                  "baseline projection cannot establish release-wide absence", variation_id=vid)
    if not a["rows"] and not b["rows"]:
        same_scope = a.get("complete_release") and b.get("complete_release")
        pair.emit("clinvar.record.membership", "clinvar.records", 0, 0, status=None if same_scope else "NOT_COMPARABLE",
                  reason=None if same_scope else "empty selections with incomplete release coverage")


def _mane(record):
    gene = record.data.get("gene") or {}
    rows = gene.get("mane")
    status = (gene.get("components", {}).get("mane") or {}).get("status")
    if rows is None or (not rows and status != "not_found"):
        return None
    selected = [[m.get("ensembl_transcript"), m.get("refseq_transcript")] for m in rows
                if (m.get("type") or "").replace("_", " ").casefold() == "mane select"]
    return sorted(selected) if all(all(ids) for ids in selected) else None


def _counts(record):
    counts = record.data.get("clinvar_counts")
    if counts is not None:
        return record.data.get("clinvar_count_method"), counts
    evidence = record.clinical
    if not evidence or evidence.get("format") != VARIANTS:
        return None, None
    labels = {"pathogenic": "P", "likely_pathogenic": "LP", "vus": "VUS"}
    return "variant_summary_assembly_exact_class", {k: sum(row["clnsig_class"] == v for row in evidence["rows"])
                                                    for k, v in labels.items()}


def gene(pair):
    x, y = pair.left, pair.right
    field(pair, "hgnc.symbol", "gene.symbol", x.identity.get("symbol"), y.identity.get("symbol"), status="IDENTITY_CHANGED")
    a, b = _mane(x), _mane(y)
    ids_a = [[stable_id(t) for t in row] for row in a] if a is not None else None
    ids_b = [[stable_id(t) for t in row] for row in b] if b is not None else None
    if ids_a != ids_b or a is None or b is None:
        field(pair, "mane.select.transcript", "mane.select", a, b, status="IDENTITY_CHANGED")
    else:
        field(pair, "mane.select.version", "mane.select", a, b)
    method_a, counts_a = _counts(x)
    method_b, counts_b = _counts(y)
    if counts_a is not None and counts_b is not None and method_a != method_b:
        pair.emit("clinvar.gene_counts", "clinvar.gene_counts", counts_a, counts_b, status="NOT_COMPARABLE",
                  reason="counting methods or assembly scope differ")
    else:
        deltas = {}
        if counts_a is not None and counts_b is not None:
            deltas = {k: counts_b[k] - counts_a[k] for k in sorted(counts_a.keys() & counts_b.keys())
                      if isinstance(counts_a[k], int) and isinstance(counts_b[k], int) and counts_a[k] != counts_b[k]}
        field(pair, "clinvar.gene_counts", "clinvar.gene_counts", counts_a, counts_b, **({"delta": deltas} if deltas else {}))
    clinvar(pair)
    a, b = x.data.get("gnomad_constraint") or {}, y.data.get("gnomad_constraint") or {}
    if not a or not b:
        field(pair, "constraint.value", "constraint.metrics", "recorded" if a else None, "recorded" if b else None)
        return
    if a.get("reference_genome", x.side.assembly) != b.get("reference_genome", y.side.assembly):
        pair.emit("constraint.value", "constraint.metrics", None, None, status="NOT_COMPARABLE", reason="different reference assemblies")
        return
    ta, tb = stable_id(a.get("transcript")), stable_id(b.get("transcript"))
    field(pair, "constraint.transcript", "constraint.transcript", ta, tb, status="IDENTITY_CHANGED")
    if ta != tb and ta and tb:
        pair.emit("constraint.value", "constraint.metrics", None, None, status="NOT_COMPARABLE", reason="different constraint transcripts")
        return
    if ta and ta == tb and a.get("transcript") != b.get("transcript"):
        field(pair, "constraint.transcript.version", "constraint.transcript_version", a["transcript"], b["transcript"])
    for k in ("LOEUF", "pLI", "mis_z"):
        old, new = a.get(k), b.get(k)
        declared = pair.thresholds("constraint_thresholds", x.identity.get("symbol")).get("LOEUF") if k == "LOEUF" else None
        rule = "constraint.value"
        if old is not None and new is not None and declared is not None:
            _, limit = threshold(declared)
            if (old < limit) != (new < limit):
                rule = "constraint.loeuf.threshold"
        field(pair, rule, "constraint." + k, old, new, ordered=True, **({"threshold": declared} if declared is not None else {}))


def _af(data, stratum, identity=None):
    coverage = data.get("coverage", {}).get(stratum)
    if coverage == "not_in_release_slice":
        proof = data.get("absence_basis") or {}
        assay = (data.get("coverage_details") or {}).get(stratum, {})
        interval = proof.get("interval")
        if (proof.get("method") != "callable-normalized-region-v1" or stratum not in proof.get("strata", [])
                or not proof.get("vrs_id") or not proof.get("refget") or not supports_absence(assay, interval)):
            return None
        if identity is not None:
            spdi = identity.get("spdi") or ""
            if (not variants.SPDI.fullmatch(spdi) or any(proof[k] != identity.get(k) for k in ("vrs_id", "refget"))):
                return None
            try:
                edit = variants.parse_edit(spdi, data["reference_assembly"])
            except (KeyError, ValueError):
                return None
            if list(variants.footprint(spdi, edit.contig)) != interval or edit.contig.refget != proof["refget"]:
                return None
        return "absent"
    if coverage == "observed" or (stratum == "joint" and (coverage or "").startswith("reported_in_")):
        counts = data.get("combined" if stratum == "joint" else stratum) or {}
        return counts.get("af") if counts.get("an") != 0 else None
    return None


def _meets(value, condition):
    operator, limit = threshold(condition)
    if value == "absent":
        return True if operator == "absent_or_below" else None
    return value >= limit if operator == "at_or_above" else value < limit


def frequency(pair):
    a, b = pair.left.data.get("population_frequency") or {}, pair.right.data.get("population_frequency") or {}
    if (not a or not b or not a.get("dataset") or a.get("dataset") != b.get("dataset")
            or a.get("reference_assembly") != pair.left.side.assembly or b.get("reference_assembly") != pair.right.side.assembly):
        pair.emit("gnomad.af.value", "gnomad.af", a.get("dataset"), b.get("dataset"), status="NOT_COMPARABLE",
                  reason="missing coverage or incompatible gnomAD datasets/assemblies")
        return
    symbols = {t["gene_symbol"] for record in (pair.left, pair.right) for row in record.data.get("results", [])
               for t in row.get("transcripts", []) if t.get("gene_symbol")}
    symbols.update(g for record in (pair.left, pair.right) for row in (record.clinical or {}).get("rows", [])
                   for g in row.get("genes", []))
    declarations = {}
    if not symbols and set(pair.options.get("frequency_thresholds", {})) - {"default"}:
        pair.emit("gnomad.af.threshold", "gnomad.af.gene_threshold", None, None, status="NOT_COMPARABLE",
                  reason="gene-specific thresholds require a recorded gene assignment")
    for symbol in sorted(symbols) or [None]:
        for name, value in pair.thresholds("frequency_thresholds", symbol).items():
            if value is not None:
                declarations.setdefault((name, value), []).append(symbol)
    strata = sorted({k for data in (a, b) for k, coverage in data.get("coverage", {}).items()
                     if coverage not in (None, "not_local", "not_requested")})
    if not strata:
        pair.emit("gnomad.af.value", "gnomad.af", None, None, status="NOT_COMPARABLE", reason="missing stratum coverage")
    for stratum in strata:
        old, new = _af(a, stratum, pair.left.identity), _af(b, stratum, pair.right.identity)
        crossings = []
        if old is not None and new is not None:
            for (label, declared), genes in declarations.items():
                first, second = _meets(old, declared), _meets(new, declared)
                if None not in (first, second) and first != second:
                    crossings.append({"name": label, "value": declared, "genes": genes})
        rule = "gnomad.af.threshold" if crossings else "gnomad.af.value"
        field(pair, rule, "gnomad.af", old, new, stratum=stratum, ordered=isinstance(old, (int, float)) and
              isinstance(new, (int, float)), **({"thresholds_crossed": crossings} if crossings else {}))


def variant(pair):
    clinvar(pair)
    frequency(pair)
    a, b = pair.left.data.get("results", []), pair.right.data.get("results", [])
    if len(a) != 1 or len(b) != 1 or any(row.get("annotation_status") != "annotated" for row in (a[0], b[0])):
        pair.emit("vep.consequence", "vep.annotation", None, None, status="NOT_COMPARABLE", reason="no comparable VEP annotation")
        return
    a, b = a[0], b[0]
    versions = pair.versions("vep")
    va, vb = versions["from"], versions["to"]
    if va is not None and vb is not None and va != vb:
        pair.emit("vep.release", "vep.release", va, vb, status="VERSION_ONLY")
    field(pair, "vep.consequence", "vep.consequence", a.get("most_severe_consequence"), b.get("most_severe_consequence"))
    def transcripts(row):
        result = {}
        for t in row.get("transcripts", []):
            if t.get("transcript_id"):
                key = stable_id(t["transcript_id"])
                if key in result and result[key] != t:
                    return None
                result[key] = t
        return result
    x, y = transcripts(a), transcripts(b)
    if x is None or y is None:
        pair.emit("vep.mane.transcript", "vep.mane.transcript", None, None, status="NOT_COMPARABLE",
                  reason="ambiguous transcript projection")
        return
    def mane(rows):
        return sorted((key, stable_id(str(t["mane_select"]))) for key, t in rows.items() if t.get("mane_select"))
    field(pair, "vep.mane.transcript", "vep.mane.transcript", mane(x) or None, mane(y) or None, status="IDENTITY_CHANGED")
    for tx in sorted(x.keys() & y.keys()):
        old, new = x[tx], y[tx]
        if old["transcript_id"] != new["transcript_id"] and (old.get("mane_select") or new.get("mane_select")):
            field(pair, "vep.mane.version", "vep.transcript_version", old["transcript_id"], new["transcript_id"], transcript=tx)
        for key in ("sift", "polyphen"):
            field(pair, "vep.prediction", "vep." + key, old.get(key), new.get(key), transcript=tx)
        if old.get("mane_select") and new.get("mane_select"):
            if stable_id(str(old["mane_select"])) != stable_id(str(new["mane_select"])):
                pair.emit("vep.mane.hgvs", "vep.hgvs", None, None, status="NOT_COMPARABLE",
                          reason="different MANE reference transcripts", transcript=tx)
                continue
            for key in ("hgvsc", "hgvsp"):
                before, after = old.get(key), new.get(key)
                rule = "vep.mane.hgvs"
                if before and after and before != after:
                    ref_a, sep_a, desc_a = before.partition(":")
                    ref_b, sep_b, desc_b = after.partition(":")
                    if sep_a and sep_b and stable_id(ref_a) == stable_id(ref_b) and desc_a == desc_b:
                        rule = "vep.mane.version"
                field(pair, rule, "vep." + key, before, after, transcript=tx)


def literature(pair):
    a, b = pair.left.data.get("papers"), pair.right.data.get("papers")
    if a is None or b is None:
        field(pair, "literature.retraction", "literature.retraction", "recorded" if a is not None else None,
              "recorded" if b is not None else None)
        return
    from .local.literature import paper_key
    def keys(p):
        return tuple(paper_key(str(p[k])) if p.get(k) else None for k in ("pmid", "openalex_id", "doi"))
    matched, lost, added = unique_matches(a, b, keys)
    for old, new in matched:
        old_flag, new_flag = old.get("is_retracted"), new.get("is_retracted")
        field(pair, "literature.retraction", "literature.retraction", old_flag, new_flag,
              status="CONTRADICTED" if new_flag is True else "CHANGED", paper=next(filter(None, keys(new))))
    for old, new in [(p, {}) for p in lost] + [({}, p) for p in added]:
        field(pair, "literature.retraction", "literature.retraction", old.get("is_retracted"), new.get("is_retracted"),
              paper=next(filter(None, keys(old or new)), "unidentified"), unmatched_side="baseline" if old else "current")


def spatial(pair):
    """Compare a single capture area, keeping its reference and pixel frame explicit."""
    a, b = pair.left.data, pair.right.data
    ref_a, ref_b = a["reference"], b["reference"]
    hashes = ("reference_fasta_sha256", "reference_gtf_sha256")
    unknown_ref = (any(not r.get("release") and not all(r.get(k) for k in hashes) for r in (ref_a, ref_b))
                   or (ref_a.get("release") is None) != (ref_b.get("release") is None)
                   or any((k in ref_a) != (k in ref_b) for k in hashes))
    frames = a["frame"], b["frame"]
    unknown_frame = (frames[0]["image_sha256"] is None) != (frames[1]["image_sha256"] is None)

    def compare(name, before, after, *, blocked=None, identity=False, lost=False):
        rule = "spatial." + name
        if blocked and before is not None and after is not None:
            pair.emit(rule, rule, None, None, status="NOT_COMPARABLE", reason=blocked, **({"coverage_lost": True} if lost else {}))
        else:
            field(pair, rule, rule, before, after, status="IDENTITY_CHANGED" if identity else "CHANGED",
                  ordered=type(before) is int and type(after) is int)

    compare("reference", ref_a, ref_b, identity=True, blocked="incomplete reference identity" if unknown_ref else None,
            lost=any(ref_a.get(k) and not ref_b.get(k) for k in (*hashes, "release")))
    compare("frame", *frames, identity=True, blocked="asymmetric image fingerprint coverage" if unknown_frame else None,
            lost=unknown_frame and bool(frames[0]["image_sha256"]))
    compare("pipeline", a["pipeline_version"], b["pipeline_version"], identity=True)
    compare("barcodes", a["barcodes_sha256"], b["barcodes_sha256"], identity=True)
    compare("total_spots", a["total_spots"], b["total_spots"])
    blocked = None
    if unknown_ref or ref_a != ref_b:
        blocked = "reference packages differ or are insufficiently identified"
    elif unknown_frame or frames[0] != frames[1]:
        blocked = "capture coordinate frames differ or are insufficiently identified"
    elif a["pipeline_version"] != b["pipeline_version"]:
        blocked = "processing pipeline versions differ"
    elif a["barcodes_sha256"] != b["barcodes_sha256"]:
        blocked = "capture areas have different barcode populations"
    for name, key in (("geometry", "geometry_sha256"), ("scale", "scale"), ("tissue_mask", "tissue_mask_sha256"),
                      ("tissue_spots", "tissue_spots")):
        missing_scale = key == "scale" and a[key].keys() != b[key].keys()
        compare(name, a[key], b[key], blocked=blocked or ("different scale-factor coverage" if missing_scale else None),
                lost=missing_scale and bool(a[key].keys() - b[key].keys()))
    x, y = a["regions"], b["regions"]
    if x is not None or y is not None:
        va, vb = (r["vocabulary"] if r else None for r in (x, y))
        compare("region_vocabulary", va, vb, identity=True)
        region_context = None
        unobserved = any(r is not None and r["annotated_spots"] == 0 for r in (x, y))
        if unobserved:
            region_context = "region annotation has no observed spots"
        elif va and vb and va != vb:
            region_context = "region vocabularies differ"
        elif a["geometry_sha256"] != b["geometry_sha256"]:
            region_context = "region assignments use different spot geometry"
        compare("regions", x, y, blocked=blocked or region_context,
                lost=bool(x and y and x["annotated_spots"] and not y["annotated_spots"]))
