"""Audit curated germline evidence in exact allele context. No automatic clinical classification."""

from collections import Counter, defaultdict
import re

from . import advisory_audit, predicate_core, study_tables, vcf_projection as vcf
from .belnap import Truth, combine
from .radar_records import allele_key

FAF = ("fafmax_faf95_max", "fafmax_faf95_max_joint", "fafmax_faf95_max_exomes",
       "fafmax_faf95_max_genomes", "faf95_popmax")
_ANCESTRY = {k: k.replace("faf95_max", "faf95_max_gen_anc") for k in FAF if "faf95_max" in k}
_TAGS = {"AF", "CLNSIG", "CSQ", "REVEL", *FAF, *_ANCESTRY.values()}
# Tavtigian et al., PMID 32720330. PP3/BP4 are reserved to prevent stacking predictors.
_POINTS = {"PVS1": 8, **{f"PS{i}": 4 for i in range(1, 5)}, **{f"PM{i}": 2 for i in range(1, 7)},
           "PP1": 1, "PP2": 1, "PP4": 1, **{f"BS{i}": -4 for i in range(1, 5)},
           "BP1": -1, "BP2": -1, "BP3": -1, "BP5": -1, "BP7": -1}


def revel_points(score):
    """Pejaver et al., PMID 36413997, Table 2. Apply only to a selected missense transcript."""
    if not predicate_core.is_number(score) or not 0 <= score <= 1:
        raise ValueError("invalid REVEL score")
    for upper, score_points in ((.003, -8), (.016, -4), (.183, -2), (.290, -1)):
        if score <= upper:
            return score_points
    for lower, score_points in ((.932, 4), (.773, 2), (.644, 1)):
        if score >= lower:
            return score_points
    return 0


def odds(points, prior):
    """Independent-evidence illustration, preserving positive and negative subtotals."""
    if not predicate_core.is_number(prior) or not 0 < prior < 1:
        raise ValueError("expected 0 < prior < 1")
    positive = sum(v for v in points.values() if v > 0)
    negative = sum(v for v in points.values() if v < 0)
    conflict = bool(positive and negative)
    ratio = 350. ** ((positive + negative) / 8)
    posterior = ratio * prior / (1 - prior + ratio * prior)
    return dict(points=points, pathogenic_points=positive, benign_points=negative,
                likelihood_ratio=None if conflict or not points else ratio,
                posterior=None if conflict or not points else posterior, prior=prior,
                evidence=Truth(int(bool(positive)) + 2 * int(bool(negative))).name)


def _probability(value):
    number = predicate_core._cell(value, True, "AF")
    if number is None and value != ".":
        raise ValueError("use VCF missing-value syntax")
    return number


def _vep_alleles(ref, alt, alleles):
    """VEP may leave all ALTs anchored, trim one common anchor, or minimize an edit."""
    left, right = ref, alt
    while left and right and left[0] == right[0]:
        left, right = left[1:], right[1:]
    while left and right and left[-1] == right[-1]:
        left, right = left[:-1], right[:-1]
    forms = {alt, right or "-"}
    if all(a == "*" or a[0] == ref[0] for a in alleles) and any(
            len(a) != len(ref) for a in alleles if a != "*"):
        forms.add(alt[1:] or "-")
    return forms


def _annotations(value, fields, ref, alleles, index):
    """Check both the alternate number and VEP's possibly trimmed allele string."""
    if not fields or len(set(fields)) != len(fields) or not ({"Allele", "ALLELE_NUM"} & set(fields)):
        raise ValueError("missing or duplicate CSQ fields")
    alt = alleles[index]
    forms = _vep_alleles(ref, alt, alleles)
    for part in value.split(","):
        if part == ".":
            continue
        cells = part.split("|")
        if len(cells) != len(fields):
            raise ValueError("CSQ does not match declared columns")
        row = dict(zip(fields, cells))
        if (row.get("ALLELE_NUM", str(index + 1)) != str(index + 1) or row.get("Allele", alt) not in forms):
            raise ValueError("CSQ allele conflicts with VCF")
        if "ALLELE_NUM" not in fields and any(
                row["Allele"] in _vep_alleles(ref, a, alleles) for a in alleles if a not in (alt, "*")):
            raise ValueError("ambiguous trimmed CSQ allele, provide ALLELE_NUM")
        yield row


def _sites(path, assembly, omitted, include=None):
    declarations, lengths, width, opaque = {}, {}, 0, False
    chosen = assembly
    with vcf._lines(path, None, assembly, ()) as lines:
        for line_no, line in enumerate(lines, 1):
            line = line.rstrip("\r\n")
            if not width and line.startswith("##"):
                if advisory_audit._DECLARATION.match(line):
                    chosen, unknown = advisory_audit._vcf_build(line, chosen, assembly is not None, lengths)
                    opaque |= unknown
                vcf._declare(line, declarations)
                continue
            cells = line.split("\t")
            if not width:
                if (cells[:8] != "#CHROM POS ID REF ALT QUAL FILTER INFO".split()
                        or len(cells) > 8 and cells[8] != "FORMAT"):
                    raise ValueError("invalid VCF header")
                if not chosen or opaque and (not assembly or len(lengths) < 2 or not all(lengths.values())):
                    raise ValueError("cannot establish VCF assembly")
                width = len(cells)
                continue
            if len(cells) != width or not re.fullmatch(r"[A-Za-z0-9_.]+", cells[0]):
                raise ValueError("invalid primary VCF record")
            if not re.fullmatch(r"(?:chr)?(?:[1-9]|1[0-9]|2[012]|X|Y|MT)", cells[0]):
                omitted["nonprimary_contig"] += 1
                continue
            chrom, pos, _, ref, alts, _, flag, raw = cells[:8]
            if alts == ".":
                omitted["reference_only"] += 1
                continue
            alleles = alts.split(",")
            if any(len(x) > 200 for x in [ref, *alleles]):
                omitted["long_allele"] += 1
                continue
            if (not re.fullmatch("[1-9][0-9]{0,8}", pos) or len(set(alleles)) != len(alleles) or ref in alleles
                    or not re.fullmatch("[ACGT]{1,200}", ref)
                    or not all(a == "*" or re.fullmatch("[ACGT]{1,200}", a) for a in alleles)):
                raise ValueError("expected distinct literal alleles")
            for i, alt in enumerate(alleles):
                # Count the reserved spanning-deletion slot for Number=A/R and
                # ALLELE_NUM, but never turn it into a literal variant.
                if alt == "*":
                    omitted["spanning_deletion"] += 1
                    continue
                key = allele_key(chosen, chrom, pos, ref, alt)
                if include is not None and key not in include:
                    continue
                info = vcf._info(raw, declarations)
                values = {}
                for name in sorted(info.keys() & _TAGS):
                    if name not in declarations:
                        raise ValueError("undeclared evidence INFO field")
                    count, kind, fields = declarations[name]
                    text = name in ("CSQ", "CLNSIG") or name in _ANCESTRY.values()
                    if kind != ("String" if text else "Float"):
                        raise ValueError("unexpected evidence INFO type")
                    if name not in ("CSQ", "CLNSIG") and (
                            count not in ("A", "R", "1") or count == "1" and len(alleles) > 1):
                        raise ValueError("expected allele-specific numeric INFO")
                    value = vcf._value("INFO." + name, info, declarations, alleles, i)
                    if name == "CSQ":
                        values[name] = list(_annotations(value, fields, ref, alleles, i))
                    elif text:
                        values[name] = predicate_core._cell(value, False, "INFO." + name)
                    else:
                        values[name] = _probability(value)
                yield key, (line_no, flag, values)
    if not width:
        raise ValueError("missing VCF header")


def _unique(records):
    rows = {}
    for key, row in records:
        if key in rows:
            raise ValueError("duplicate normalized VCF identity")
        rows[key] = row
    return rows


def _revel(values):
    rows = values.get("CSQ", [])
    candidates = [r for r in rows if "missense_variant" in r.get("Consequence", "").split("&")
                  and r.get("Feature_type", "Transcript") == "Transcript"]
    if len(rows) > 1:
        candidates = [r for r in candidates if r.get("MANE_SELECT") not in (None, "", "-", ".")]
    if len(candidates) != 1:
        return None, None
    row = candidates[0]
    transcript = row.get("MANE_SELECT")
    if transcript in (None, "", "-", "."):
        transcript = row.get("Feature")
    if not transcript or not re.fullmatch(r"(?:NM_|ENST)[0-9]+(?:\.[0-9]+)?", transcript):
        return None, None
    provided = _probability(row.get("REVEL") or ".")
    # A site-only score cannot be assigned to one transcript among several.
    site = values.get("REVEL") if len(rows) == 1 else None
    if site is not None and provided is not None and provided != site:
        raise ValueError("site and transcript REVEL disagree")
    return transcript, provided if provided is not None else site


def curated(path, sites):
    _, annotations = study_tables.table(path, ("evidence_id",))
    points, seen = defaultdict(dict), defaultdict(set)
    for _, row in annotations.values():
        key, code, group = row["allele"], row["criterion"], row["independence_group"]
        group = group.strip().casefold()
        if (key not in sites or code not in _POINTS or code in points[key]
                or group in {"", "na", "null", ".", "predictor"} or group in seen[key]):
            raise ValueError("unknown allele, unsupported criterion or repeated evidence")
        points[key][code] = _POINTS[code]
        seen[key].add(group)
    return points


def run(path, sources, settings):
    assembly = settings["assembly"] or None
    omitted, pop_omitted = Counter(), Counter()
    sites = _unique(_sites(path, assembly, omitted))
    if not sites:
        raise ValueError("empty VCF")
    population = _unique(_sites(sources["population"], assembly, pop_omitted, sites)) if "population" in sources else {}
    if "population" in sources and not population:
        raise ValueError("no exact matched population alleles in the same assembly")
    extra = curated(sources["criteria"], sites) if "criteria" in sources else {}
    calls, counts = [], Counter()
    for key, (line, flag, info) in sites.items():
        pop_line, pop_filter, pop = population.get(key, (None, None, {}))
        faf = {k: r[k] for r in (info, pop) for k in FAF if r.get(k) is not None}
        if any(info.get(k) is not None and pop.get(k) is not None and info[k] != pop[k]
               for k in (*FAF, *_ANCESTRY.values())):
            raise ValueError("disagreeing population records")
        maximum = max(faf.values(), default=None)
        maxima = [dict(field=k, genetic_ancestry=pop.get(_ANCESTRY.get(k)) or info.get(_ANCESTRY.get(k)))
                  for k in sorted(faf) if faf[k] == maximum]
        transcript, score = _revel(info)
        points = dict(extra.get(key, {}))
        if score is not None and (n := revel_points(score)):
            points["PP3" if n > 0 else "BP4"] = n
        stats = odds(points, settings["prior"])
        label = info.get("CLNSIG")
        disputed = any(x.strip().replace("_", " ").casefold().startswith("conflicting ")
                       for x in re.split(r"[|,;/]", label or ""))
        af = info.get("AF")
        common = (af is not None and af > settings["max_observed_af"]
                  or maximum is not None and maximum > settings["max_faf95"])
        filtered = flag not in ("PASS", ".") or pop_filter not in (None, "PASS", ".")
        missing = maximum is None or not points or "population" in sources and pop_line is None
        if common or filtered or disputed or missing:
            stats["posterior"] = None
        verdict = ("falsified" if common or filtered else "conflicted" if disputed or stats["evidence"] == "conflicted"
                   else "undetermined" if missing else "supported")
        counts[verdict] += 1
        calls.append(dict(allele=key, line=line, status=verdict, af=af, faf95_max=maximum, faf95_sources=maxima,
                          fields=faf, clinical_dispute=disputed,
                          clnsig=label, transcript=transcript, revel=score, annotations=len(info.get("CSQ", [])),
                          population_line=pop_line, filtered=filtered, common=common, **stats))
    states = [v["status"] for v in calls] + ([None] if omitted else [])
    return dict(status=combine("all", states).name, omitted=dict(omitted), population_omitted=dict(pop_omitted),
                counts=dict(counts), alleles=calls, references=["PMID:32720330", "PMID:36413997"])
