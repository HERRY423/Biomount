"""Replay a frozen, single-chromosome VEP comparison. No network calls or clinical labels as truth."""

import argparse
from collections import Counter
from hashlib import sha256
import gzip
import json
from pathlib import Path
import re
import subprocess
import tempfile


PLAN = json.loads(Path(__file__).with_name("vep-plan.json").read_bytes())


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def read_sites(lines):
    for line in lines:
        if line.startswith("#"):
            continue
        chrom, pos, vid, ref, alt, _, _, info = line.rstrip("\r\n").split("\t")[:8]
        fields = dict(field.split("=", 1) for field in info.split(";") if "=" in field)
        yield chrom, int(pos), vid, ref, alt, fields


def select(lines):
    candidates = {label: [] for label in PLAN["strata"]}
    for chrom, pos, vid, ref, alt, fields in read_sites(lines):
        label = fields.get("CLNSIG")
        rs = fields.get("RS", "")
        gene = fields.get("GENEINFO", "").split(":", 1)[0]
        if (label not in candidates or chrom != "1" or not re.fullmatch("[ACGT]{2}", ref + alt)
                or ref == alt or not rs.isdecimal() or not vid.isdecimal()
                or "missense_variant" not in fields.get("MC", "")
                or not gene or "|" in fields["GENEINFO"] or gene == "PCSK9" or 55039864 <= pos <= 55040000):
            continue
        candidates[label].append((sha256(("vep1:" + vid).encode()).hexdigest(), gene, "rs" + rs, pos, vid, ref, alt))
    keys, seen = [], set()
    for label, rows in candidates.items():
        genes = set()
        for _, gene, rs, pos, vid, ref, alt in sorted(rows):
            if gene in genes or rs in seen:
                continue
            genes.add(gene)
            seen.add(rs)
            keys.append(dict(id=rs, pos=pos, ref=ref, alt=alt, label=label, gene=gene, vid=vid))
            if len(genes) == PLAN["per_stratum"]:
                break
        require(len(genes) == PLAN["per_stratum"], "short ClinVar stratum")
    return keys


def panel(path):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        rows = []
        for line in f:
            if not line.startswith("#"):
                rows.append(line)
                if len(rows) == PLAN["prefix_records"]:
                    break
    require(len(rows) == PLAN["prefix_records"], "incomplete prefix")
    return select(rows)


def population(path):
    raw = path.read_bytes()
    require(sha256(raw).hexdigest() == PLAN["population_sha256"], "unexpected population VCF")
    header = next(line for line in raw.decode().splitlines() if line.startswith("##INFO=<ID=vep,"))
    # v4.0 declares 46 fields, the scored rows contain 48. Use only the prefix through
    # MANE_SELECT and check the versioned pair independently in both directions.
    columns = header.split("Format: ")[1].split('"')[0].split("|")[:26]
    require(columns[-1] == "MANE_SELECT", "unrecognized VEP prefix")
    sites = []
    for chrom, pos, rs, ref, alt, fields in read_sites(raw.decode().splitlines()):
        require(chrom == "chr1" and re.fullmatch(r"rs[0-9]+", rs), "unexpected population key")
        value = fields.get("revel_max")
        pairs = []
        # Only inspect the scored SNVs. One insertion embeds commas inside LoF_info.
        for annotation in (fields["vep"].split(",") if value else []):
            require(len(annotation.split("|")) == 48, "unexpected scored VEP width")
            row = dict(zip(columns, annotation.split("|")))
            if row["MANE_SELECT"] and "missense_variant" in row["Consequence"].split("&"):
                require(row["Allele"] == alt, "unexpected MANE allele")
                pairs.append((row["HGVSc"].split(":")[0], row["MANE_SELECT"]))
        sites.append(dict(id=rs, pos=pos, ref=ref, alt=alt, maximum=float(value) if value else None, pairs=pairs))
    return sites


def requests(sites):
    """Paths for an opt-in recheck. The raw API data are kept outside the distribution."""
    plan = {s["id"]: "vep/human/id/" + s["id"] for s in sites}
    plan.update(release="info/data", window="sequence/region/human/" + PLAN["window"])
    config = dict(base_url="https://rest.ensembl.org",
                  headers={"Content-Type": "application/json", "Accept": "application/json"})
    result = {key + ".json": dict(**config, path=path, params=PLAN["params"] if key.startswith("rs") else {})
              for key, path in sorted(plan.items())}
    snvs = [s for s in sites if len(s["alt"]) == 1]
    result["region.json"] = dict(**config, path="vep/human/region", method="POST", params=PLAN["params"],
                                 json_body={"variants": [variant_text(s) for s in snvs]})
    regions = sorted({"1:{pos}..{pos}:1".format(**s) for s in snvs})
    for i in range(0, len(regions), 40):
        result[f"bases-{i//40}.json"] = dict(**config, path="sequence/region/human", method="POST",
                                            json_body={"regions": regions[i:i + 40]})
    return result


def variant_text(site):
    return "1 {pos} . {ref} {alt} . . .".format(**site)


def validate_bases(sites, sequences):
    expected = {("chromosome:GRCh38:1:{pos}:{pos}:1".format(**s), s["ref"]) for s in sites}
    observed = {(x["id"], x["seq"]) for x in sequences}
    require(len({key for key, _ in observed}) == len(sequences) and observed == expected,
            "unverified reference bases")
    return len(expected)


def edited(sequence, pos, ref, alt):
    i = pos - 55039864
    require(0 <= i <= len(sequence) - len(ref) and sequence[i:i + len(ref)] == ref, "reference mismatch")
    return sequence[:i] + alt + sequence[i + len(ref):]


def match(site, response, sequence, *, region=False):
    """Match before consulting any score. Keep the insertion check separate from SNV scoring."""
    submitted, identifier = (variant_text(site), ".") if region else (site["id"], site["id"])
    records = [v for v in response if v["input"] == submitted and identifier == v["id"] and v["strand"] == 1
               and v["seq_region_name"] == "1" and v["assembly_name"] == "GRCh38"]
    require(len(records) == 1, "ambiguous mapping")
    variant = records[0]
    ref, *alts = variant["allele_string"].split("/")
    pos, alt = site["pos"], site["alt"]
    if len(alt) > 1:
        require(ref == "-" and len(alts) == 1 and variant["start"] == variant["end"] + 1, "not an insertion")
        require(edited(sequence, pos, site["ref"], alt) ==
                edited(sequence, variant["start"], "", alts[0]), "different edited sequence")
        return variant["end"] - pos
    require(pos == variant["start"] == variant["end"] and ref == site["ref"] and alts.count(alt) == 1,
            "locus or allele mismatch")
    transcripts = variant.get("transcript_consequences", [])
    rows = [t for t in transcripts if t["variant_allele"] == alt]
    require(bool(rows), "no consequences for exact allele")
    scored = [t["revel"] for t in transcripts if t.get("revel") is not None]
    return dict(site=site, rows=rows, first=scored[0] if scored else None,
                maximum=max(scored, default=None), multiallelic=len(alts) > 1)


def mane(record):
    return sorted((t["transcript_id"], t["mane_select"], sorted(t["consequence_terms"]), t.get("revel"))
                  for t in record["rows"] if t.get("mane_select"))


def selected(rows):
    qualifying = [t for t in rows if "missense_variant" in t["consequence_terms"]
                  and (len(rows) == 1 or t.get("mane_select"))]
    if len(qualifying) != 1:
        return None, None
    t = qualifying[0]
    return t.get("mane_select") or t["transcript_id"], t.get("revel")


def points(score):
    if score is None:
        return {}
    require(type(score) in (float, int) and 0 <= score <= 1, "bad score")
    # Independent interval lookup with inclusive outer boundaries.
    for lower, upper, weight in ((0, .003, -8), (0, .016, -4), (0, .183, -2), (0, .29, -1),
                                 (.932, 1, 4), (.773, 1, 2), (.644, 1, 1)):
        if lower <= score <= upper:
            return {"PP3" if weight > 0 else "BP4": weight}
    return {}


HEADER = """##fileformat=VCFv4.2
##reference=GRCh38
##INFO=<ID=CSQ,Number=.,Type=String,Description="VEP projection. Format: Allele|Consequence|Feature|MANE_SELECT|REVEL|ALLELE_NUM">
##INFO=<ID=REVEL,Number=1,Type=Float,Description="Site-only control">
##INFO=<ID=CLNSIG,Number=1,Type=String,Description="Original ClinVar aggregate">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
"""


def project(record, mode):
    site, rows = record["site"], record["rows"]
    if mode == "reverse":
        rows = rows[::-1]
    elif mode == "duplicate":
        rows = rows + rows
    elif mode == "contradict":
        # Synthetic perturbation. Never count these altered scores as upstream observations.
        rows = rows + [dict(t, revel=.999 if t["revel"] != .999 else .001)
                       for t in rows if t.get("revel") is not None]
    csq = []
    for t in rows:
        value = "" if mode == "site" or t.get("revel") is None else str(t["revel"])
        cells = [site["alt"], "&".join(t["consequence_terms"]), t["transcript_id"],
                 t.get("mane_select", ""), value, "1"]
        require(all(re.fullmatch(r"[A-Za-z0-9.&_+-]*", x) for x in cells), "unsafe VEP field")
        csq.append("|".join(cells))
    info = "CSQ=" + ",".join(csq)
    if "label" in site:
        info += ";CLNSIG=" + site["label"]
    scores = [t["revel"] for t in rows if t.get("revel") is not None]
    if mode == "site" and scores:
        info += ";REVEL=" + str(max(scores))
    return "\t".join(["1", str(site["pos"]), site["id"], site["ref"], site["alt"], ".", "PASS", info]) + "\n"


def invoke(bm, vcf, population_file=None):
    args = [str(bm), "--mode", "offline", "pack", "run", "acmg/clingen-svi-bayesian", str(vcf)]
    if population_file:
        args.extend(["--source", "population=" + str(population_file)])
    result = json.loads(subprocess.check_output(args))["result"]
    require(not result["omitted"], "missing projected rows")
    return result["alleles"]


def compare(bm, data, population_file):
    expected = [selected(rec["rows"]) for rec in data]
    scores = [value for _, value in expected]
    result = dict(exact_snvs=len(data), multiple_alternates=sum(r["multiallelic"] for r in data),
                  projection_sha256=sha256("".join(project(r, "observed") for r in data).encode()).hexdigest(),
                  multiple_transcripts=sum(len(r["rows"]) > 1 for r in data),
                  annotations=sum(len(r["rows"]) for r in data),
                  selected=sum(bool(pair[0]) for pair in expected),
                  scored=sum(x is not None for x in scores),
                  weights=Counter(str(next(iter(points(x).values()), 0)) for x in scores if x is not None))
    for shortcut in ("first", "maximum"):
        result[shortcut + "_per_id"] = dict(
            score_errors=sum(v != r[shortcut] for v, r in zip(scores, data)),
            unsupported_assignments=sum(v is None and r[shortcut] is not None for v, r in zip(scores, data)),
            point_errors=sum(points(v) != points(r[shortcut]) for v, r in zip(scores, data)))
    if population_file:
        concordant, paired = 0, 0
        for record, (transcript, score) in zip(data, expected):
            if score is not None:
                site = record["site"]
                feature, = [t["transcript_id"] for t in record["rows"] if t.get("mane_select") == transcript]
                paired += set(site["pairs"]) == {(feature, transcript), (transcript, feature)}
                concordant += score == site["maximum"]
        result.update(reciprocal_mane=paired, same_as_max=concordant)
    reports = {}
    with tempfile.TemporaryDirectory() as folder:
        vcf = Path(folder) / "annotations.vcf"
        for mode in ("observed", "reverse", "duplicate", "site", "contradict"):
            vcf.write_bytes((HEADER + "".join(project(r, mode) for r in data)).encode())
            calls = invoke(bm, vcf, population_file)
            require(len(calls) == len(data), "incomplete comparison")
            for rec, call, (tx, score) in zip(data, calls, expected):
                site = rec["site"]
                require(call["allele"] == "GRCh38:1-{pos}-{ref}-{alt}".format(**site), "changed identity")
                if population_file:
                    require(call["population_line"] is not None, "unmatched population row")
                else:
                    require(call["clnsig"] == site["label"] and call["posterior"] is None,
                            "lost assertion or incomplete evidence promoted")
                if mode == "site" and len(rec["rows"]) > 1:
                    score = None
                if mode == "contradict" and score is not None:
                    tx, score = None, None
                require((call["transcript"], call["revel"], call["points"]) == (tx, score, points(score)),
                        "unexpected transcript or score")
                if not points(score):
                    require(call["posterior"] is None, "posterior without points")
            reports[mode] = calls
    require(reports["observed"] == reports["duplicate"] == reports["reverse"], "order or duplicate effect")
    result.update(states=Counter(r["status"] for r in reports["observed"]),
                  multi_transcript_site_scores=sum(call["revel"] is not None and len(r["rows"]) > 1
                                                   for r, call in zip(data, reports["site"])),
                  controls={k: dict(scored=sum(r["revel"] is not None for r in v),
                                    posteriors=sum(r["posterior"] is not None for r in v))
                            for k, v in reports.items()})
    return result


def evaluate(bm, directory, population_file, sites, extra):
    def load(name):
        return json.loads((directory / (name + ".json")).read_bytes())
    window = load("window")
    require(window["id"] == "chromosome:GRCh38:1:55039864:55040000:1"
            and len(window["seq"]) == 137, "unexpected reference")
    observed = invoke(bm, population_file)
    require(len(observed) == len(sites) and not any(row["revel"] is not None or row["points"]
                                                     for row in observed), "site maximum promoted")
    result = dict(release=load("release"), panel_sha256=digest(extra), genes=len({s["gene"] for s in extra}),
                  reference_sha256=digest(window["seq"]), population_only=Counter(r["status"] for r in observed))
    regional = load("region")
    snvs = [s for s in sites + extra if len(s["alt"]) == 1]
    require(len(regional) == len(snvs), "incomplete region response")
    result["verified_positions"] = validate_bases(snvs, load("bases-0") + load("bases-1"))
    for key, panel_rows, source in (("window", sites, population_file), ("stratified", extra, None)):
        data, offsets, skipped = [], [], Counter()
        for site in panel_rows:
            try:
                record = match(site, load(site["id"]), window["seq"])
            except ValueError as exc:
                if source or str(exc) not in {"ambiguous mapping", "locus or allele mismatch",
                                              "no consequences for exact allele"}:
                    raise
                skipped[str(exc)] += 1
                continue
            if isinstance(record, int):
                offsets.append(record)
            else:
                data.append(record)
        stats = compare(bm, data, source)
        stats.update(input_rows=len(panel_rows), excluded=skipped, equivalent_insertion_offsets=offsets)
        result[key] = stats
        # Exploratory second lookup by explicit allele. Preserve the denominator of the first comparison.
        alternate = [match(s, regional, None, region=True) for s in panel_rows if len(s["alt"]) == 1]
        common = {variant_text(r["site"]): mane(r) for r in data}
        recovered = [r for r in alternate if variant_text(r["site"]) not in common]
        result[key + "_by_allele"] = dict(
            compare(bm, alternate, source), common=len(common),
            matching_mane=sum(common.get(variant_text(r["site"])) == mane(r) for r in alternate),
            recovered=[r["site"]["id"] for r in recovered],
            recovered_with_scores=sum(selected(r["rows"])[1] is not None for r in recovered))
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("population", type=Path)
    p.add_argument("clinvar", type=Path, help="full GRCh38 weekly file or its first 100,000 records with header")
    p.add_argument("--requests", action="store_true", help="print the list of public requests and stop")
    p.add_argument("--responses", type=Path, help="directory of original Ensembl responses")
    p.add_argument("--bm", default="bm")
    args = p.parse_args()
    sites, extra = population(args.population), panel(args.clinvar)
    require(digest(extra) == "67b850ede24a6b20b793930f354a8f893780c252768ca08afe08a9b93d6764f5",
            "unexpected ClinVar selection")
    if args.requests:
        result = requests(sites + extra)
    else:
        if args.responses is None:
            p.error("use --requests or provide --responses DIR")
        result = evaluate(args.bm, args.responses, args.population, sites, extra)
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
