"""Build small, release-pinned population-frequency indexes from human sites-only VCFs."""
import gzip
import json
import math
import re
import sqlite3
from bisect import bisect_right
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory

from .. import variants
from ..assemblies import DATASET_BUILDS, ToolInputError, gnomad_selection
from ..reference import CONTIGS, Sequence, chromosome
from . import SITE_STRATA as STRATA, callability
FIELDS = {"AC", "AN", "AF", "nhomalt", "fafmax_faf95_max", "fafmax_faf95_max_gen_anc", "AC_joint", "AN_joint"}


def _regions(assembly, bed, project):
    from . import GENE_SPANS, release_selection, load
    from .catalog import mane_spans
    intervals = {}

    def add(chrom, start, end):
        c = chromosome(assembly, chrom)
        if not 0 <= start < end <= c.length:
            raise ValueError("invalid 0-based half-open selection interval")
        intervals.setdefault(c.chrom, []).append((start, end))

    if project and project.assembly != assembly:
        raise ValueError("project and gnomAD slice assemblies differ")
    if bed:
        with bed.open(encoding="utf-8-sig") as stream:
            for line in stream:
                if line.strip() and not line.startswith(("#", "track ", "browser ")):
                    cols = line.split()
                    if len(cols) < 3:
                        raise ValueError("BED requires chrom, start, end")
                    add(cols[0], int(cols[1]), int(cols[2]))
    elif project:
        if project.genes:
            active = release_selection()
            missing = set(project.genes)
            if assembly == "GRCh38" and GENE_SPANS in active:
                spans = load(GENE_SPANS, active[GENE_SPANS])
                for symbol in project.genes:
                    _, found = spans.lookup(symbol)
                    for span in found:
                        add(span["chrom"], span["start"]-1, span["end"])
                        missing.discard(symbol)
            if missing and assembly == "GRCh38" and "mane" in active:
                wanted = missing.copy()
                for sym, _, span in mane_spans(load("mane", active["mane"])):
                    if sym in wanted:
                        add(span["chrom"], span["start"]-1, span["end"])
                        missing.discard(sym)
            if missing:
                raise ValueError("some project genes have no local GRCh38 gene or MANE span; supply a panel BED")
        for item in project.variants:
            edit = variants.parse_edit(item, assembly)
            seq = Sequence(edit.contig, online=False, capture=False)
            identity = variants.identify(edit, seq)
            if identity.get("vrs_id"):
                add(edit.contig.chrom, *variants.footprint(identity["spdi"], edit.contig))
            else:
                chrom, pos, ref, _ = variants.as_vcf(edit, seq)
                add(chrom, pos-1, pos-1+len(ref))
    if not intervals:
        raise ValueError("select regions with --bed or --project")
    merged = {}
    for chrom, spans in intervals.items():
        ranges = []
        for start, end in sorted(spans):
            if ranges and start <= ranges[-1][1]:
                ranges[-1][1] = max(ranges[-1][1], end)
            else:
                ranges.append([start, end])
        merged[chrom] = ranges
    return merged


def _overlaps(spans, start, end):
    i = bisect_right(spans, [end - 1, float("inf")]) - 1
    return i >= 0 and start < spans[i][1]


def _source_contig(assembly, name):
    try:
        return chromosome(assembly, name)
    except ToolInputError:
        other = CONTIGS.get(("GRCh37" if assembly == "GRCh38" else "GRCh38", name.upper()))
        if other:
            raise ValueError(f"VCF reference accession {name} conflicts with {assembly}") from None
        return None


def _allele_key(vid, assembly):
    edit = variants.parse_edit(vid, assembly)
    seq = Sequence(edit.contig, online=False, capture=False)
    identity = variants.identify(edit, seq)
    return variants.representative(identity, seq) if identity.get("vrs_id") else vid, identity


def _alleles(cols, numbers):
    raw = {}
    for field in cols[7].split(";"):
        key, sep, value = field.partition("=")
        if sep and key in FIELDS:
            raw[key] = value.split(",")
    alts = cols[4].upper().split(",")
    for key, values in raw.items():
        if values == ["."]:
            continue
        n = numbers.get(key)
        if n not in ("A", "1") or len(values) != (len(alts) if n == "A" else 1):
            raise ValueError(f"invalid gnomAD INFO cardinality for {key}")
        if len(alts) > 1 and n == "1" and key not in ("AN", "AN_joint"):
            raise ValueError(f"{key} is not allele-specific on a multiallelic site")
    for i, alt in enumerate(alts):
        if not re.fullmatch("[ACGT]+", cols[3]) or not re.fullmatch("[ACGT]+", alt):
            yield alt, None, None
            continue
        def number(key, convert=int):
            vals = raw.get(key)
            if not vals or vals == ["."]:
                return None
            value = vals[i if numbers[key] == "A" else 0]
            if value == ".":
                return None
            num = convert(value)
            if isinstance(num, (int, float)) and (not math.isfinite(num) or num < 0 or (convert is float and num > 1)):
                raise ValueError(f"invalid gnomAD INFO value for {key}")
            return num

        ac, an = number("AC"), number("AN")
        if ac is not None and an is not None and ac > an:
            raise ValueError("gnomAD AC exceeds AN")
        joint_ac, joint_an = number("AC_joint"), number("AN_joint")
        if joint_ac is not None and joint_an is not None and joint_ac > joint_an:
            raise ValueError("gnomAD joint AC exceeds AN")
        faf = number("fafmax_faf95_max", float)
        af = number("AF", float)
        if an == 0 and af:
            raise ValueError("gnomAD frequency has a zero allele-number denominator")
        pop = {"ac": ac, "an": an, "af": None if an == 0 else af, "homozygote_count": number("nhomalt"),
               "filters": None if cols[6] == "." else ([] if cols[6] == "PASS" else cols[6].split(";")),
               "faf95": None if faf is None else {"popmax": faf, "popmax_population": number("fafmax_faf95_max_gen_anc", str)}}
        yield alt, pop, {"ac": joint_ac, "an": joint_an} if None not in (joint_ac, joint_an) else None


def _project(source, out, assembly, ds, stratum, regions, original_sha, complete, version, an_bed=None, min_an=1):
    with source.open("rb") as f:
        compressed = f.read(2) == b"\x1f\x8b"
    numbers, header = {}, False
    labels = {"assembly": assembly, "dataset": ds, "stratum": stratum, "data_version": version}
    metadata = {"allele_keys": "vrs2-v2", **labels, "regions": regions,
                "input_sha256": original_sha, "complete_regions": complete}
    def put(row):
        out.write(json.dumps(row, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n")
    put(metadata)
    if an_bed:
        source_hash = callability.project(an_bed, regions, labels, put)
        put({"callability_source": [source_hash, min_an]})
    with (gzip.open if compressed else open)(source, "rt", encoding="utf-8-sig") as f:
        for line in f:
            if line.startswith("##"):
                if line.lower().startswith(("##reference=", "##contig=")):
                    if any(b in line.lower() for b in (("grch37", "hg19") if assembly == "GRCh38" else ("grch38", "hg38"))):
                        raise ValueError("VCF header conflicts with the selected reference assembly")
                    contig = re.match(r"##contig=<ID=([^,>]+)", line, re.I)
                    length = re.search(r"[,<]length=(\d+)", line)
                    if contig:
                        c = _source_contig(assembly, contig[1])
                        if c and length and c.chrom in regions and c.length != int(length[1]):
                            raise ValueError("VCF contig length differs from selected assembly")
                info = re.match(r"##INFO=<ID=([^,]+),Number=([^,]+)", line)
                if info:
                    numbers[info[1]] = info[2]
                continue
            cols = line.rstrip("\r\n").split("\t", 8)
            if line.startswith("#CHROM"):
                if cols != "#CHROM POS ID REF ALT QUAL FILTER INFO".split() or not {"AC", "AN"} <= numbers.keys():
                    raise ValueError("expected a sites-only VCF with AC and AN headers and no sample columns")
                header = True
                continue
            if not header or len(cols) != 8:
                raise ValueError("invalid sites-only VCF")
            c = _source_contig(assembly, cols[0])
            if c is None:
                continue
            pos = int(cols[1])
            spans = regions.get(c.chrom)
            if not spans:
                continue
            start, end = pos - 1, pos - 1 + len(cols[3])
            if not 0 <= start < end <= c.length:
                raise ValueError("VCF record outside reference contig")
            alts = cols[4].upper().split(",")
            nonconcrete = any(not re.fullmatch("[ACGT]+", a) for a in (cols[3], *alts))
            if nonconcrete:
                sv_end = re.search(r"(?:^|;)END=([0-9]+)(?:;|$)", cols[7])
                if sv_end:
                    end = max(end, min(c.length, int(sv_end[1])))
            radius = variants.MAX_EDIT if nonconcrete or any(len(a) != len(cols[3]) for a in alts) else 0
            if not _overlaps(spans, start - radius, end + radius):
                continue
            for alt_index, (alt, pop, joint) in enumerate(_alleles(cols, numbers), 1):
                # A padded substitution can start before the BED. A repeat indel can
                # move by up to the normalizer's supported context in either direction.
                radius = variants.MAX_EDIT if pop is None or len(cols[3]) != len(alt) else 0
                window = [max(0, start - radius), min(c.length, end + radius)]
                if not _overlaps(spans, *window):
                    continue
                rid = f"{c.chrom}-{pos}-{cols[3]}-{alt}"
                if pop is None or max(len(cols[3]), len(alt)) > variants.MAX_EDIT:
                    put({"uncertain": [c.chrom, *window]})
                    continue
                key, identity = _allele_key(rid, assembly)
                if identity["status"] in ("ref_mismatch", "no_change"):
                    raise ValueError(f"gnomAD {rid}: {identity['status']}")
                if identity.get("vrs_id"):
                    lo, hi = variants.footprint(identity["spdi"], c)
                    if not (_overlaps(spans, start, end) or _overlaps(spans, lo, hi)):
                        continue
                else:
                    put({"uncertain": [c.chrom, *window]})
                rsids = sorted({v.lower() for v in re.split(r"[;,]", cols[2]) if re.fullmatch(r"rs[0-9]+", v, re.I)})
                put([key, rsids, pop, joint, rid, identity.get("vrs_id"), identity.get("spdi"),
                     c.refget, line.rstrip("\r\n"), alt_index])
    if not header:
        raise ValueError("missing sites-only VCF header")


def slice_vcf(opts, project):
    from . import _hash, _install, _release, _stamp, _url, pin_releases
    assembly, ds = gnomad_selection(project.assembly if project else opts.build, opts.dataset)
    if ((opts.stratum == "joint" and not ds.startswith("gnomad_r4"))
            or (ds.startswith("gnomad_r3") and opts.stratum != "genome") or (ds == "exac" and opts.stratum != "exome")):
        raise ValueError("incompatible gnomAD dataset and stratum")
    if opts.build and opts.build != assembly:
        raise ValueError("project and --build differ")
    if opts.min_an is not None and (not opts.callability_bed or not 1 <= opts.min_an < 2**63):
        raise ValueError("--min-an requires --callability-bed and a positive allele number")
    name = f"gnomad-sites:{ds}:{opts.stratum}"
    release, url = _release(opts.release), _url(name, opts.release, opts.source_url)
    stamp = _stamp(opts.input)
    digest = _hash(opts.input)
    if opts.sha256 and digest != "sha256:" + opts.sha256.removeprefix("sha256:").lower():
        raise ValueError("input VCF SHA-256 mismatch")
    with TemporaryDirectory() as tmp:
        subset = Path(tmp) / "sites.jsonl"
        with pin_releases({}), subset.open("w", encoding="ascii", newline="\n") as out:
            regions = _regions(assembly, opts.bed, project)
            _project(opts.input, out, assembly, ds, opts.stratum, regions, digest, opts.complete_regions,
                     _release(opts.data_version or release), opts.callability_bed, opts.min_an or 1)
        if stamp != _stamp(opts.input):
            raise ValueError("input VCF changed while building the slice")
        return _install(name, release, subset, url, None, False)


def build(name, raw, index):
    _, ds, stratum = name.split(":")
    with raw.open(encoding="ascii") as f, closing(sqlite3.connect(index)) as db:
        meta = json.loads(next(f))
        if meta["dataset"] != ds or meta["assembly"] != DATASET_BUILDS[ds] or meta["stratum"] != stratum:
            raise ValueError("site slice metadata does not match the requested dataset")
        db.execute("CREATE TABLE meta(complete INTEGER, input_sha TEXT, data_version TEXT)")
        db.execute("INSERT INTO meta VALUES (?,?,?)", (meta["complete_regions"], meta["input_sha256"], meta["data_version"]))
        db.execute("CREATE TABLE regions(chrom TEXT, start INTEGER, end INTEGER, PRIMARY KEY(chrom,start)) WITHOUT ROWID")
        db.executemany("INSERT INTO regions VALUES (?,?,?)", ((chrom, lo, hi) for chrom, spans in meta["regions"].items() for lo, hi in spans))
        db.execute("CREATE TABLE records(id TEXT PRIMARY KEY, data TEXT) WITHOUT ROWID")
        db.execute("CREATE TABLE rs(rsid TEXT,id TEXT,PRIMARY KEY(rsid,id)) WITHOUT ROWID")
        lineage = meta.get("allele_keys") == "vrs2-v2"
        if meta.get("allele_keys") == "vrs2-v1" or lineage:
            db.execute("CREATE TABLE aliases(alias TEXT PRIMARY KEY, id TEXT NOT NULL) WITHOUT ROWID")
            db.execute("CREATE TABLE uncertain(chrom TEXT, start INTEGER, end INTEGER, PRIMARY KEY(chrom,start,end)) WITHOUT ROWID")
            if lineage:
                db.execute("CREATE TABLE lineage(id TEXT, raw TEXT, alt_index INTEGER, refget TEXT, spdi TEXT, vrs TEXT,"
                           " PRIMARY KEY(id,raw,alt_index)) WITHOUT ROWID")
                db.execute("CREATE TABLE callability(chrom TEXT,start INTEGER,end INTEGER,an INTEGER,PRIMARY KEY(chrom,start)) WITHOUT ROWID")
                db.execute("CREATE TABLE callability_source(sha256 TEXT,min_an INTEGER)")
            for line in f:
                item = json.loads(line)
                if isinstance(item, dict):
                    if lineage and "an_interval" in item:
                        db.execute("INSERT INTO callability VALUES (?,?,?,?)", item["an_interval"])
                    elif lineage and "callability_source" in item:
                        db.execute("INSERT INTO callability_source VALUES (?,?)", item["callability_source"])
                    else:
                        db.execute("INSERT OR IGNORE INTO uncertain VALUES (?,?,?)", item["uncertain"])
                    continue
                key, ids, pop, joint, original, vrs = item[:6]
                if lineage:
                    spdi, refget, raw_record, alt_index = item[6:]
                    db.execute("INSERT OR IGNORE INTO lineage VALUES (?,?,?,?,?,?)", (key, raw_record, alt_index, refget, spdi, vrs))
                old = db.execute("SELECT data FROM records WHERE id=?", (key,)).fetchone()
                if old:
                    previous, old_pop, old_joint = json.loads(old[0])
                    if (pop, joint) != (old_pop, old_joint):
                        raise ValueError("conflicting gnomAD counts for equivalent alleles")
                    ids = sorted(set(ids) | set(previous))
                db.execute("INSERT OR REPLACE INTO records VALUES (?,?)", (key, json.dumps([ids, pop, joint], sort_keys=True)))
                for alias in (original, vrs):
                    if alias:
                        prior = db.execute("SELECT id FROM aliases WHERE alias=?", (alias,)).fetchone()
                        if prior and prior[0] != key:
                            raise ValueError("inconsistent normalized gnomAD allele alias")
                        db.execute("INSERT OR IGNORE INTO aliases VALUES (?,?)", (alias, key))
                db.executemany("INSERT OR IGNORE INTO rs VALUES (?,?)", ((rs, key) for rs in ids))
            db.commit()
            return
        if "allele_keys" in meta:
            raise ValueError("unsupported gnomAD allele key format")
        # Keep legacy releases reproducible from their archived projection bytes.
        for line in f:
            rid, rsids, pop, joint = json.loads(line)
            try:
                db.execute("INSERT INTO records VALUES (?,?)", (rid, json.dumps([rsids, pop, joint], sort_keys=True)))
            except sqlite3.IntegrityError:
                raise ValueError("duplicate allele in gnomAD sites input") from None
            db.executemany("INSERT INTO rs VALUES (?,?)", ((r, rid) for r in rsids))
        db.commit()


def installed(ds):
    from . import selected
    return {k: d for k in STRATA if (d := selected(f"gnomad-sites:{ds}:{k}")) is not None}


def resolve_rs(datasets, rsid):
    matches = set()
    for dataset in datasets.values():
        with closing(dataset.connect()) as db:
            rows = [r[0] for r in db.execute("SELECT id FROM rs WHERE rsid=? ORDER BY id", (rsid.lower(),))]
        dataset.record({"identifier": rsid, "alleles_in_slice": rows})
        assembly = DATASET_BUILDS[dataset.meta["dataset"].split(":")[1]]
        matches.update(_allele_key(rid, assembly)[0] for rid in rows)
    return sorted(matches)


def _nearby(db, chrom, lo, hi):
    # Legacy primary keys are unpadded VCF strings. Each digit width is
    # lexicographically ordered and can use the existing primary-key index.
    low = max(1, lo + 1 - variants.MAX_EDIT)
    high = hi + variants.MAX_EDIT
    for width in range(len(str(low)), len(str(high)) + 1):
        first = max(low, 10 ** (width - 1))
        last = min(high, 10 ** width - 1)
        yield from db.execute("SELECT id,data FROM records WHERE id>=? AND id<=? AND length(substr("
                              "id,?,instr(substr(id,?),'-')-1))=?",
                              (f"{chrom}-{first}-", f"{chrom}-{last}-~", len(chrom)+2, len(chrom)+2, width))


def _find(db, assembly, vid, key, identity, complete):
    if identity["status"] in ("ref_mismatch", "no_change"):
        return None, {"status": "unresolved_identity"}, []
    modern = db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='aliases'").fetchone()
    rows = dict(db.execute("SELECT id,data FROM records WHERE id IN (?,?)", (vid, key)))
    vrs = identity.get("vrs_id")
    if modern:
        rows.update(db.execute("SELECT id,data FROM records JOIN aliases USING(id) WHERE alias IN (?,?)", (vid, vrs)))
    if not vrs:
        return _merge_hits(rows), {"status": "unresolved_identity"}, list(rows)
    edit = variants.parse_edit(identity["spdi"], assembly)
    lo, hi = variants.footprint(identity["spdi"], edit.contig)
    chrom = edit.contig.chrom
    uncertain = not modern or db.execute("SELECT 1 FROM uncertain WHERE chrom=? AND start<? AND end>? LIMIT 1",
                                         (chrom, hi, lo)).fetchone()
    if uncertain:
        for rid, data in _nearby(db, chrom, lo, hi):
            if rid not in rows and _allele_key(rid, assembly)[1].get("vrs_id") == vrs:
                rows[rid] = data
    if rows:
        return _merge_hits(rows), {"status": "observed"}, list(rows)
    interval = db.execute("SELECT end FROM regions WHERE chrom=? AND start<=? ORDER BY start DESC LIMIT 1",
                          (chrom, lo)).fetchone()
    if not interval or hi > interval[0]:
        status = "outside_selected_region"
    elif not modern or uncertain:
        status = "unresolved_records"
    elif not complete:
        status = "incomplete_slice"
    elif db.execute("SELECT 1 FROM sqlite_master WHERE name='callability_source'").fetchone():
        return None, callability.assess(db, chrom, lo, hi), []
    else:
        status = "unmeasured_callability"
    return None, {"status": status}, []


def _merge_hits(rows):
    if not rows:
        return None
    ids = set()
    counts = None
    for data in rows.values():
        rs, pop, joint = json.loads(data)
        if counts is not None and counts != (pop, joint):
            raise ValueError("conflicting gnomAD counts for equivalent alleles")
        ids.update(rs)
        counts = pop, joint
    return [sorted(ids), *counts]


def _allele_sources(db, ids, assembly, dataset, version, sha):
    if not ids or not db.execute("SELECT 1 FROM sqlite_master WHERE name='lineage'").fetchone():
        return []
    sources = []
    for rid in sorted(ids):
        rows = db.execute("SELECT raw,alt_index,refget,spdi,vrs FROM lineage WHERE id=? ORDER BY raw,alt_index", (rid,))
        for raw, index, refget, spdi, vrs in rows:
            sources.append({"original_vcf_record": raw, "alt_index": index, "reference_digest": refget,
                            "contextual_spdi": spdi, "vrs_id": vrs, "assembly": assembly, "source_release": version,
                            "slice_release": dataset.meta["release"], "source_vcf_sha256": sha})
    return sources


def lookup(datasets, selection, vid, rsid, *, partial=False, with_sources=False):
    if rsid:
        matches = resolve_rs(datasets, rsid)
        if len(matches) > 1:
            raise ToolInputError("ambiguous rsID in local gnomAD slices; specify chrom-pos-ref-alt")
        if not matches:
            return None
        vid = matches.pop()
    assembly = selection["reference_assembly"]
    key, identity = _allele_key(vid, assembly)
    pops, rsids, joints, covered = {}, set(), set(), {}
    releases = set()
    assessments, source_rows = {}, {}
    joint_sources = []
    for kind, dataset in datasets.items():
        with closing(dataset.connect()) as db:
            complete, source_sha, version = db.execute("SELECT complete,input_sha,data_version FROM meta").fetchone()
            row, assessment, ids = _find(db, assembly, vid, key, identity, complete)
            sources = _allele_sources(db, ids, assembly, dataset, version, source_sha)
            if sources:
                source_rows[kind] = sources
            releases.add(version)
        status = assessment["status"]
        assessments[kind] = assessment
        membership = status in ("callable", "insufficient_callability", "incomplete_callability", "unmeasured_callability")
        covered[kind] = "observed" if row else ("not_in_release_slice" if membership else "local_miss")
        dataset.record({"variant": vid, "coverage": covered[kind], "assessment": assessment, "source_vcf_sha256": source_sha,
                        "record": row, "allele_sources": sources})
        if row:
            ids, pop, joint = row
            rsids.update(ids)
            pops[kind] = pop
            if kind == "joint" and not joint:
                joint = pop
            if joint and joint["ac"] is not None and joint["an"] is not None:
                joints.add((joint["ac"], joint["an"]))
                joint_sources.append(kind)
    if len(releases) > 1:
        raise ToolInputError("local gnomAD strata use different provider releases; select compatible slices with data use")
    vid = key
    selection = {**selection, "gnomad_sites_release": releases.pop()}
    if "joint" in pops:
        # combined stores only the arithmetic result. Keep the source QC for rechecks.
        selection["joint"] = pops["joint"]
    if with_sources and source_rows:
        selection["allele_sources"] = source_rows
    if any(a["status"] != "observed" for a in assessments.values()):
        selection["coverage_details"] = assessments
    negatives = sorted(k for k, a in assessments.items() if a["status"] == "callable")
    if "joint" in negatives and (any(p.get("ac") for p in pops.values()) or any(ac for ac, _ in joints)):
        raise ValueError("observed gnomAD counts conflict with the callable joint non-observation")
    if negatives:
        edit = variants.parse_edit(identity["spdi"], assembly)
        selection["absence_basis"] = {"method": "callable-normalized-region-v1", "strata": negatives,
                                      "vrs_id": identity["vrs_id"], "refget": edit.contig.refget,
                                      "interval": list(variants.footprint(identity["spdi"], edit.contig))}
    ds = selection["dataset"]
    if not pops:
        expected = ["exome"] if ds == "exac" else ["genome"] if ds.startswith("gnomad_r3") else ["exome", "genome"]
        absent = "joint" in negatives or all(k in negatives for k in expected)
        if not partial and "not_in_release_slice" not in covered.values():
            return None
        return {**selection, "variant": vid, "found": False if absent else None, "scope": "installed_strata", "coverage": covered}
    if ds.startswith("gnomad_r4"):
        if len(joints) > 1:
            raise ValueError("inconsistent joint counts across local gnomAD slices")
        ac, an = next(iter(joints), (None, None))
        method = "gnomad_joint" if joints else "not_local"
        if joints and "joint" not in joint_sources:
            covered["joint"] = "reported_in_" + "_and_".join(joint_sources)
    else:
        evidence = [pops[k] for k in ("exome", "genome") if k in pops]
        if len(evidence) == 2 and all(None not in (p["ac"], p["an"]) for p in evidence):
            ac, an = sum(p["ac"] for p in evidence), sum(p["an"] for p in evidence)
            method = "sum_of_reported_strata"
        else:
            ac, an, method = None, None, "not_local"
    return {**selection, "variant": vid, "found": True, "reference_genome": selection["reference_assembly"],
            "rsids": sorted(rsids), "exome": pops.get("exome"), "genome": pops.get("genome"),
            "coverage": {k: covered.get(k, "not_local") for k in STRATA},
            "combined": {"ac": ac, "an": an, "af": ac/an if ac is not None and an else None, "method": method},
            "url": f"https://gnomad.broadinstitute.org/variant/{vid}?dataset={ds}"}
