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
from ..reference import Sequence, chromosome
from . import SITE_STRATA as STRATA
FIELDS = {"AC", "AN", "AF", "nhomalt", "fafmax_faf95_max", "fafmax_faf95_max_gen_anc", "AC_joint", "AN_joint"}


def _regions(assembly, bed, project):
    from . import GENE_SPANS, active_versions, load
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
            active = active_versions()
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
            chrom, pos, ref, _ = variants.as_vcf(edit, Sequence(edit.contig))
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


def _contains(spans, pos):
    i = bisect_right(spans, [pos, float("inf")]) - 1
    return i >= 0 and pos < spans[i][1]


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
        pop = {"ac": ac, "an": an, "af": number("AF", float), "homozygote_count": number("nhomalt"),
               "filters": None if cols[6] == "." else ([] if cols[6] == "PASS" else cols[6].split(";")),
               "faf95": None if faf is None else {"popmax": faf, "popmax_population": number("fafmax_faf95_max_gen_anc", str)}}
        yield alt, pop, {"ac": joint_ac, "an": joint_an} if None not in (joint_ac, joint_an) else None


def _project(source, out, assembly, ds, stratum, regions, original_sha, complete, version):
    with source.open("rb") as f:
        compressed = f.read(2) == b"\x1f\x8b"
    numbers, header = {}, False
    metadata = {"assembly": assembly, "dataset": ds, "stratum": stratum, "regions": regions,
                "input_sha256": original_sha, "complete_regions": complete, "data_version": version}
    def put(row):
        out.write(json.dumps(row, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n")
    put(metadata)
    with (gzip.open if compressed else open)(source, "rt", encoding="utf-8-sig") as f:
        for line in f:
            if line.startswith("##"):
                if line.startswith(("##reference=", "##contig=")):
                    if any(b in line for b in (("GRCh37", "hg19") if assembly == "GRCh38" else ("GRCh38", "hg38"))):
                        raise ValueError("VCF header conflicts with the selected reference assembly")
                    contig = re.match(r"##contig=<ID=([^,>]+)", line)
                    length = re.search(r"[,<]length=(\d+)", line)
                    if contig and length:
                        try:
                            c = chromosome(assembly, contig[1])
                        except ToolInputError:
                            continue
                        if c.chrom in regions and c.length != int(length[1]):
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
            try:
                c = chromosome(assembly, cols[0])
            except ToolInputError:
                continue
            pos = int(cols[1])
            if c.chrom not in regions or not _contains(regions[c.chrom], pos-1):
                continue
            for alt, pop, joint in _alleles(cols, numbers):
                rid = f"{c.chrom}-{pos}-{cols[3]}-{alt}"
                rsids = sorted({v.lower() for v in re.split(r"[;,]", cols[2]) if re.fullmatch(r"rs[0-9]+", v, re.I)})
                put([rid, rsids, pop, joint])
    if not header:
        raise ValueError("missing sites-only VCF header")


def slice_vcf(opts, project):
    from . import _hash, _install, _release, _stamp, _url
    assembly, ds = gnomad_selection(project.assembly if project else opts.build, opts.dataset)
    if ((opts.stratum == "joint" and not ds.startswith("gnomad_r4"))
            or (ds.startswith("gnomad_r3") and opts.stratum != "genome") or (ds == "exac" and opts.stratum != "exome")):
        raise ValueError("incompatible gnomAD dataset and stratum")
    if opts.build and opts.build != assembly:
        raise ValueError("project and --build differ")
    name = f"gnomad-sites:{ds}:{opts.stratum}"
    release, url = _release(opts.release), _url(name, opts.release, opts.source_url)
    regions = _regions(assembly, opts.bed, project)
    stamp = _stamp(opts.input)
    digest = _hash(opts.input)
    if opts.sha256 and digest != "sha256:" + opts.sha256.removeprefix("sha256:").lower():
        raise ValueError("input VCF SHA-256 mismatch")
    with TemporaryDirectory() as tmp:
        subset = Path(tmp) / "sites.jsonl"
        with subset.open("w", encoding="ascii", newline="\n") as out:
            _project(opts.input, out, assembly, ds, opts.stratum, regions, digest, opts.complete_regions, _release(opts.data_version or release))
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
        matches.update(rows)
    return sorted(matches)


def lookup(datasets, selection, vid, rsid, *, partial=False):
    if rsid:
        matches = resolve_rs(datasets, rsid)
        if len(matches) > 1:
            raise ToolInputError("ambiguous rsID in local gnomAD slices; specify chrom-pos-ref-alt")
        if not matches:
            return None
        vid = matches.pop()
    chrom, pos, _, _ = vid.split("-")
    pops, rsids, joints, covered = {}, set(), set(), {}
    releases = set()
    joint_sources = []
    for kind, dataset in datasets.items():
        with closing(dataset.connect()) as db:
            row = db.execute("SELECT data FROM records WHERE id=?", (vid,)).fetchone()
            complete, source_sha, version = db.execute("SELECT complete,input_sha,data_version FROM meta").fetchone()
            releases.add(version)
            pos0 = int(pos)-1
            interval = db.execute("SELECT end FROM regions WHERE chrom=? AND start<=? ORDER BY start DESC LIMIT 1", (chrom, pos0)).fetchone()
            inside = bool(interval and pos0 < interval[0])
        covered[kind] = "observed" if row else ("not_in_release_slice" if inside and complete else "local_miss")
        dataset.record({"variant": vid, "coverage": covered[kind], "source_vcf_sha256": source_sha, "record": json.loads(row[0]) if row else None})
        if row:
            ids, pop, joint = json.loads(row[0])
            rsids.update(ids)
            pops[kind] = pop
            if kind == "joint" and not joint:
                joint = pop
            if joint and joint["ac"] is not None and joint["an"] is not None:
                joints.add((joint["ac"], joint["an"]))
                joint_sources.append(kind)
    if len(releases) > 1:
        raise ToolInputError("local gnomAD strata use different provider releases; select compatible slices with data use")
    selection = {**selection, "gnomad_sites_release": releases.pop()}
    ds = selection["dataset"]
    if not pops:
        expected = ["exome"] if ds == "exac" else ["genome"] if ds.startswith("gnomad_r3") else ["exome", "genome"]
        absent = covered.get("joint") == "not_in_release_slice" or all(covered.get(k) == "not_in_release_slice" for k in expected)
        if not absent and not partial:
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
