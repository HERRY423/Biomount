"""Reference sequences, allele normalization and VEP annotation."""

from __future__ import annotations

import json
import re

from . import local_knowledge, tool_views, tools, variants
from .assemblies import ToolInputError, assembly_name, gnomad_selection
from .fetch import LocalMiss, Request, q
from .reference import chromosome
from .tools import Text, int_arg, need, to_tsv
from .variants import parse_vcflike


def region_sequence(args):
    m = tools.REGION.match(need(args, "region").replace(" ", ""))
    if not m:
        raise ToolInputError("--region must look like chr17:7674200-7674240")
    chrom, start, end = m.group(1).upper(), int(m.group(2).replace(",", "")), int(m.group(3).replace(",", ""))
    chrom = "MT" if chrom == "M" else chrom
    if end < start:
        raise ToolInputError("region end must be >= start")
    flank = int_arg(args, "expand", 0, 0, 100_000)
    if end - start + 1 + 2 * flank > tools.CONFIG.max_region_bp:
        raise ToolInputError(f"region longer than {tools.CONFIG.max_region_bp:,} bp; split it or set BIOMOUNT_MAX_REGION_BP")
    strand = int(args.get("strand") or m.group(4) or 1)
    if start < 1 or strand not in (-1, 1):
        raise ToolInputError("region start must be positive and strand must be 1 or -1")
    assembly = assembly_name(args.get("build"))
    tools.current().data_versions["reference_assembly"] = assembly
    if tools.CONFIG.restricted or (tools.CONFIG.reference_dir and tools.CONFIG.prefer != "remote") or tools.selected("reference:" + assembly):
        if args.get("soft_mask") and tools.CONFIG.restricted:
            raise LocalMiss("Local references contain uppercase bases only.")
        c = chromosome(assembly, chrom)
        lo, hi = max(0, start-1-flank), min(c.length, end+flank)
        if end > c.length:
            raise ToolInputError("region exceeds chromosome length")
        if not args.get("soft_mask"):
            try:
                bases = tools.Sequence(c).read(lo, hi)
            except LocalMiss:
                if tools.CONFIG.restricted and not tools._private_mirror(args.get("build")):
                    raise
            else:
                if strand == -1:
                    bases = _complement(bases)
                return Text(f">{c.accession}:{lo+1}-{hi}:{strand}\n{bases}\n", "text/x-fasta")
    url = q(
        f"{tools.ensembl(args.get('build'))}/sequence/region/human/{chrom}:{start}..{end}:{strand}",
        expand_5prime=flank or None,
        expand_3prime=flank or None,
        mask="soft" if args.get("soft_mask") else None,
    )
    text = tools.fetch(Request(url, "Ensembl REST", input_class="S1", headers={"Accept": "text/x-fasta"}, parse="text"))
    return Text(text if text.endswith("\n") else text + "\n", "text/x-fasta")


def _split_variants(raw) -> list[str]:
    if raw is None:
        raise ToolInputError("missing required argument: --variant")
    if isinstance(raw, list):
        items = [str(x) for x in raw]
    else:
        items = re.split(r"[,;\n]+", str(raw))
    items = [x.strip() for x in items if x.strip()]
    if not items:
        raise ToolInputError("missing required argument: --variant")
    if len(items) > 200:
        raise ToolInputError("at most 200 variants per call (VEP REST limit)")
    return items


def _complement(a: str) -> str:
    return a.translate(str.maketrans("ACGTRYKMSWBDHVNacgtrykmswbdhvn", "TGCAYRMKSWVHDBNtgcayrmkswvhdbn"))[::-1]


def _allele_identity(record: dict, ref: str, alt: str):
    """Compare explicit alleles in forward-strand coordinates, trimming shared bases."""
    chrom, start = record.get("seq_region_name"), record.get("start")
    strand = record.get("strand", 1)
    if not chrom or not isinstance(start, int) or strand not in (1, -1):
        return None
    ref, alt = ref.upper(), alt.upper()
    if ref == alt or not all(re.fullmatch(r"[ACGT]+|-", allele) for allele in (ref, alt)):
        return None
    ref, alt = ref.replace("-", ""), alt.replace("-", "")
    if strand == -1:
        ref, alt = _complement(ref), _complement(alt)
    prefix = 0
    while prefix < min(len(ref), len(alt)) and ref[prefix] == alt[prefix]:
        prefix += 1
    ref, alt = ref[prefix:], alt[prefix:]
    suffix = 0
    while suffix < min(len(ref), len(alt)) and ref[-1 - suffix] == alt[-1 - suffix]:
        suffix += 1
    if suffix:
        ref, alt = ref[:-suffix], alt[:-suffix]
    chrom = chrom.upper().removeprefix("CHR")
    return ("MT" if chrom == "M" else chrom, start + prefix, ref, alt)


def _vep_evidence(rec: dict, identity, sequence=None, normalized=None) -> dict:
    ids, clinical, frequencies, conflicts = set(), set(), {}, set()
    if identity is not None:
        for colocated in rec.get("colocated_variants") or []:
            if colocated.get("assembly_name") not in (None, rec.get("assembly_name")):
                continue
            ref, *alts = (colocated.get("allele_string") or "").split("/")
            for alt in alts:
                observed = _allele_identity(colocated, ref, alt)
                if observed != identity:
                    if not (observed and sequence and normalized and normalized.get("vrs_id")
                            and observed[0] == identity[0] and len(observed[2]) != len(observed[3])):
                        continue
                    location = normalized["vrs"]["location"]
                    start = observed[1]-1
                    if start < location["start"] or start + len(observed[2]) > location["end"]:
                        continue
                    candidate = variants.Edit(sequence.contig, start, observed[2], observed[3])
                    if variants.identify(candidate, sequence).get("vrs_id") != normalized["vrs_id"]:
                        continue
                if colocated.get("id"):
                    ids.add(colocated["id"])
                # A record-wide ClinVar label on multiple ALTs is ambiguous.
                if len(alts) == 1:
                    clinical.update(colocated.get("clin_sig") or [])
                for key, value in ((colocated.get("frequencies") or {}).get(alt) or {}).items():
                    if not key.startswith("gnomad") or value is None:
                        continue
                    if key in frequencies and frequencies[key] != value:
                        conflicts.add(key)
                    frequencies[key] = value
    for key in conflicts:
        frequencies.pop(key)
    return {
        "existing_ids": sorted(ids),
        "clinvar_significance": sorted(clinical),
        "gnomad_exomes_af": frequencies.pop("gnomade", None),
        "gnomad_genomes_af": frequencies.pop("gnomadg", None),
        "gnomad_population_af": frequencies or None,
        "frequency_conflicts": sorted(conflicts),
    }


def _vep_row(rec: dict, all_tx: bool, ref: str, alt: str | None, multiallelic: bool,
             sequence=None, normalized=None) -> dict:
    tcs = rec.get("transcript_consequences") or []
    if multiallelic:
        tcs = [t for t in tcs if t.get("variant_allele") == alt]
    chosen = tcs if all_tx else (
        [t for t in tcs if tool_views.vep_flag(t.get("mane_select"))]
        or [t for t in tcs if tool_views.vep_flag(t.get("canonical"))]
        or sorted(tcs, key=tool_views.transcript_rank)[:1]
    )
    tx = [
        {
            "allele": t.get("variant_allele"),
            "gene_symbol": t.get("gene_symbol"),
            "gene_id": t.get("gene_id"),
            "transcript_id": t.get("transcript_id"),
            "mane_select": t.get("mane_select"),
            "canonical": tool_views.vep_flag(t.get("canonical")),
            "consequence": t.get("consequence_terms"),
            "impact": t.get("impact"),
            "hgvsc": t.get("hgvsc"),
            "hgvsp": t.get("hgvsp"),
            "exon": t.get("exon"),
            "intron": t.get("intron"),
            "protein_position": t.get("protein_start"),
            "amino_acids": t.get("amino_acids"),
            "sift": f"{t['sift_prediction']}({t.get('sift_score')})" if t.get("sift_prediction") else None,
            "polyphen": f"{t['polyphen_prediction']}({t.get('polyphen_score')})" if t.get("polyphen_prediction") else None,
        }
        for t in chosen
    ]
    identity = _allele_identity(rec, ref, alt) if alt is not None else None
    return {
        "location": f"{rec.get('seq_region_name')}:{rec.get('start')}-{rec.get('end')}",
        "assembly": rec.get("assembly_name"),
        "allele_string": f"{ref}/{alt}" if multiallelic else rec.get("allele_string"),
        "allele": alt,
        "variant_class": None if multiallelic else rec.get("variant_class"),
        "most_severe_consequence": None if multiallelic else rec.get("most_severe_consequence"),
        **_vep_evidence(rec, identity, sequence, normalized),
        "transcripts": tx,
    }


def variant_normalize(args):
    assembly = assembly_name(args.get("build"))
    tools.current().data_versions.update(reference_assembly=assembly, vrs_version="2.0")
    rows, alleles = [], {}
    for item in _split_variants(args.get("variant")):
        result = variants.identify(variants.parse_edit(item, assembly))
        rows.append({"input": item, **result})
        if result["status"] == "normalized":
            entry = alleles.setdefault(result["vrs_id"], {"spdi": result["spdi"], "inputs": []})
            if item not in entry["inputs"]:
                entry["inputs"].append(item)
    return {"assembly": assembly, "count": len(rows), "results": rows, "alleles": alleles}


def _variant_result(rows, fmt):
    if fmt == "tsv":
        flat = [{**row, **tx} for row in rows for tx in (row["transcripts"] or [{}])]
        return to_tsv(flat, tools.VEP_COLUMNS)
    return {"count": len(rows), "results": rows}


def variant_annotate(args):
    items = _split_variants(args.get("variant") or args.get("variants"))
    build = args.get("build")
    base = tools.ensembl(build)
    assembly = assembly_name(build)
    tools.current().data_versions["vrs_version"] = "2.0"
    use_mirror = tools._private_mirror(build)
    from .local.vep import configured
    worker = configured(assembly)
    local_only = tools.CONFIG.restricted and not (use_mirror or worker)
    if local_only or local_knowledge.prefer_snapshot():
        rows_by_input = {it: [] for it in items}
        missing = []
        for it, rows in rows_by_input.items():
            if variants.SPDI.fullmatch(it) or parse_vcflike(it):
                edit = variants.parse_edit(it, assembly)
                result = variants.identify(edit, tools.Sequence(edit.contig, online=not (worker or use_mirror or local_only)))
            elif tools.RSID.fullmatch(it) or re.search(r":[cgnmpr]\.", it):
                result = {"status": "local_miss"}
            else:
                raise ToolInputError("expected an rsID, HGVS, SPDI or chrom-pos-ref-alt")
            if not args.get("all_transcripts"):
                frozen = local_knowledge.frozen_record("variant", result.get("vrs_id") or it, assembly)
                if frozen is None and result.get("vrs_id"):
                    frozen = local_knowledge.frozen_record("variant", it, assembly)
                if frozen:
                    for row in frozen["results"]:
                        status = row.get("annotation_status")
                        identity = {"status": status} if status in ("ref_mismatch", "ref_unavailable") else result
                        rows.append({**tools._identity_fields(identity), **row, "input": it})
                    continue
            status = result["status"]
            if not local_only and status != "ref_mismatch":
                missing.append(it)
                continue
            rows.append({"input": it, "assembly": assembly, "reference_assembly": assembly,
                         "annotation_status": "ref_mismatch" if status == "ref_mismatch" else "local_miss",
                         "ref_check": "ok" if status == "normalized" else status,
                         "transcripts": [], **tools._identity_fields(result)})
        if missing:
            for row in _vep_rows(missing, assembly, base, use_mirror, bool(args.get("all_transcripts")), worker):
                rows_by_input[row["input"]].append(row)
        rows = [row for it in items for row in rows_by_input[it]]
    else:
        rows = _vep_rows(items, assembly, base, use_mirror, bool(args.get("all_transcripts")), worker)
    return _variant_result(rows, args.get("format"))


def _vep_rows(items, assembly, base, use_mirror, all_tx, worker=None):
    tools.current().data_versions.update(frequency_source="Ensembl VEP", gnomad_dataset=None)
    opts = {"mane": 1, "canonical": 1, "hgvs": 1, "variant_class": 1, "numbers": 1,
            "af_gnomade": 1, "af_gnomadg": 1, "symbol": 1}
    if assembly == "GRCh37":
        opts.pop("mane")
    groups: dict[str, list] = {"region": [], "hgvs": [], "id": []}
    region_inputs = {}
    rows_by_input: dict[str, list] = {it: [] for it in items}
    ref_checks = {}
    edits, identities, sequences = {}, {}, {}
    resolutions = {}
    for it in rows_by_input:
        coordinate = it
        if worker and tools.RSID.fullmatch(it):
            from .local import sites
            _, ds = gnomad_selection(assembly)
            matches = sites.resolve_rs(sites.installed(ds), it)
            if len(matches) == 1:
                coordinate = matches[0]
                resolutions[it] = {"source": "local gnomAD sites", "coordinate": coordinate}
            elif len(matches) > 1 and tools.CONFIG.restricted:
                rows_by_input[it].append({"input": it, "assembly": assembly, "ref_check": None,
                                          "annotation_status": "ambiguous_rsid", "transcripts": []})
                continue
        if worker:
            genomic = re.fullmatch(r"(NC_[0-9]+\.[0-9]+):g\.([1-9][0-9]*)([ACGT])>([ACGT])", it, re.I)
            if genomic:
                coordinate = f"{genomic[1].upper()}:{int(genomic[2])-1}:{genomic[3].upper()}:{genomic[4].upper()}"
                resolutions[it] = {"source": "genomic HGVS substitution", "spdi_input": coordinate}
        if tools.RSID.match(coordinate):
            groups["id"].append(it)
        elif parse_vcflike(coordinate) or variants.SPDI.fullmatch(coordinate):
            edit = edits[it] = variants.parse_edit(coordinate, assembly)
            sequence = sequences.setdefault(edit.contig, tools.Sequence(edit.contig, online=not (use_mirror or worker)))
            try:
                chrom, pos, ref, alt = variants.as_vcf(edit, sequence)
            except (LocalMiss, variants.UncertainReference):
                identities[it] = {"status": "local_miss"}
                rows_by_input[it].append({"input": it, "assembly": assembly, "ref_check": "UNAVAILABLE",
                                          "annotation_status": "ref_unavailable", "transcripts": []})
                continue
            token = f"biomount_{len(region_inputs)}"
            region = f"{chrom}:{pos}..{pos + len(ref) - 1}:1"
            line = f"{chrom} {pos} {token} {ref} {alt} . . ."
            region_inputs[token] = (it, region, ref, line)
        elif ":" in it and re.search(r":[cgnmpr]\.", it):
            groups["hgvs"].append(it)
        else:
            raise ToolInputError(f"unrecognised variant {it!r}: use rsID, HGVS, SPDI or chrom-pos-ref-alt")
    # Validate coordinate inputs first, so an invalid record never reaches VEP.
    regions = sorted({region for _, region, _, _ in region_inputs.values()})
    if use_mirror or worker:
        # The coordinate and REF must be checked against the selected local assembly before VEP.
        genome = {}
        for it, region, ref, line in region_inputs.values():
            pos = int(line.split()[1]) - 1
            try:
                genome[region] = sequences[edits[it].contig].read(pos, pos + len(ref))
            except LocalMiss:
                pass
    else:
        ref_reqs = [Request(f"{base}/sequence/region/human", "Ensembl REST", input_class="S2",
                            body=json.dumps({"regions": regions[i:i + 50]}).encode())
                    for i in range(0, len(regions), 50)]
        genome = {rec.get("query"): (rec.get("seq") or "").upper()
                  for chunk in tools.fetch_many(ref_reqs) for rec in chunk}
    for it, region, ref, line in region_inputs.values():
        sequence = genome.get(region, "")
        if len(sequence) != len(ref) or not re.fullmatch(r"[ACGT]+", sequence):
            ref_checks[it] = "UNAVAILABLE"
            status = "ref_unavailable"
        elif sequence != ref:
            ref_checks[it] = f"MISMATCH: genome has {sequence} at {region.rsplit(':', 1)[0]}"
            status = "ref_mismatch"
        else:
            ref_checks[it] = "ok"
            edit = edits[it]
            seq = sequences[edit.contig]
            pos = int(line.split()[1]) - 1
            seq.spans.append((pos, sequence))
            identities[it] = variants.identify(edit, seq)
            status = identities[it]["status"]
            if status not in ("no_change", "ambiguous_sequence", "ref_mismatch"):
                if worker:
                    from .local.vep import covers
                    if not covers(worker, edit.contig.chrom, pos+1, len(ref)):
                        rows_by_input[it].append({"input": it, "assembly": assembly, "ref_check": "ok",
                                                  "annotation_status": "local_miss", "transcripts": []})
                        continue
                groups["region"].append(line)
                continue
        identities[it] = {"status": status}
        rows_by_input[it].append({"input": it, "assembly": assembly, "ref_check": ref_checks[it],
                                  "annotation_status": status, "transcripts": []})

    batches = []
    reqs, kinds = [], []
    key = {"region": "variants", "hgvs": "hgvs_notations", "id": "ids"}
    for kind, vals in groups.items():
        if not vals:
            continue
        if worker and kind == "region":
            from .local.vep import annotate
            batches.append((kind, annotate(worker, vals)))
            continue
        if worker and tools.CONFIG.restricted:
            for it in vals:
                rows_by_input[it].append({"input": it, "assembly": assembly, "ref_check": None,
                                          "annotation_status": "local_miss", "transcripts": []})
            continue
        body = json.dumps({key[kind]: vals, **opts}, sort_keys=True).encode()
        inputs = tuple(region_inputs[line.split()[2]][0] for line in vals) if kind == "region" else tuple(vals)
        reqs.append(Request(f"{base}/vep/homo_sapiens/{kind}", "Ensembl VEP", body=body,
                            input_class="S2", audit_inputs=inputs))
        kinds.append(kind)
    if reqs:
        batches.extend(zip(kinds, tools.fetch_many(reqs)))
    for kind, recs in batches:
        for rec in recs:
            if rec.get("assembly_name") not in (None, assembly):
                continue
            it = rec.get("input") or rec.get("id")
            if kind == "region":
                parts = str(it).split()
                token = parts[2] if len(parts) > 2 else rec.get("id")
                entry = region_inputs.get(token)
                if entry is None or ref_checks[entry[0]] != "ok":
                    continue
                it = entry[0]
            elif it not in groups[kind]:
                continue
            ref, *alts = (rec.get("allele_string") or "").split("/")
            for alt in alts or [None]:
                observed = _allele_identity(rec, ref, alt) if alt is not None else None
                if kind == "region" and observed:
                    fields = entry[3].split()
                    expected = _allele_identity({"seq_region_name": fields[0], "start": int(fields[1])},
                                                fields[3], fields[4])
                    if observed != expected:
                        # VEP can shift an indel. Match it only after full justification.
                        if len(observed[2]) == len(observed[3]) or not identities[it].get("vrs_id"):
                            continue
                        c = edits[it].contig
                        if observed[0] != c.chrom:
                            continue
                        other = variants.Edit(c, observed[1]-1, observed[2], observed[3])
                        if variants.identify(other, sequences[c]).get("vrs_id") != identities[it]["vrs_id"]:
                            continue
                if kind == "region" and not observed:
                    continue
                row = _vep_row(rec, all_tx, ref, alt, len(alts) > 1,
                               sequences[edits[it].contig] if kind == "region" else None, identities.get(it))
                if kind != "region" and observed and rec.get("assembly_name") == assembly:
                    try:
                        c = chromosome(assembly, observed[0])
                        edit = variants.Edit(c, observed[1]-1, observed[2], observed[3])
                        if 0 <= edit.start <= edit.end <= c.length:
                            row.update(tools._identity_fields(variants.identify(edit, tools.Sequence(c))))
                    except ToolInputError:
                        pass
                row.update(input=it, assembly=assembly, ref_check=ref_checks.get(it), annotation_status="annotated")
                rows_by_input[it].append(row)
    rows = [row for it in items for row in (rows_by_input[it] or [{
        "input": it, "assembly": assembly, "ref_check": ref_checks.get(it),
        "annotation_status": "local_miss" if worker and it in edits else "no_annotation", "transcripts": [],
    }])]
    for row in rows:
        # VEP does not identify its embedded gnomAD dataset in this response.
        row.update(reference_assembly=assembly, gnomad_dataset=None)
        if row["input"] in resolutions:
            row["input_resolution"] = resolutions[row["input"]]
        if "normalization_status" not in row:
            row.update(tools._identity_fields(identities.get(row["input"], {"status": "reference_unavailable"})))
    return rows
