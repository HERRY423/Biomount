"""Scan local papers, VCF sites and differential-expression tables against public evidence."""

import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
import tempfile
from urllib.parse import quote, unquote
import zlib

from . import advisory_audit as audit, capture, delta_shards, study_tables
from .local import _stamp
from .radar_records import allele_key

PAPERS = (".bib", ".md", ".qmd", ".txt")
_SYMBOL = re.compile(r"(?<![\w:/.-])(?:[A-Z][A-Z0-9-]{2,29})(?![\w-])")
_EXPLICIT = re.compile(r"\bgene:([A-Za-z0-9._@-]{1,80})")
_CIVIC = re.compile(r"\b(?:CIViC[: ]+EID|civicdb\.org/links/evidence_items/)([1-9][0-9]{0,11})\b", re.I)
_LITERAL = re.compile(r"(?:chr)?([1-9]|1[0-9]|2[012]|X|Y|MT)\t([1-9][0-9]{0,8})\t(?:\.|rs[0-9]+)"
                      r"\t([ACGT]{1,200})\t([ACGT]{1,200})\t[^\t]*\t[^\t]*\t\.(?:\t.*)?").fullmatch
_ACTION = {
    "tier_shift": "Recheck conclusions against the changed germline band.",
    "new_conflict": "Review competing submissions for the specific condition.",
    "conflict_to_tier": "Reopen the previously disputed conclusion for review.",
    "intermediate_change": "Inspect intervening releases before treating matching endpoints as stable.",
    "history_gap": "Check identity and coverage at the first gap before comparing later releases.",
    "retraction": "Read the notice and revisit every claim citing the original.",
    "temporary_removal": "Check the temporary removal and any later restoration on the publisher's page.",
    "reinstatement": "Read the reinstatement and previous notice together.",
    "notice_history": "Review the notice history before assigning a current status.",
    "notice_direction": "Check both publisher pages to identify the affected work. The direction is unclear.",
    "renamed": "Confirm the stable HGNC ID before updating the symbol.",
    "merged_split": "Resolve the withdrawn identifier against its successors.",
    "withdrawn": "Check the withdrawn HGNC entry.",
    "ambiguous_symbol": "Disambiguate the historical symbol by stable ID.",
    "transcript_mismatch": "Check the declared transcript and version against MANE Select.",
    "transcript_unversioned": "Obtain the transcript version before comparing sequences.",
    "classification_availability": "Check why an aggregate classification appeared or disappeared.",
    "conflict_unresolved": "Read the updated record before treating the dispute as resolved.",
    "correction": "Check which cited result the correction affects.",
    "expression_of_concern": "Review the notice before relying on the cited result.",
    "evidence_changed": "Review the changed CIViC evidence fields.",
    "evidence_added": "Check whether the added CIViC record applies to this claim.",
    "evidence_absent": "Check the status of the missing CIViC record.",
    "cook_outlier_reported": "Inspect the reported outlier diagnostic.",
    "cook_outlier_replayed": "Check the high Cook distance. Disabling Cook filtering restored a raw p-value.",
    "independent_filter_replayed": "Check the mean count. Disabling independent filtering restored adjusted p.",
    "raw_and_adjusted_missing": "Obtain exclusion diagnostics before assigning a cause.",
    "adjusted_missing_unexplained": "Check independent filtering and the tested family.",
    "independent_filter_reported": "Check the reported independent filtering threshold.",
    "zero_mean": "Separate zero-mean rows from tested rows.",
    "identity_mismatch": "Resolve the conflicting allele and accession before interpreting.",
    "identity_unresolved": "Check identifier values and their assignment to this alternate allele.",
    "comparison_missing": "Check release coverage and identifier continuity.",
    "symbol_absent": "Check the current HGNC record before resolving this symbol.",
    "other_change": "Compare the original labels and the condition under review.",
}
_URGENT = {"new_conflict", "tier_shift", "retraction", "identity_mismatch", "notice_history", "notice_direction",
           "temporary_removal", "identity_unresolved"}

_ID_FIELDS = {"ALLELEID", "VCV", "VariationID", "CLNHGVS"}


def _identifier_value(raw, number, count, ordinal):
    """An explicit dot has no identity assertion. None means the value cannot be assigned."""
    if raw == ".":
        return "."
    values = raw.split(",")
    if number == "A" and len(values) == count:
        return unquote(values[ordinal])
    if number == "R" and len(values) == count + 1:
        return unquote(values[ordinal + 1])
    if count == len(values) == 1 and number in ("1", "."):
        return unquote(raw)
    return None


def _link(event):
    """Construct a human reference from a public key. The scanner never opens it."""
    source, name = event["source"], event["id"]
    if source == "clinvar" and re.fullmatch(r"VCV[0-9]{9,12}", name):
        return f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{int(name[3:])}/"
    if source == "civic" and re.fullmatch(r"CIViC:EID[1-9][0-9]*", name):
        return "https://civicdb.org/links/evidence_items/" + name.split("EID")[1]
    if source in {"hgnc", "mane"} and re.fullmatch(r"HGNC:[1-9][0-9]*", name):
        return "https://www.genenames.org/data/gene-symbol-report/#!/hgnc_id/" + name
    if source == "retractions" and audit.DOI.fullmatch(event.get("notice") or ""):
        return "https://doi.org/" + quote(event["notice"], safe="/")
    if source == "retractions" and event["kind"] == "notice_direction":
        return "https://doi.org/" + quote(event["record_doi"], safe="/")
    return None


def _documents(path, digest):
    bib = path.name.lower().removesuffix(".gz").endswith(".bib")
    text = study_tables.read(path, 32 << 20)
    digest.update(text)
    lines = text.decode("utf-8-sig").split("\n")
    for num, line in enumerate(audit._bib_lines(lines) if bib else lines, 1):
        refs = {"".join(k.split()) for k in audit.MENTION.findall(line)}
        refs.update(audit._citations(line, bib=bib))
        refs.update(audit._TRANSCRIPT.findall(line))
        refs.update("CIViC:EID" + k for k in _CIVIC.findall(line))
        refs.update("gene:" + k for k in _EXPLICIT.findall(line))
        # Plain uppercase symbols are review candidates. Leave identifier
        # fragments, publication keys, URLs and accession prefixes alone.
        stripped = re.sub(r"(?:https?://|10\.\d{4,9}/)\S+|\b(?:HGNC|PMID|VCV|EID|CIViC)[:\d]\S*", "", line)
        refs.update("gene:" + k for k in _SYMBOL.findall(stripped) if not k.isdecimal())
        if refs:
            yield num, None, sorted(refs)


class _Sites:
    """Resolver for audit._references. Genotypes never contribute to a site match."""

    def __init__(self, assembly, db=None):
        self.assembly = assembly
        self.counts = Counter()
        self.accessions = set()
        self.fields = None
        self.numbers = {}
        self.clinvar = False
        self.db = db
        self.prefix = None

    def select_assembly(self, build):
        self.assembly = build
        if build and self.db is not None:
            self.prefix = (self.db.prefix + build + ":").encode("ascii")

    def numbered(self, stream, checksum):
        """Filter complete blocks only after the regular parser verified the build and header."""
        base = 0
        while header := stream.readline():
            checksum.update(header)
            base += 1
            line = header.removesuffix(b"\n").decode("utf-8")
            clean = line.rstrip("\r")
            self.clinvar |= clean.lower() == "##source=clinvar"
            if clean.startswith("##INFO=<") and clean.endswith(">"):
                attributes = dict(audit._CONTIG.findall(clean[8:-1]))
                key = attributes.get("ID")
                if key in _ID_FIELDS:
                    if key in self.numbers:
                        raise ValueError("duplicate VCF identity header")
                    self.numbers[key] = attributes.get("Number", ".")
            yield base, line
            if header.startswith(b"#CHROM\t"):
                break
        else:
            return
        if self.prefix is None or self.db.candidates is None or header.count(b"\t") != 7:
            yield from enumerate(audit._lines(stream, checksum), base + 1)
            return
        data = bytearray(256 << 10)
        view = memoryview(data)
        left = 0
        while n := stream.readinto(view[left:]):
            size = left + n
            checksum.update(view[left:size])
            end = data.rfind(b"\n", left, size) + 1
            if end:
                rows = data.count(b"\n", 0, end)
                keep = self.db.candidates(self.db.buf, self.prefix, data, end, rows)
                if keep is None:
                    yield from enumerate(data[:end-1].decode("utf-8").split("\n"), base + 1)
                else:
                    if len(keep) < rows:
                        self.counts["literal_alleles"] += rows - len(keep)
                        self.counts["outside_delta"] += rows - len(keep)
                    for line, start, stop in keep:
                        yield base + line + 1, data[start:stop].decode("utf-8")
                base += rows
                data[:size-end] = data[end:size]
            left = size - end
            if left == len(data):
                # Preserve a long annotation or genotype row across any number of blocks.
                rest = stream.readline()
                checksum.update(rest)
                base += 1
                yield base, (data + rest.removesuffix(b"\n")).decode("utf-8")
                left = 0
        if left:
            yield base + 1, data[:left].decode("utf-8")

    def literal(self, line):
        if self.assembly and (match := _LITERAL(line)):
            chrom, pos, ref, alt = match.groups()
            if ref != alt:
                self.accessions = ()
                self.fields = None
                self.counts["literal_alleles"] += 1
                # The exact build, REF and ALT are still checked for every possible match.
                if self.db and len(ref) == len(alt) == 1 and not self.db.possible_snv(pos):
                    self.counts["outside_delta"] += 1
                    return ()
                return (allele_key(self.assembly, chrom, pos, ref, alt),)
        return None

    def resolve(self, fields, refs):
        if len(fields) < 8:
            raise ValueError("truncated VCF record")
        chrom, pos, _, ref, alts = fields[:5]
        if not re.fullmatch("[1-9][0-9]{0,8}", pos):
            raise ValueError("invalid VCF position")
        alts = alts.upper().split(",")
        if len(set(alts)) != len(alts):
            raise ValueError("duplicate alternate allele")
        self.accessions = {k.partition(".")[0] for k in refs if k.startswith("VCV")}
        self.fields = fields
        sites = []
        for alt in alts:
            if not self.assembly:
                self.counts["missing_assembly"] += 1
            elif (not re.fullmatch(r"(?:chr)?(?:[1-9]|1[0-9]|2[012]|X|Y|MT)", chrom)
                  or ref.upper() == alt or not all(re.fullmatch("[ACGT]{1,200}", s) for s in (ref.upper(), alt))):
                self.counts["out_of_scope"] += 1
            else:
                sites.append(allele_key(self.assembly, chrom, pos, ref.upper(), alt))
                self.counts["literal_alleles"] += 1
        return sites + [k for k in refs if not k.startswith("VCV")]

    def identity(self, token):
        """Bind INFO only on candidate sites. Do not retain raw fields or genotypes in a finding."""
        if self.fields is None or not token.startswith(("GRCh37:", "GRCh38:")):
            return self.accessions, {}
        fields = self.fields
        alts = fields[4].upper().split(",")
        ordinal = alts.index(token.rsplit("-", 1)[-1])
        seen, bindings = set(), {}
        for piece in fields[7].split(";"):
            key, _, raw = piece.partition("=")
            if key not in _ID_FIELDS:
                continue
            if key in seen:
                raise ValueError("duplicate VCF identity annotation")
            seen.add(key)
            value = _identifier_value(raw, self.numbers.get(key, "."), len(alts), ordinal)
            if value == ".":
                continue
            if not value:
                # Cardinality is a property of the entire array. A value that
                # cannot be assigned to this ALT is different from a VCF dot.
                bindings[key] = None
            elif key == "CLNHGVS":
                # An indel can be shifted relative to the VCF. Restrict this check
                # to an explicit genomic substitution with unambiguous bases.
                match = audit._HGVS.fullmatch(value)
                if match and ">" in match[3] and len(fields[3]) == len(alts[ordinal]) == 1:
                    bindings[key] = bool(audit._clinical(key, value, fields, alts[ordinal], self.assembly, Counter()))
            elif key == "VCV":
                bindings[key] = (value.partition(".")[0] if re.fullmatch(
                    r"VCV[0-9]{9,12}(?:\.[0-9]+)?", value) else None)
            elif re.fullmatch(r"[1-9][0-9]{0,11}", value):
                bindings[key] = f"VCV{int(value):09d}" if key == "VariationID" else value
            else:
                bindings[key] = None
        accessions = self.accessions
        if seen & {"VCV", "VariationID"}:
            # The shared audit parser collects all accessions in a row. Only
            # the ID column is row-wide when INFO supplies per-ALT identities.
            accessions = {k.partition(".")[0] for k in audit.MENTION.findall(fields[2]) if k.startswith("VCV")}
            if self.clinvar:
                accessions.update(f"VCV{int(k):09d}" for k in fields[2].split(";") if re.fullmatch("[0-9]{1,12}", k))
        return accessions, bindings


def _check_identity(item, accessions, bindings):
    conflicts, unknown = [], []
    if accessions and item["id"] not in accessions:
        conflicts.append("ID")
    elif len(accessions) > 1:
        unknown.append("ID")
    for key, value in bindings.items():
        expected = item.get("allele_id") if key == "ALLELEID" else item["id"]
        if value is None or expected is None:
            unknown.append(key)
        elif (not value if key == "CLNHGVS" else value != str(expected)):
            conflicts.append(key)
    if not (conflicts or unknown):
        return item
    return dict(item, reported_kind=item["kind"], identity_fields=sorted(conflicts + unknown),
                kind="identity_mismatch" if conflicts else "identity_unresolved")


def _event(token, items, accessions, temporary_removals=(), bindings=None):
    kinds = {v["kind"] for v in items}
    for item in items:
        kind = item["kind"]
        if kind == "select":
            if token in item["after"]:
                continue
            kind = ("transcript_unversioned" if "." not in token and any(
                token == x.partition(".")[0] for x in item["after"]) else "transcript_mismatch")
        elif (item["source"] == "retractions" and kind != "notice_direction"
              and {"retraction", "reinstatement"} <= kinds):
            kind = "notice_history"
        elif item["source"] == "clinvar" and (accessions or bindings):
            item = _check_identity(item, accessions, bindings or {})
            kind = item["kind"]
        if item["source"] == "retractions" and item["id"] in temporary_removals:
            # Keep a mixed history, a reinstatement or a correction visible.
            item = dict(item, temporary_removal=True, reported_kind=item["kind"])
            if kind == "retraction":
                kind = "temporary_removal"
        yield {**item, "kind": kind}


def _matches(path, db, assembly, stats):
    digest, matched = sha256(), defaultdict(list)
    site = path.name.lower().endswith((".vcf", ".vcf.gz"))
    resolver = _Sites(assembly, db)
    rows = (audit._references(path, True, digest, resolver=resolver, numbered_vcf=resolver.numbered)
            if site else _documents(path, digest))
    for line, _, tokens in rows:
        for token in tokens or ():
            if site and token.startswith("VCV"):
                continue
            key = token.partition(".")[0] if token.startswith(("VCV", "NM_", "NR_", "ENST")) else token
            if db.contains(key):
                matched[key].append((line, token, *resolver.identity(token)))
            elif key.startswith(("GRCh37:", "GRCh38:")):
                resolver.counts["outside_delta"] += 1
    stats.update(decoded_sha256=digest.hexdigest(), type="vcf" if site else "paper")
    events = db.lookup(matched)
    # A correction page can point to a retraction of the underlying paper.
    # Preserve the source label. Flag a shared identifier on all aliases
    # of that record in this document without requesting any extra ranges.
    shared = {e["id"] for k, rows in events.items() if k.startswith("doi:")
              for e in rows if e["source"] == "retractions" and e["notice"] == k[4:]}
    if site:
        # A 64-bit candidate still needs exact equality in the verified page.
        for key in matched.keys() - events.keys():
            if key.startswith(("GRCh37:", "GRCh38:")):
                resolver.counts["outside_delta"] += len(matched[key])
        stats.update(assembly=resolver.assembly, sites=dict(resolver.counts))
    stats["matched_keys"] = len(events)
    seen = set()
    # Physical index order must never decide which line a reviewer sees first.
    for key in sorted(events, key=lambda k: (matched[k][0][0], k)):
        records = events[key]
        for line, token, accessions, bindings in matched[key]:
            for event in _event(token, records, accessions, db.temporary_removals, bindings):
                identity = line, event["source"], event["id"], event["kind"]
                if identity in seen:
                    continue
                seen.add(identity)
                if event["source"] == "retractions" and event["id"] in shared:
                    event["notice_identity"] = "shared_doi"
                yield {**event, "line": line, "matched": token}


def _screen(path, db, assembly, stats, diagnostics):
    name = path.name.lower().removesuffix(".gz")
    if name.endswith(PAPERS + (".vcf",)):
        yield from _matches(path, db, assembly, stats)
    elif name.endswith((".tsv", ".csv")):
        result = study_tables.de(path, diagnostics=diagnostics)
        for key, r in result.pop("excluded").items():
            yield dict(source="deseq2", id=key, kind=r.pop("reason"), **r)
        stats.update(type="de", **result)
    else:
        raise ValueError("expected a paper, VCF or DESeq2 table")


def scan(paths, *, assembly=None, limit=30, diagnostics=None, **options):
    if assembly not in (None, "GRCh37", "GRCh38"):
        raise ValueError("expected GRCh37 or GRCh38")
    if not paths or len(paths) > 100 or type(limit) is not int or not 1 <= limit <= 100000:
        raise ValueError("supply 1-100 inputs and a limit of 1-100000 rows")
    if diagnostics is not None:
        if sum(Path(p).name.lower().removesuffix(".gz").endswith((".tsv", ".csv")) for p in paths) != 1:
            raise ValueError("supply exactly one DESeq2 table with diagnostics")
        diagnostics = Path(diagnostics)
    counts, files, examples, more = Counter(), [], {}, [[], []]
    distinct = defaultdict(set)
    with delta_shards.Shards(**options) as db:
        for i, path in enumerate(map(Path, paths), 1):
            if path.is_symlink() or not path.is_file():
                raise ValueError("supply regular local files")
            before = _stamp(path)
            stats = {"file": i}
            found = Counter()
            for event in _screen(path, db, assembly, stats, diagnostics):
                kind = event["kind"]
                found[kind] += 1
                identity = (event["source"], event["id"])
                distinct[kind].add((i, *identity) if event["source"] == "deseq2" else identity)
                # Keep one example of each problem per input, then fill spare
                # rows. A long VCF must not hide the only cited notice.
                category = (i, kind)
                priority = int(kind not in _URGENT)
                if category not in examples or len(more[priority]) < limit:
                    row = dict(event, file=i, action=_ACTION.get(kind, "Review the linked source record."))
                    if event.get("temporary_removal") and kind != "temporary_removal":
                        row["action"] += " Check the temporary removal timeline."
                    if event.get("notice_identity") == "shared_doi":
                        shared = ("The work and notice share a DOI. Check the publisher's update "
                                  "history to identify the affected article.")
                        row["action"] = row["action"] + " " + shared if event.get("temporary_removal") else shared
                    if url := _link(event):
                        row["review_url"] = url
                    if kind == "notice_direction":
                        row["related_url"] = "https://doi.org/" + quote(event["target_doi"], safe="/")
                    if category not in examples:
                        examples[category] = row
                    else:
                        more[priority].append(row)
            if before != _stamp(path):
                raise ValueError("input changed during review")
            files.append(dict(stats, counts=dict(found)))
            counts.update(found)
        events = sorted(examples.values(), key=lambda row: row["kind"] not in _URGENT)
        events = (events + more[0] + more[1])[:limit]
        return dict(release=db.report, inputs=files, counts=dict(sorted(counts.items())),
                    options={"assembly": assembly, "limit": limit},
                    unique_records={k: len(v) for k, v in sorted(distinct.items())},
                    findings=events, omitted=sum(counts.values()) - len(events),
                    scope="Public change candidates and local quality checks. A miss has no stability implication.")


def _description(e):
    a, b = e.get("before"), e.get("after")
    if "identity_fields" in e:
        return "  Check " + ", ".join(e["identity_fields"]) + " before using this record."
    if e["kind"] == "cook_outlier_replayed":
        return f"  Cook {e['max_cook']:.4g} > {e['cook_cutoff']:.4g}  (diagnostics L{e['diagnostic_line']})"
    if e["kind"] == "independent_filter_replayed":
        return f"  mean {e['base_mean']:.4g} < {e['filter_threshold']:.4g}  (diagnostics L{e['diagnostic_line']})"
    if "history" in e:
        rows = e["history"]
        steps = [f"{m} {label or e['gap']}" for i, (m, label) in enumerate(rows)
                 if i == 0 or rows[i-1][1] != label]
        return "  " + " -> ".join(steps)
    if e["source"] in ("clinvar", "hgnc"):
        after = ", ".join(b) if isinstance(b, list) else b
        return f"  {a or 'absent'} -> {after or 'absent'}"
    if e["source"] == "mane":
        return "  " + e["matched"] + " vs " + (", ".join(b) or "no current Select")
    if e["source"] == "retractions":
        provenance = "publisher via Crossref" if e.get("origin") == "crossref-publisher" else "Retraction Watch"
        if e.get("temporary_removal"):
            provenance += "  (" + e["reported_kind"] + ", temporary removal)"
        if e.get("via") == "pmc-identifiers":
            doi = e["target_doi"] if e["kind"] == "notice_direction" else e["original_doi"]
            provenance += "  (PMC match to " + doi + ")"
        return "  " + e["matched"] + "  " + str(e["date"]) + "  " + provenance
    if e["source"] == "civic" and a and b:
        return "  " + ", ".join(f"{k} {a.get(k)} -> {b.get(k)}" for k in sorted(a.keys() | b.keys())
                                 if a.get(k) != b.get(k))
    return ""


def display(result):
    report = result["release"]
    urgent = sum(n for k, n in result["counts"].items() if k in _URGENT)
    total = sum(result["counts"].values())
    print(f"Evidence radar  {report['observed']}  |  {total} finding{'s' if total != 1 else ''}  |  "
          f"{urgent} urgent  |  {report['blocks_read']}/{report['blocks_total']} blocks")
    if window := report.get("clinvar_window"):
        print(f"ClinVar  {window['baseline']} to {window['current']}")
    print("  ".join(f"{n} {k.replace('_', ' ')}" for k, n in result["counts"].items()) or "No matching events")
    if result["unique_records"] != result["counts"]:
        print("Distinct source records  " + "  ".join(f"{k} {n}" for k, n in result["unique_records"].items()))
    for f in result["inputs"]:
        if f["type"] == "de":
            print(f"  #{f['file']}  {f['tested']}/{f['total']} tested, BH on observed rows "
                  + ("consistent" if f["bh_valid"] else "unresolved"))
        if f["type"] == "vcf":
            sites = f["sites"]
            n = sites.get("literal_alleles", 0)
            gaps = sites.get("outside_delta", 0)
            print(f"  #{f['file']}  {f['assembly'] or 'assembly unknown'}  {n - gaps}/{n} literal alleles matched"
                  f"  |  {gaps} outside delta  |  {sites.get('out_of_scope', 0)} out of scope"
                  f"  |  {sites.get('missing_assembly', 0)} lack assembly")
            if sites.get("missing_assembly"):
                print("       Confirm the genome build and rerun with --assembly GRCh37 or --assembly GRCh38.")
    for e in result["findings"]:
        print(f"  #{e['file']} L{e['line']}  {e['kind'].replace('_', ' ')}  {e['id']}{_description(e)}")
        print("       " + e["action"] + ("  " + e["review_url"] if "review_url" in e else ""))
        if "related_url" in e:
            print("       " + e["reason"].replace("_", " ") + "  " + e["related_url"])
    if result["omitted"]:
        print(f"  {result['omitted']} more findings. Use --limit to display more.")
    print(result["scope"])


def demo(root, baseline=None):
    files = {"note.qmd": "SEPT9 and PARK2. NM_000014.5. CIViC:EID12652\n",
             "paper.bib": "@article{example, doi={10.1002/jcp.22146}}\n",
             "sites.vcf": "##fileformat=VCFv4.2\n##reference=GRCh38\n"
                          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                          "1\t110064634\t.\tG\tA\t.\t.\t.\n1\t11022340\t.\tA\tG\t.\t.\t.\n"}
    if baseline == "2026-11":
        files["sites.vcf"] = ("\n".join(files["sites.vcf"].splitlines()[:3]) + "\n"
                              "13\t109782071\t.\tT\tC\t.\t.\t.\n1\t11126694\t.\tG\tA\t.\t.\t.\n"
                              "18\t44953158\t.\tC\tT\t.\t.\t.\n")
    for k, raw in files.items():
        (root / k).write_bytes(raw.encode())
    table = delta_shards.BUNDLED / "treatment_mCherry_hND6_.deseq2.results.tsv"
    delta_shards._pin(delta_shards._local(table, 1 << 20), delta_shards.DEMO_TABLE)
    return [root / k for k in files] + [table]


def scan_demo(root, **options):
    return scan(demo(root, options.get("clinvar_from")),
                diagnostics=delta_shards.de_control()["diagnostics"], **options)


def command(argv):
    p = argparse.ArgumentParser(prog="bm radar", description=__doc__, allow_abbrev=False)
    p.add_argument("files", type=Path, nargs="*", help=".bib .md .qmd .vcf[.gz] .tsv .csv")
    p.add_argument("--demo", action="store_true", help="try a short public example")
    p.add_argument("--diagnostics", type=Path, help="paired DESeq2 diagnostics for a single results table")
    p.add_argument("--assembly", choices=["GRCh37", "GRCh38"], help="require this VCF assembly")
    p.add_argument("--limit", type=int, default=10, help="maximum findings to show (default 10), counts stay complete")
    p.add_argument("--json", action="store_true")
    receipts = p.add_mutually_exclusive_group()
    receipts.add_argument("--out", type=Path, help="new private JSON receipt")
    receipts.add_argument("--check", type=Path, help="repeat the scan and require an exact receipt match")
    p.add_argument("--fail-on", choices=("any", "urgent", "never"), default="never")
    p.add_argument("--native", type=Path, help="trusted native search library")
    delta_shards.add_options(p)
    a = p.parse_intermixed_args(argv)
    if bool(a.files) == a.demo or a.demo and a.diagnostics is not None:
        p.error("supply local files or --demo")
    try:
        options = dict(assembly=a.assembly, limit=a.limit, native=a.native, **delta_shards.options(a))
        if a.demo:
            with tempfile.TemporaryDirectory() as tmp:
                result = scan_demo(Path(tmp), **options)
        else:
            result = scan(a.files, diagnostics=a.diagnostics, **options)
        if a.out:
            capture._publish(a.out, result)
        if a.check:
            capture._check_receipt(a.check, result)
        if a.json:
            print(json.dumps(result, sort_keys=True, allow_nan=False))
        else:
            display(result)
            if a.check:
                print("Local receipt replay matched.")
        return int(a.fail_on == "any" and bool(result["counts"]) or
                   a.fail_on == "urgent" and bool(_URGENT & result["counts"].keys()))
    except (ValueError, OSError, KeyError, TypeError, csv.Error, EOFError, zlib.error) as exc:
        print(f"bm radar: {exc}", file=sys.stderr)
        return 2
