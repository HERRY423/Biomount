"""Join imported evidence changes to one private, verified local baseline. Never activate a release."""

from collections import Counter, defaultdict
from contextlib import contextmanager
import gzip
import hashlib
import re
from urllib.parse import unquote

from . import advisory, claims, drift_compare, execution, impact, impact_report, workflow
from .drift_records import Side
from .drift_schema import RULES, settings
from .observations import ROW_COLUMNS, TRANSCRIPT_COLUMNS
from .observatory_sources import CATEGORIES, DOI, ENSEMBL, EVENTS, REFSEQ
from .projects import json_bytes

GUARDS = ("clinvar.membership", "clinvar.variation_id")
MENTION = re.compile(
    r"(?<![A-Za-z0-9_])(?:VCV[0-9]{9,12}(?:\.[0-9]+)?|HGNC:[0-9]+|"
    r"PMID:\s*[0-9]+|ENS(?:MUS|DAR)?G[0-9]{11}(?:\.[0-9]+)?|MGI:[1-9][0-9]*|"
    r"ZDB-GENE-[0-9]+-[0-9]+|AT[1-5MC]G[0-9]{5}|ga4gh:VA\.[A-Za-z0-9_-]{32})(?![A-Za-z0-9_]|[.][0-9])"
)


_TRANSCRIPT = re.compile(rf"(?<![\w.])(?:{REFSEQ.pattern}|{ENSEMBL.pattern})(?!\w|\.\d)")
_BIB_FIELD = re.compile(r'(?:^|,)\s*(pmid|doi)\s*=\s*(?:\{([^{}]+)\}|"([^"]+)"|([0-9]+))(?=\s*(?:[,})]|$))', re.I)
_DOI = re.compile(
    r"(?<![\w/])(doi:\s*|https?://(?:dx\.)?doi\.org/)?"
    r"(" + DOI.pattern + r")(?![-\w.;()/:+%<])", re.I)
_PUBMED = re.compile(
    r"(?<![\w./])https?://(?:pubmed\.ncbi\.nlm\.nih\.gov/|(?:www\.)?ncbi\.nlm\.nih\.gov/pubmed/)"
    r"([1-9][0-9]{0,8})(?=/?(?:[?#]|[.,;]?(?:$|[\s)\]>])))", re.I)

_BUILD = re.compile(
    r"(?<![a-z0-9])(?:grch(?:37|38)(?:\.p[0-9]+)?|hg19|hg38|b37|b38|hs37d5|hs38dh|"
    r"human_g1k_v37|homo_sapiens_assembly19|assembly37|assembly38)(?![a-z0-9])", re.I)
_CONTIG = re.compile(r'(?:^|,)\s*([\w.]+)\s*=\s*("(?:[^"\\]|\\.)*"|[^,"]*)\s*')
_DECLARATION = re.compile(r"##(?:reference|assembly|contig)\s*=", re.I | re.ASCII)
_INDEX = re.compile(r"(?:file:)?/(?:[^?#]*/)?index/?", re.I)
_BUILD_HINT = re.compile(r"(?:grc[a-z]|hg|mm|hs|assembly|(?<![a-z])b)[_.-]?\d", re.I)


def _vcf_build(line, selected, explicit, lengths):
    """Read declarations as text only. Never open paths or echo sample metadata."""
    from .reference import CONTIGS
    key, _, value = line.partition("=")
    key, value = key.strip().lower(), value.strip()
    builds = set()
    opaque = False
    if key == "##contig":
        fields = {}
        if not (value.startswith("<") and value.endswith(">")):
            raise ValueError("invalid VCF contig declaration")
        offset = 0
        for match in _CONTIG.finditer(value[1:-1]):
            name, field = match.groups()
            if match.start() != offset:
                raise ValueError("invalid VCF contig declaration")
            offset = match.end()
            name = name.lower()
            if name in fields:
                raise ValueError("duplicate VCF contig assembly or attribute")
            fields[name] = field.strip().strip('"')
        if not fields.get("id") or offset != len(value) - 2:
            raise ValueError("invalid VCF contig declaration")
        chrom = fields["id"].upper().removeprefix("CHR")
        # Resolve aliases like the row parser. Versioned primary accessions
        # are independent build declarations, including in length-only headers.
        if chrom.startswith("NC_"):
            for build in ("GRCh37", "GRCh38"):
                contig = CONTIGS.get((build, chrom))
                if contig and contig.chrom != "MT":
                    builds.add(build)
                    chrom = contig.chrom
                    break
        if chrom.isdecimal():
            chrom = chrom.lstrip("0")
        # Truncated chromosomes in public test panels do not identify a build.
        if chrom.isdecimal() or chrom in ("X", "Y"):
            contig = CONTIGS.get((selected, chrom))
            if explicit and contig and "length" in fields:
                lengths[chrom] = lengths.get(chrom, True) and fields["length"] == str(contig.length)
            for build in ("GRCh37", "GRCh38"):
                contig = CONTIGS.get((build, chrom))
                if contig and fields.get("length") == str(contig.length):
                    builds.add(build)
        value = fields.get("assembly")
    if value is not None:
        # GATK can write a bare build number in an assembly field. Never
        # interpret a numeric path component or run number as a genome build.
        if key in ("##contig", "##assembly") and value in ("37", "38"):
            value = "GRCh" + value
        value = unquote(value).partition("?")[0].partition("#")[0]
        tokens = _BUILD.findall(value)
        if not tokens or any(hit.start() == 0 or not hit.string[hit.start() - 1].isalnum()
                             for hit in _BUILD_HINT.finditer(_BUILD.sub(" ", value))):
            # DRAGEN can record only a local index location. Require independent
            # header evidence before accepting it, even if --assembly was given.
            if explicit and (key != "##reference" or not _INDEX.fullmatch(value) or _BUILD_HINT.search(value)):
                raise ValueError("unrecognized VCF assembly declaration")
            opaque = True
        for token in tokens:
            old = token.lower() in ("hg19", "homo_sapiens_assembly19") or "37" in token.split(".")[0]
            builds.add("GRCh37" if old else "GRCh38")
    if selected:
        builds.add(selected)
    if len(builds) > 1:
        raise ValueError("VCF reference and contig declarations must agree with --assembly")
    return next(iter(builds), None), opaque


@contextmanager
def _input(path, columnar_vcf):
    with path.open("rb") as raw:
        if path.suffix.lower() != ".gz":
            yield raw
            return
        # BGZF has many small gzip members. Decode them in native code when
        # the public delta already uses Arrow. Keep ordinary gzip portable.
        header = raw.peek(16)[:16]
        pa = None
        if columnar_vcf and header[:4] == b"\x1f\x8b\x08\x04" and header[10:] == b"\x06\0BC\x02\0":
            try:
                import pyarrow as pa
            except ModuleNotFoundError as exc:
                if exc.name != "pyarrow":
                    raise
        # BGZF is concatenated gzip. Only choose a decoder before reading.
        # A damaged member must still abort the scan with either decoder.
        if pa is not None:
            reader = pa.input_stream(raw, compression="gzip", buffer_size=256 << 10)
        else:
            reader = gzip.GzipFile(fileobj=raw, mode="rb")
        with reader:
            yield reader


def _lines(stream, checksum):
    """Hash decompressed bytes in blocks. Decode only at complete LF boundaries."""
    pending = bytearray()
    while block := stream.read(256 << 10):
        checksum.update(block)
        end = block.rfind(b"\n")
        if end < 0:
            pending.extend(block)
            continue
        complete = pending + block[:end] if pending else block[:end]
        pending = bytearray(block[end+1:])
        yield from complete.decode("utf-8").split("\n")
    if pending:
        yield pending.decode("utf-8")


_BIB_OPEN = re.compile(r"@([a-z][\w-]*)\s*([{(])", re.I)
_BIB_CONTINUATION = re.compile(r'(?:^|,)\s*(pmid|doi)\s*=\s*([{"]?)\s*$', re.I)


def _bib_lines(lines):
    """Keep physical line numbers, skipping citation keys and non-entry directives."""
    close = pending = ""
    depth = 0
    quoted = ignore = citation_key = False
    for raw in lines:
        text, i = [], 0
        while i < len(raw):
            if not close:
                if raw[i].isspace() or raw[i] == "\ufeff":
                    i += 1
                    continue
                entry = _BIB_OPEN.match(raw, i)
                if not entry:
                    break  # outside an entry, including a percent comment
                close = "}" if entry[2] == "{" else ")"
                ignore = entry[1].lower() in ("comment", "string", "preamble")
                citation_key = not ignore
                i = entry.end()
                continue
            char = raw[i]
            i += 1
            if char == "%":
                break
            if char == "\\":
                char += raw[i:i+1]
                i += 1
            elif char == "{":
                depth += 1
            elif char == "}" and depth:
                depth -= 1
            elif not depth:
                if char == '"' and not ignore:
                    quoted = not quoted
                elif not quoted and char == close:
                    close = ""
                    text.append(" ")
                    continue
                elif not quoted and char == ",":
                    citation_key = False
            if not ignore and not citation_key:
                text.append(char)
        line = "".join(text)
        if pending and line.strip():
            line = pending + line
            pending = ""
        match = _BIB_CONTINUATION.search(line) if close and not ignore else None
        if match:
            pending = match[0]
        yield line


def _citations(line, *, bib=False):
    if bib:
        # Explicit fields may contain short numeric DOI suffixes. Do not
        # mistake numeric citation keys, volumes or publication years for PMIDs.
        for name, *parts in _BIB_FIELD.findall(line):
            value = "".join(parts).strip().lower()
            if name.lower() == "pmid" and re.fullmatch("[1-9][0-9]{0,11}", value):
                yield "PMID:" + value
            elif name.lower() == "doi" and DOI.fullmatch(value):
                yield from _citations("doi:" + value)
    yield from ("PMID:" + k for k in _PUBMED.findall(line))
    for label, value in _DOI.findall(line):
        doi = value.lower().rstrip(".;")
        for _ in range(doi.count(")") - doi.count("(")):
            doi = doi.removesuffix(")").rstrip(".;")
        # A chapter or page note can touch a DOI. Never manufacture a
        # truncated identifier from an unfinished parenthesized fragment.
        if doi.count("(") != doi.count(")"):
            continue
        suffix = doi.partition("/")[2]
        # PMC bibliographies can join the DOI directly to a page number
        # with a period. Leave short ambiguous ratios alone.
        if any(c.isalnum() for c in suffix) and (label or len(suffix) >= 3 or not suffix.isdecimal()):
            yield "doi:" + doi


_CLINICAL_INFO = ("ALLELEID", "CLNHGVS", "CLNSIG")
_CONSEQUENCES = ("CSQ", "ANN")
_ANNOTATIONS = _CLINICAL_INFO + _CONSEQUENCES
_HGVS = re.compile(r"(NC_[0-9]{6}\.[1-9][0-9]{0,2}):g\.([1-9][0-9]{0,8})"
                   r"([ACGT]>[ACGT]|(?:_[0-9]{1,9})?(?:delins|ins|del|dup|inv)[ACGT]{0,2000})")


def _clinical(key, value, columns, alt, assembly, counts):
    """Allele IDs and Variation IDs are different namespaces. A class never identifies an allele."""
    if key == "ALLELEID" and re.fullmatch("[1-9][0-9]{0,11}", value):
        counts[key] += 1
        return "ALLELEID:" + value
    if key == "CLNSIG":
        if all(v.replace("_", " ") in CATEGORIES for v in value.split("|")):
            counts[key] += 1
    if key == "CLNHGVS" and (match := _HGVS.fullmatch(value)):
        from .reference import CONTIGS
        chrom = columns[0].upper().removeprefix("CHR")
        if not any((c := CONTIGS.get((build, chrom))) and c.accession == match[1]
                   for build in ([assembly] if assembly else ["GRCh37", "GRCh38"])):
            return None
        # HGVS indels may be shifted relative to the original VCF. A simple
        # substitution must agree with the explicit VCF position and alleles.
        if ">" in match[3] or len(columns[3]) == len(alt) == 1:
            if (match[2], match[3]) != (columns[1], columns[3].upper() + ">" + alt):
                return None
        counts[key] += 1
        return "CLNHGVS:" + value


def _consequence_refs(fields):
    """Only declared columns from the annotation, never free text, INFO notes or sample fields."""
    for key in ("FEATURE", "FEATURE_ID", "MANE_SELECT", "MANE_PLUS_CLINICAL"):
        for token in fields.get(key, "").split("&"):
            if _TRANSCRIPT.fullmatch(token):
                yield token
    gene = fields.get("GENE", fields.get("GENE_ID", ""))
    if re.fullmatch(r"ENSG[0-9]{11}(?:\.[0-9]+)?", gene):
        yield gene
    hgnc = fields.get("HGNC_ID", "").removeprefix("HGNC:")
    if re.fullmatch("[1-9][0-9]{0,11}", hgnc):
        yield "HGNC:" + hgnc
    for token in fields.get("PUBMED", "").split("&"):
        if re.fullmatch("[1-9][0-9]{0,11}", token):
            yield "PMID:" + token
    for key in ("EXISTING_VARIATION", "VCV", "VRS_ID"):
        for token in fields.get(key, "").split("&"):
            if token.startswith(("VCV", "ga4gh:VA.")) and MENTION.fullmatch(token):
                yield token


class _Annotations:
    """Header-driven VEP/SnpEff and bcftools annotations. Keep ALT assignment until validation."""

    def __init__(self, counts):
        self.counts = counts
        self.headers = {}

    def header(self, line):
        if not line.startswith("##INFO=<") or not line.endswith(">"):
            return
        attributes = _CONTIG.findall(line[8:-1])
        parts = dict(attributes)
        key = parts.get("ID")
        if key not in _ANNOTATIONS:
            return
        if key in self.headers or len(parts) != len(attributes):
            raise ValueError("duplicate clinical VCF annotation header")
        if key in _CONSEQUENCES:
            description = parts.get("Description", "").strip('"')
            # VEP descriptions may contain additional colons before "Format:".
            names = re.split(r"\bFormat\s*:", description, flags=re.I)[-1]
            if names == description:
                names = description.partition(":")[2]
            names = names.strip().strip("'").strip()
            fields = [s.strip().upper() for s in names.split("|")]
            self.headers[key] = fields if "ALLELE" in fields and len(set(fields)) == len(fields) else ()
        else:
            self.headers[key] = parts.get("Number", ".")

    def parse(self, columns, assembly):
        ref, raw = columns[3].upper(), columns[4].upper()
        alts = raw.split(",")
        valid = {i: alt for i, alt in enumerate(alts, 1) if re.fullmatch("[ACGT]+", alt) and alt != ref}
        if not valid or len(set(alts)) != len(alts) or not re.fullmatch("[ACGT]+", ref):
            return {}
        # A VEP deletion can be represented by '-' and an insertion by its
        # unpadded ALT. Never guess between two trimmed representations.
        exact, vep = defaultdict(set), defaultdict(set)
        for i, alt in valid.items():
            exact[alt].add(i)
            vep[alt].add(i)
            if len(ref) != len(alt) and ref[0] == alt[0]:
                vep[alt[1:] or "-"].add(i)
        by_alt = defaultdict(set)
        seen = set()
        for part in columns[7].split(";"):
            key, _, data = part.partition("=")
            if key not in _ANNOTATIONS:
                continue
            if key in seen:
                raise ValueError("duplicate clinical VCF annotation")
            seen.add(key)
            values = data.split(",")
            if key in _CLINICAL_INFO:
                allowed = ("A",) if len(alts) > 1 else ("A", "1", ".")
                if len(values) != len(alts) or self.headers.get(key, ".") not in allowed:
                    continue
                for i, alt in valid.items():
                    lead = _clinical(key, unquote(values[i-1]), columns, alt, assembly, self.counts)
                    if lead:
                        by_alt[i].add(lead)
                continue
            names = self.headers.get(key)
            if not names:
                continue
            for entry in values:
                row = entry.split("|")
                if len(row) != len(names):
                    continue
                fields = dict(zip(names, row))
                candidates = (vep if key == "CSQ" else exact).get(fields["ALLELE"].upper(), set())
                if "ALLELE_NUM" in fields:
                    candidates = {i for i in candidates if str(i) == fields["ALLELE_NUM"]}
                if len(candidates) != 1:
                    continue
                i, = candidates
                refs = set(_consequence_refs(fields))
                for tag in _CLINICAL_INFO:
                    if tag in fields:
                        lead = _clinical(tag, unquote(fields[tag]), columns, valid[i], assembly, self.counts)
                        if lead:
                            refs.add(lead)
                if refs:
                    by_alt[i].update(refs)
                    self.counts[key] += 1
        return by_alt


def _references(path, vcf, checksum, resolver=None, *, public_delta=False, vcv_ids=None, annotation_counts=None,
                numbered_vcf=None):
    """Only explicit identifiers unless a local reference assembly was selected."""
    header = clinvar = opaque_index = False
    assembly = resolver.assembly if resolver else None
    lengths = {}
    bib = not vcf and path.name.lower().endswith((".bib", ".bib.gz"))
    annotations = _Annotations(annotation_counts if annotation_counts is not None else Counter())
    literal = getattr(resolver, "literal", None)
    with _input(path, public_delta and vcf) as stream:
        if vcf and numbered_vcf is not None:
            numbered = numbered_vcf(stream, checksum)
        else:
            lines = _lines(stream, checksum)
            numbered = enumerate(_bib_lines(lines) if bib else lines, 1)
        for number, raw in numbered:
            line = raw.rstrip("\r")
            if vcf:
                if line.startswith("##"):
                    if header:
                        raise ValueError("unexpected metadata after the VCF header")
                    clinvar |= line.lower() == "##source=clinvar"
                    annotations.header(line)
                    if _DECLARATION.match(line):
                        explicit = resolver is not None and resolver.assembly is not None
                        assembly, opaque = _vcf_build(line, assembly, explicit, lengths)
                        opaque_index |= opaque
                    continue
                # A coordinate resolver can handle literal sites without
                # identifiers or annotations. All other rows take the full path.
                if header and literal and (tokens := literal(line)) is not None:
                    yield number, assembly, tokens
                    continue
                columns = line.split("\t", 8)
                if line.startswith("#CHROM\t"):
                    if header:
                        raise ValueError("repeated VCF header")
                    if columns[:8] != "#CHROM POS ID REF ALT QUAL FILTER INFO".split():
                        raise ValueError("invalid VCF header")
                    if opaque_index and resolver and resolver.assembly is not None and (
                            len(lengths) < 2 or not all(lengths.values())):
                        raise ValueError("VCF index needs matching contig lengths for the selected assembly")
                    if opaque_index and resolver and resolver.assembly is None:
                        # A known contig length cannot disambiguate an unknown
                        # build declaration. Keep the explicit identifiers only.
                        assembly = None
                    if resolver and hasattr(resolver, "select_assembly"):
                        resolver.select_assembly(assembly)
                    header = True
                    continue
                if header and resolver and len(columns) < 8:
                    yield number, assembly, resolver.resolve(columns, [])
                    continue
                if not header or len(columns) < 8:
                    raise ValueError("expected an annotated VCF with eight required columns")
                info = columns[7]
                annotated = "VCV=" in info or "VRS_ID=" in info or "VariationID=" in info
                identifier = columns[2]
                consequence = "CSQ=" in info or "ANN=" in info
                primary = clinvar and len(identifier) <= 12 and identifier.isascii() and identifier.isdecimal()
                if primary and resolver is None and vcv_ids is not None and not annotated and not consequence:
                    # ClinVar's single numeric ID is the only reference on this line.
                    # Keep line numbers and the full decoded-input digest even for misses.
                    key = identifier.lstrip("0").zfill(9)
                    yield number, assembly, ["VCV" + key] if key in vcv_ids else None
                    continue
                refs = identifier.split(";")
                if clinvar:
                    refs = [f"VCV{int(k):09d}" if re.fullmatch("[0-9]{1,12}", k) else k for k in refs]
                for part in info.split(";") if annotated else ():
                    key, _, data = part.partition("=")
                    if key in ("VCV", "VRS_ID"):
                        prefix = "VCV" if key == "VCV" else "ga4gh:VA."
                        refs.extend(k for k in data.split(",") if k.startswith(prefix) and MENTION.fullmatch(k))
                    if key == "VariationID":
                        refs.extend(f"VCV{int(k):09d}" for k in data.split(",") if re.fullmatch("[0-9]{1,12}", k))
                line = " ".join(refs)
            found = {"".join(k.split()) for k in MENTION.findall(line)}
            if not vcf and (public_delta or bib):
                found.update(_TRANSCRIPT.findall(line))
                found.update(_citations(line, bib=bib))
            refs = sorted(found)
            if vcf and resolver:
                refs = resolver.resolve(columns[:8], refs)
            if vcf and (consequence or ((not primary or resolver is not None)
                                        and any(tag + "=" in info for tag in _CLINICAL_INFO))):
                # Keep coordinate verification independent. A transcript
                # annotation must never suppress an allele-level coverage gap.
                by_alt = annotations.parse(columns, assembly)
                if by_alt:
                    if resolver and refs is None:
                        annotations.counts["coordinate_misses"] += 1
                    elif resolver and not refs:
                        annotations.counts["coordinate_gaps"] += 1
                        if getattr(resolver, "row_gap", False):
                            resolver.stats["partial_records"] += 1
                    elif not resolver and len(by_alt) < columns[4].count(",") + 1:
                        annotations.counts["partial_records"] += 1
                    refs = sorted(set(refs or ()).union(*by_alt.values()))
            if vcf or refs:
                yield number, assembly, refs
    if vcf and not header:
        raise ValueError("missing VCF header")


_CLINVAR_COLUMNS = {
    "germline_label": {"classification"},
    "germline_review": {"review_status", "review_stars"},
    "somatic_impact": {"somatic_clinical_impact", "somatic_clinical_impact_review_status"},
    "oncogenicity": {"oncogenicity_classification", "oncogenicity_classification_review_status"},
    "submission_counts": {"germline_submitters", "vcv_submitters"},
    "allele_data": {"allele_id", "canonical_spdi", "hgvs", "coordinates", "requires_full_fasta"},
}
_EXCLUSIVE = {"version_only", "current_only", "baseline_only"}


def clinvar_summary(findings):
    """Deduplicate repeated mentions. Keep separate observations of the same VCV."""
    changes = {}
    for finding in findings:
        if "clinvar_changes" not in finding:
            continue
        groups = finding["clinvar_changes"]
        ident = finding["advisory_id"]
        if (not isinstance(groups, list) or not groups or not isinstance(ident, str)
                or any(not isinstance(g, str) for g in groups)
                or len(set(groups)) != len(groups) or (set(groups) & _EXCLUSIVE and len(groups) > 1)
                or set(groups) - _CLINVAR_COLUMNS.keys() - _EXCLUSIVE - {"other_fields"}
                or changes.setdefault(ident, groups) != groups):
            raise ValueError("invalid ClinVar difference groups")
    return dict(Counter(g for groups in changes.values() for g in groups))


def _clinvar_changes(lead, row):
    """Describe only differing public columns. A new VCV version need not change a classification."""
    if row["field"] != "clinvar.vcv":
        return
    old, new = row["before"], row["after"]
    if old is None or new is None:
        groups = ["current_only" if old is None else "baseline_only"]
    else:
        changed = {key for key in old.keys() | new.keys() if key not in old or key not in new or old[key] != new[key]}
        groups = []
        if changed and changed <= {"version", "vcv"}:
            groups.append("version_only")
        else:
            for name, columns in _CLINVAR_COLUMNS.items():
                if changed & columns:
                    groups.append(name)
                changed -= columns
            if changed - {"version", "vcv"}:
                groups.append("other_fields")
    if groups:
        lead["clinvar_changes"] = groups


def _details(finding, change):
    finding.update(
        keys=change["keys"],
        before=change["before"],
        after=change["after"],
        severity=change["severity"],
        versions=[change["versions"][k]["release"] for k in ("from", "to")],
    )


def _pointer(item):
    field = item["evidence"]
    if field in ROW_COLUMNS or field in GUARDS:
        ref = item["baseline_ref"]
        if "source_sha256" in ref:
            return None
        base = ref.get("pointer")
        return base + "/" + ROW_COLUMNS[field] if base and field in ROW_COLUMNS else base
    if field.startswith("gnomad."):
        group = item["stratum"]
        path = "/population_frequency/" + ("combined" if group == "joint" else group)
        return path + "/af" if field == "gnomad.af" else path
    return {"gene.symbol": "/gene/symbol", "mane.select": "/gene/mane"}.get(field)


def _overlap(a, b):
    if a is None or a == "":
        return True
    return bool(isinstance(a, str) and b and (a == b or a.startswith(b + "/") or b.startswith(a + "/")))


def _material(record, change):
    rule = change["rule"]
    if rule == "gnomad.af.value":
        rules = drift_compare._frequency_rules(record)
        if rules is None:
            return True
        for group in rules.values():
            for condition in group.values():
                before, after = (drift_compare._meets(change[k], condition) for k in ("before", "after"))
                if None not in (before, after) and before != after:
                    rule = "gnomad.af.threshold"
    override = record.side.spec.get("drift_rules", {}).get(rule)
    return override["material_when"] == "always" if override else RULES[rule][2]


def _after_revision(candidates, ref):
    """Only skip an observed transition *into* a uniquely located revision.

    The alias index is chronological. A later withdrawal or a field change
    within the same revision still needs review. Never sort by version number.
    """
    start = None
    previous = None
    for i, (row, _) in enumerate(candidates):
        if previous and (previous["observed"] >= row["observed"] or previous["after"] != row["before"]):
            return candidates
        old, new = (row["versions"][side]["release"] for side in ("from", "to"))
        if i == 0 and old == ref:
            return candidates
        if new == ref and old != ref:
            if start is not None:
                return candidates
            start = i + 1
        previous = row
    return candidates[start:]


def _notice(notices, key, row, token):
    """Count each current original-paper notice once, even across aliases and records."""
    if row["field"] == "literature.event" and row["after"]:
        event = row["after"]
        if key in ("PMID:" + (event["original_pmid"] or ""), "doi:" + (event["original_doi"] or "").lower()):
            notices[token] = EVENTS.get(event["nature"].casefold(), "Other")


def _public_items(record, resolver, selected):
    """An identifier can select a review even when its local measurement is missing."""
    # A local data miss must not erase an identifier chosen by the study.
    # Require the selection and the evidence index to agree. A lead cannot
    # supply the missing local measurement or make the rule evaluable.
    if record.kind == "paper" and record.key in selected["papers"] and not record.data.get("papers"):
        if record.path == f"paper/{record.key}/record.json" and re.fullmatch("[1-9][0-9]{0,8}", record.key):
            yield {"evidence": "literature.retraction", "paper": record.key, "axis": "retraction",
                   "aliases": {"PMID:" + record.key}, "from": None, "baseline_ref": {}}
        return
    if record.kind == "variant" and record.key in selected["variants"] and record.clinical is None:
        aliases = resolver.frozen(record)
        if aliases is not None:
            yield {"evidence": "clinvar.vcv", "aliases": aliases, "axis": None, "from": None, "baseline_ref": {}}
    if record.data.get("status") == "local_miss":
        return
    if record.kind in ("paper", "literature"):
        from .local.literature import paper_key
        for i, row in enumerate(record.data.get("papers") or ()):
            pmid = paper_key(str(row["pmid"])) if row.get("pmid") else None
            aliases = set()
            if pmid and pmid.isascii() and pmid.isdecimal():
                aliases.add("PMID:" + pmid)
            if row.get("doi"):
                aliases.add("doi:" + paper_key(row["doi"]))
            yield {"evidence": "literature.retraction", "paper": pmid, "aliases": aliases,
                   "axis": "retraction", "from": row["is_retracted"] if type(row.get("is_retracted")) is bool else None,
                   "baseline_ref": {"pointer": f"/papers/{i}"}}
        return
    yield from advisory.observations(record)
    if record.kind == "variant":
        # VEP records can contain the only frozen copy of a watched transcript.
        # Match exact transcript IDs, never every transcript of a shared gene.
        for i, result in enumerate(record.data.get("results") or ()):
            for j, row in enumerate(result.get("transcripts") or ()):
                aliases = {v.partition(".")[0] for v in (row.get("transcript_id"), row.get("mane_select"))
                           if isinstance(v, str) and _TRANSCRIPT.fullmatch(v)}
                if aliases:
                    tx = row.get("transcript_id")
                    yield {"evidence": "vep.transcript_version", "aliases": aliases, "axis": "version",
                           "transcript": tx.partition(".")[0] if isinstance(tx, str) else None,
                           "from": tx, "baseline_ref": {"pointer": f"/results/{i}/transcripts/{j}"}}


class Index:
    """One lookup per stable key. Never infer release ordering from a label or a number in it."""

    def __init__(self, feed, *, observations=None):
        self.feed = feed
        self.observations = observations
        if observations is not None:
            self.sources = {"clinvar", "mane", "hgnc", "literature"}
            return
        self.rows = {}
        self.sources = set()
        for row in feed["coverage"]:
            self._add(row, None)
        for notice in feed["advisories"]:
            self._add(notice["database_specific"], notice["id"])

    def _add(self, row, ident):
        self.sources.add(advisory.source(row["field"]))
        for key in row["keys"]:
            self.rows[key, row["field"], execution.digest(row["scope"])] = row, ident

    def match(self, record, item):
        target = advisory.target(item, record)
        if not target:
            return "uncovered", None, None
        scope = execution.digest(target["scope"])
        rows = [
            self.rows[k, target["field"], scope] for k in target["keys"] if (k, target["field"], scope) in self.rows
        ]
        if not rows:
            return "uncovered", None, None
        row, ident = rows[0]
        # Contradictory aliases must never inherit an effect from just one matching ID.
        if any(other != rows[0] for other in rows) or any(
            a[:4] == b[:4] and a != b for a in target["keys"] for b in row["keys"]
        ):
            return "ambiguous_identity", None, None
        val = advisory.value(target["field"], item["from"])
        if ident is None:
            if row["value_sha256"] is None:
                return "coverage_gap", row, None
            if item["status"] == "NOT_COMPARABLE" or row["value_sha256"] != execution.digest(val):
                return "uncovered", None, None
            return "unchanged", None, None
        if item["status"] == "NOT_COMPARABLE":
            return "unknown_local_value", row, ident
        version = advisory.version(item, record)
        token = advisory.version_token(version) if version else None
        old, new = (advisory.version_token(row["versions"][side]) for side in ("from", "to"))
        if token == new and val == row["after"]:
            return "current", None, None
        if token == old and val == row["before"]:
            return "matched", row, ident
        if (
            token
            and old.startswith("VCV")
            and old.partition(".")[0] == new.partition(".")[0] == token.partition(".")[0]
        ):
            first, last, local = (int(t.partition(".")[2]) for t in (old, new, token))
            if first < local < last and val == row["before"]:
                return "in_range", row, ident
        if token in (old, new):
            return "value_mismatch", row, ident
        return "release_unverified", row, ident

    def _public_rows(self, record, item, notices):
        """Do not equate a VCV change with a known change to any local field."""
        field = item["evidence"]
        target = advisory.target(item, record)
        aliases = set(target["keys"]) if target else set()
        if "aliases" in item:
            aliases = item["aliases"]
            public = {"literature.retraction": "literature.event", "vep.transcript_version": "mane.transcript",
                      "clinvar.vcv": "clinvar.vcv"}[field]
        elif field.startswith("clinvar."):
            public = "clinvar.vcv"
        elif field == "mane.select":
            public = "mane.transcript"
            for pair in item["from"] or ():
                aliases.update(v.partition(".")[0] for v in pair if isinstance(v, str))
        else:
            public = "gene.record"
        rows = {}
        for alias in sorted(aliases):
            for row, token in self.observations.get(alias):
                if row["field"] == public:
                    rows[token] = row
                    _notice(notices, alias, row, token)
        return rows

    def _public_findings(self, record, item, key, linked, config, labels, selected, counts, notices):
        field = item["evidence"]
        if field in GUARDS:
            return
        rows = self._public_rows(record, item, notices)
        if not rows:
            counts["uncovered"] += 1
        pointer = item["baseline_ref"].get("pointer") or _pointer(item)
        for ident, row in rows.items():
            # A single record can emit multiple dependent fields for one VCV.
            # Keep one lead but retain every field for workflow selection.
            token = (ident, pointer, item.get("variation_id"))
            if token not in selected:
                lead = {"advisory_id": ident, "field": field, "fields": [], "record": record.path,
                        "pointer": pointer, "stratum": item.get("stratum"), "state": "review",
                        "reason": "identifier_only", "material": True, "observed": row["observed"],
                        "claims": {}, "outputs": set(), "steps": []}
                _clinvar_changes(lead, row)
                if labels:
                    _details(lead, row)
                selected[token] = lead
            lead = selected[token]
            if field == "clinvar.vcv":
                lead["reason"] = "coordinate_lead"
                vid = int(row["keys"][0].removeprefix("VCV"))
                names = linked.get((record.path, "clinvar.variation_id", vid), ())
                lead["claims"].update(dict.fromkeys(names, "REVIEW"))
            if field not in lead["fields"]:
                lead["fields"].append(field)
            lead["claims"].update(dict.fromkeys(linked.get(key, ()), "REVIEW"))
            for guard in GUARDS if "variation_id" in item else ():
                lead["claims"].update(dict.fromkeys(linked.get((record.path, guard, key[2]), ()), "REVIEW"))
            for claim in config.get("claims", []):
                if _effect(claim, None, item, record):
                    lead["claims"][claim["id"]] = "REVIEW"

    def scan(self, snapshot, graph=None, reads=None, *, bindings=None, labels=False, rules=None):
        snapshot.verify()
        selectors = workflow.Selectors(snapshot, reads)
        side = Side(snapshot)
        config = settings(side.spec)
        # A public notice can select a local rule for review. Only a verified
        # second snapshot can supply evidence for evaluating that rule.
        linked, missing = defaultdict(set), set()
        if rules is not None:
            from .claim_fields import FREQUENCY_FIELDS
            for name, terms in claims.predicates(claims.read_rules(json_bytes(rules))).items():
                for term in terms:
                    path = snapshot.evidence_path(term["record"]) or term["record"]
                    ident = term.get("variation_id", term.get("stratum", term.get("pmid", term.get("transcript"))))
                    field = term["field"]
                    missing.add((path, field, ident))
                    if self.observations is not None and field in TRANSCRIPT_COLUMNS:
                        linked[path, "vep.transcript_version", ident].add(name)
                    guards = GUARDS if "variation_id" in term else ()
                    if field in FREQUENCY_FIELDS:
                        # Counts and FAF95 are carried by the stratum context.
                        # Their evaluator also requires comparable AF evidence.
                        field, guards = "gnomad.af.context", (claims.AF,)
                    elif field == claims.AF:
                        guards = ("gnomad.af.context",)
                    for target in (field, *guards):
                        linked[path, target, ident].add(name)
        counts, findings, notices = Counter(), [], {}
        resolver = None
        if self.observations is not None:
            from .watch_vcf import DeltaAlleles
            resolver = DeltaAlleles(side.assembly, self.observations)
            selections = {k: set(side.spec.get(k, ())) for k in ("papers", "variants")}
        for record in side.records:
            selected = {}
            considered = False
            items = _public_items(record, resolver, selections) if resolver else advisory.observations(record)
            incomplete = False
            for item in items:
                if "aliases" not in item and advisory.source(item["evidence"]) not in self.sources:
                    continue
                ident = item.get("variation_id", item.get("stratum", item.get("paper", item.get("transcript"))))
                key = record.path, item["evidence"], ident
                if "aliases" not in item or item["from"] is not None:
                    considered = True
                    missing.discard(key)
                else:
                    incomplete = True
                if missing and item["evidence"] == "vep.transcript_version":
                    from .discovery import at
                    row = at(record.data, item["baseline_ref"]["pointer"])
                    for field, column in TRANSCRIPT_COLUMNS.items():
                        if row.get(column) is not None:
                            missing.discard((record.path, field, ident))
                if missing and item["evidence"] == "gnomad.af.context" and isinstance(item["from"], dict):
                    # A present context does not establish that a particular
                    # measurement is available. Count unresolved terms individually.
                    context, stratum = item["from"], item["stratum"]
                    for field in ("ac", "an"):
                        if type(context.get(field)) is int:
                            missing.discard((record.path, "gnomad." + field, stratum))
                    pop = context.get(stratum) or {}
                    faf = pop.get("faf95")
                    if (pop.get("filters") == [] and isinstance(faf, dict)
                            and claims.VALID[claims.AF](faf.get("popmax")) and faf.get("popmax_population")):
                        missing.discard((record.path, "gnomad.faf95_popmax", stratum))
                if self.observations is not None:
                    self._public_findings(record, item, key, linked, config, labels, selected, counts, notices)
                    continue
                reason, change, ident = self.match(record, item)
                if reason == "uncovered" and item["evidence"] in GUARDS:
                    continue
                counts[reason] += 1
                if reason in ("unchanged", "uncovered", "current"):
                    continue
                matched = reason in ("matched", "in_range")
                guard = item["evidence"] in GUARDS
                pointer = item["baseline_ref"].get("pointer") if guard else _pointer(item)
                finding = {
                    "advisory_id": ident,
                    "field": item["evidence"],
                    "record": record.path,
                    "pointer": pointer,
                    "stratum": item.get("stratum"),
                    "state": "match" if matched else "review",
                    "reason": reason,
                    "material": not matched or _material(record, change),
                    "claims": {k: "REVIEW" for k in linked.get(key, ())},
                    "outputs": set(),
                    "steps": [],
                }
                if labels and ident:
                    local = advisory.version(item, record)
                    finding["local_release"] = local["release"] if local else None
                    _details(finding, change)
                for claim in config.get("claims", []):
                    effect = _effect(claim, change if matched else None, item, record)
                    if effect:
                        finding["claims"][claim["id"]] = effect
                findings.append(finding)
            findings.extend(selected.values())
            if incomplete or not considered:
                counts["unassessed_records"] += 1
        unresolved = _link(findings, selectors, graph, bindings) + len(missing)
        dependencies = [graph, bindings, rules] if rules is not None else [graph, bindings]
        return self._report(
            snapshot.id,
            "snapshot",
            labels,
            counts,
            findings,
            unresolved,
            execution.digest(dependencies) if graph or rules is not None else None,
            execution.digest(selectors.readset) if reads else None,
            normalization=resolver.stats if resolver and resolver.stats["records"] else None,
            notices=notices,
        )

    def mentions(self, path, *, vcf=False, labels=False, resolver=None, bindings=None):
        """A manuscript mention is a review lead. It cannot prove a claim's dependence or polarity."""
        index = self.observations
        if index is None:
            index = defaultdict(list)
            for (key, _, _), (change, ident) in self.rows.items():
                index[key].append((change, ident))
        checksum, counts, findings = hashlib.sha256(), Counter(), []
        public = self.observations is not None
        vcv_ids = index.vcv_ids() if public and vcf and resolver is None and bindings is None else None
        annotation_counts = Counter()
        notices = {}
        for number, assembly, refs in _references(path, vcf, checksum, resolver, annotation_counts=annotation_counts,
                                                  public_delta=public or bindings is not None, vcv_ids=vcv_ids):
            if refs is None:  # verified miss in the placement index or the signed delta
                counts["uncovered"] += 1
                continue
            seen = {}
            if not refs or getattr(resolver, "row_gap", False):
                counts["unassessed_records"] += 1
            for ref in refs:
                linked = bindings.on_reference(number, ref) if bindings else ()
                key = ref.partition(".")[0] if ref.startswith(("ENSG", "VCV", "NM_", "NR_", "ENST")) else ref
                candidates = [
                    (c, i) for c, i in index.get(key, ()) if not assembly or c["scope"].get("assembly", assembly) == assembly
                ]
                if not candidates:
                    counts["uncovered"] += 1
                    continue
                if public and ref.startswith("VCV") and "." in ref:
                    candidates = _after_revision(candidates, ref)
                    if not candidates:
                        counts["current"] += 1
                        continue
                for row, ident in candidates:
                    token = ident or execution.digest(row)
                    if public:
                        _notice(notices, key, row, token)
                    # One line can mention both an old and an already-current
                    # revision. Only the former belongs to this review lead.
                    if not public and ident and ref.startswith("VCV") and ref == row["versions"]["to"]["release"]:
                        counts["current"] += 1
                        continue
                    if token in seen:
                        if seen[token]:
                            _link_labels(seen[token], linked)
                        continue
                    seen[token] = None
                    if ident is None and row["value_sha256"] is not None:
                        counts["unchanged"] += 1
                        continue
                    finding = {
                        "advisory_id": ident,
                        "state": "review",
                        "reason": "identifier_only" if ident else "coverage_gap",
                        "record": f"line-{number}",
                        "pointer": None,
                        "field": row["field"],
                        "stratum": row["scope"].get("stratum"),
                        "claims": {},
                        "steps": [],
                        "outputs": set(),
                    }
                    if public:
                        finding["observed"] = row["observed"]
                        _clinvar_changes(finding, row)
                        if ref.startswith("@site/"):
                            finding["reason"] = "coordinate_lead"
                    if ident and labels:
                        _details(finding, row)
                    _link_labels(finding, linked)
                    seen[token] = finding
                    findings.append(finding)
        if bindings:
            bindings.finish(checksum.hexdigest())
        if annotation_counts and not hasattr(resolver, "row_gap"):
            counts["unassessed_records"] += annotation_counts["coordinate_gaps"] + annotation_counts["partial_records"]
            counts["uncovered"] += annotation_counts["coordinate_misses"]
        if not findings and not counts:
            counts["unassessed_records"] += 1
        return self._report(checksum.hexdigest(), "vcf" if vcf else "manuscript", labels, counts, findings,
                            dependencies=bindings.digest if bindings else None,
                            normalization=resolver.stats if resolver else None, annotation_counts=annotation_counts,
                            notices=notices)

    def _report(self, baseline, kind, labels, counts, findings, unresolved=0, dependencies=None, readset=None,
                normalization=None, annotation_counts=None, notices=None):
        for finding in findings:
            _render(finding, labels)
        matches = counts["matched"] + counts["in_range"]
        result = {
            "format": "biomount.advisory-audit.v1",
            "feed_id": self.feed["feed_id"],
            "baseline": baseline,
            "input_kind": kind,
            "local_labels": labels,
            "dependencies_sha256": dependencies,
            "readset_sha256": readset,
            "software_sha256": execution.watch_kernel().software_sha256,
            "summary": {
                "matches": matches,
                "review": len(findings) - matches,
                "unassessed_records": counts["unassessed_records"],
                "unchanged": counts["unchanged"],
                "already_current": counts["current"],
                "uncovered": counts["uncovered"],
                "unresolved_dependencies": unresolved,
                "advisories": len({f["advisory_id"] for f in findings if f["advisory_id"]}),
                **{k: len({x for f in findings for x in f[k]}) for k in ("claims", "steps", "outputs")},
            },
            "findings": findings,
        }
        if self.observations is not None:
            result["observatory"] = self.observations.info
            changes = clinvar_summary(findings)
            if changes:
                result["clinvar_changes"] = changes
        if normalization is not None:
            result["normalization"] = normalization
        if annotation_counts:
            result["vcf_annotations"] = dict(annotation_counts)
        if notices:
            result["literature_notices"] = dict(Counter(notices.values()))
        return {**result, "audit_id": execution.digest(result)}

    def subscription(self, name, *, labels=False):
        root = impact._tracker(name)
        reg, baseline = impact.registered_baseline(root)
        return self.scan(
            baseline,
            reg["graph"],
            root / "reads.json" if reg["readset_sha256"] else None,
            bindings=reg["bindings"],
            rules=reg.get("claim_rules"),
            labels=labels,
        )


def _effect(claim, change, item, record):
    field = item["evidence"]
    paths = {record.path}
    if field.startswith("clinvar."):
        paths.add(record.path.rpartition("/")[0] + "/clinvar.json")
    if not paths.intersection(claim["evidence"]):
        return None
    if field in GUARDS:
        return "REVIEW" if claim["axis"] in ("pathogenicity", "stars", "membership", "date", "submitters") else None
    axis = change["axis"] if change else item["axis"]
    if claim["axis"] != axis:
        return None
    if not change:
        return "REVIEW"
    if change["severity"] in ("RETRACTED", "CONFLICT"):
        return change["severity"]
    if change["direction"] in ("up", "down"):
        return "STRENGTHENED" if claim["supports"] == change["direction"] else "WEAKENED"
    return "REVIEW"


def _depends(dep, pointer, f):
    field = dep["field"]
    guard = f["field"] in GUARDS and field.startswith("clinvar.")
    context = f["field"] == "gnomad.af.context" and field == "gnomad.af" and not dep.get("value_only")
    if not (field == f["field"] or field in f.get("fields", ()) or guard or context):
        return False
    if dep.get("stratum") and dep["stratum"] != f["stratum"]:
        return False
    return _overlap(pointer, f["pointer"]) and (f["material"] or not dep.get("material_only"))


def _link(findings, selectors, graph, bindings):
    table = workflow._table(graph) if graph is not None else {}
    scoped = {d["claim"] for deps, _ in table.values() for d in deps if isinstance(d, dict) and "claim" in d}
    records = defaultdict(list)
    for n, finding in enumerate(findings):
        records[finding["record"]].append(n)
    for claim, ids in selectors.readset.get("citations", {}).items():
        if claim in scoped:
            continue
        for key in ids:
            selection = selectors.readset["reads"][key]["selection"]
            if "selector" in selection:
                continue
            path = selectors.baseline.evidence_path(selection["path"])
            for n in records[path]:
                f = findings[n]
                if _overlap(selection["pointer"], f["pointer"]):
                    f["claims"].setdefault(claim, "REVIEW")
    if graph is None:
        return 0
    if bindings is None:
        bindings = {s["id"]: s for s in graph["steps"]}
    affected, unresolved = {}, 0
    for name in workflow.step_order(table):
        deps, after = table[name]
        linked = {i for parent in after for i in affected[parent]}
        for dep in deps:
            selections = selectors.selectors(dep)
            if not selections:
                unresolved += 1
            for ref, pointer in selections:
                path = selectors.baseline.evidence_path(ref)
                if path is None:
                    unresolved += 1
                for n in records[path]:
                    if _depends(dep, pointer, findings[n]):
                        linked.add(n)
                        if "claim" in dep:
                            findings[n]["claims"].setdefault(dep["claim"], "REVIEW")
        affected[name] = linked
        for n in linked:
            f = findings[n]
            f["steps"].append(name)
            f["outputs"].update(bindings[name].get("outputs", ()))
            inputs = {d["claim"] for d in deps if "claim" in d}
            for claim in set(bindings[name].get("claims", ())) - inputs:
                f["claims"].setdefault(claim, "REVIEW")
    return unresolved


def _link_labels(finding, linked):
    for claim, output in linked:
        finding["claims"][claim] = "REVIEW"
        finding["outputs"].add(output)


def _render(finding, labels):
    def label(raw):
        return impact_report._label(raw, not labels)

    finding["record"] = label(finding["record"])
    if not labels:
        finding.pop("pointer")
    finding["claims"] = {label(k): v for k, v in sorted(finding["claims"].items())}
    finding["steps"] = [label(s) for s in finding["steps"]]
    finding["outputs"] = sorted(label(p) for p in finding["outputs"])
