"""Read private editions once. Resolve exact keys and preserve the original row address."""

import csv
import gzip
import io
import math
import re
import zlib
from collections import defaultdict
from decimal import Decimal, InvalidOperation

from . import advisory_audit, execution, predicate_core, report_scope, vcf_projection
from .evidence_session import MAX_OBJECT
from .observatory_sources import _stars
from .snapshots import digest

ASSEMBLIES = ("GRCh37", "GRCh38")
_ALIASES = {
    "#AlleleID": "AlleleID",
    "ALLELEID": "AlleleID",
    "allele_id": "AlleleID",
    "variation_id": "VariationID",
    "clnsig_raw": "ClinicalSignificance",
    "CLNSIG": "ClinicalSignificance",
    "INFO.CLNSIG": "ClinicalSignificance",
    "CLNREVSTAT": "ReviewStatus",
    "review_status": "ReviewStatus",
    "NumberSubmitters": "submitters",
    "INFO.AF": "AF",
    "log2fc": "log2FoldChange",
    "log2FC": "log2FoldChange",
    "p_value": "pvalue",
    "assembly": "Assembly",
    "chrom": "Chromosome",
    "pos_vcf": "PositionVCF",
    "ref_vcf": "ReferenceAlleleVCF",
    "alt_vcf": "AlternateAlleleVCF",
    "gene_symbol": "GeneSymbol",
    "rsid": "rsID",
    "Allele ID": "AlleleID",
    "Variation ID": "VariationID",
    "Clinical significance": "ClinicalSignificance",
    "clinical_significance": "ClinicalSignificance",
    "Review status": "ReviewStatus",
    "review_stars": "stars",
    "Gene": "gene",
    "Symbol": "symbol",
    "SYMBOL": "symbol",
    "ID": "id",
}
_LOCUS = ("Chromosome", "PositionVCF", "ReferenceAlleleVCF", "AlternateAlleleVCF")
_STABLE = ("AlleleID", "VariationID", "HGNC_ID", "Assembly", *_LOCUS, "gene_id", "contrast", "species")
KEYS = ("AlleleID", "VariationID", "VCV", "rsID", "gene_id", "gene", "id", "variant")
_VCF_INFO = {
    "AF": "AF",
    "AN": "AN",
    "ALLELEID": "AlleleID",
    "CLNSIG": "ClinicalSignificance",
    "CLNREVSTAT": "ReviewStatus",
    "RS": "rsID",
    "VCV": "VCV",
    "VariationID": "VariationID",
}
_EMPTY = ("", ".", "NA", "N/A", "nan", "null")
MAX_ROWS = 1_000_000


def unpack(raw):
    if raw.startswith(b"\x1f\x8b"):
        try:
            with gzip.GzipFile(fileobj=io.BytesIO(raw)) as stream:
                raw = stream.read(MAX_OBJECT + 1)
        except (EOFError, zlib.error, OSError) as exc:
            raise ValueError("invalid compressed evidence") from exc
    if not raw or len(raw) > MAX_OBJECT or b"\0" in raw:
        raise ValueError("expected nonempty UTF-8 evidence up to 64 MiB after decompression")
    return raw


_CONTEXT_HEADERS = {
    key.title(): key
    for key in ("contrast", "species", "tissue", "condition", "population", "cohort", "unit", "assay", "timepoint")
}
_CONTEXT_HEADERS.update(
    {
        "P": "pvalue",
        "p": "pvalue",
        "P.Value": "pvalue",
        "p-value": "pvalue",
        "adj.P.Val": "padj",
        "log2Foldchange": "log2FoldChange",
        "log2_fold_change": "log2FoldChange",
    }
)
_MODERN = {**_ALIASES, **_CONTEXT_HEADERS}


def _table(stream, delimiter, *, legacy=False, scoped=False):
    reader = csv.reader(stream, delimiter=delimiter, strict=True)
    header = next(reader, [])
    aliases = _ALIASES if legacy else _MODERN
    names = [aliases.get(k, k) for k in header]
    if scoped:
        names = [report_scope.header(k) for k in names]
    if (
        not header
        or len(names) > 1024
        or len(set(names)) != len(names)
        or any(not k or len(k) > 256 or not k.isprintable() or k != k.strip() for k in names)
    ):
        raise ValueError("missing, invalid or ambiguous evidence header")
    yield dict(zip(names, header))
    for fields in reader:
        if len(fields) != len(names) or reader.line_num > MAX_ROWS + 1:
            raise ValueError("malformed evidence record or too many rows")
        row = dict(zip(names, fields))
        yield reader.line_num, row, execution.digest(dict(zip(header, fields)))


def _vcf(stream, assembly):
    declarations, lengths, ref, opaque, clinvar = {}, {}, assembly, False, False
    header = False
    for n, line in enumerate(stream, 1):
        line = line.rstrip("\r\n")
        if not header and line.startswith("##"):
            vcf_projection._declare(line, declarations)
            if advisory_audit._DECLARATION.match(line):
                ref, unknown = advisory_audit._vcf_build(line, ref, assembly is not None, lengths)
                opaque |= unknown
            if line.lower() == "##source=clinvar":
                clinvar = True
            continue
        fields = line.split("\t")
        if not header:
            if fields != ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]:
                raise ValueError("review accepts site-only VCF. Remove FORMAT and sample columns first")
            if not ref or opaque and (not assembly or len(lengths) < 2 or not all(lengths.values())):
                raise ValueError("VCF requires one matching GRCh37/GRCh38 assembly (see --assembly)")
            header = True
            names = {column: "INFO." + k for k, column in _VCF_INFO.items() if k in declarations}
            names.update({"id": "ID", "rsID": "ID or INFO.RS", "QUAL": "QUAL", "FILTER": "FILTER"})
            yield names
            continue
        if len(fields) != 8 or n > MAX_ROWS + 10000 or line.startswith("#"):
            raise ValueError("malformed or oversized sites VCF")
        chrom, pos, identifier, base, alt, qual, filt, raw = fields
        if not re.fullmatch("[1-9][0-9]{0,8}", pos) or not re.fullmatch("[ACGT]{1,200}", base):
            raise ValueError("expected literal VCF alleles and positive positions")
        alternatives = alt.split(",")
        if (
            len(set(alternatives)) != len(alternatives)
            or base in alternatives
            or any(not re.fullmatch("[ACGT]{1,200}", a) for a in alternatives)
        ):
            raise ValueError("expected distinct literal VCF alleles")
        info = vcf_projection._info(raw, declarations)
        if (_VCF_INFO.keys() & info.keys()) - declarations.keys():
            raise ValueError("declare VCF INFO fields before using them")
        for i, allele in enumerate(alternatives):
            row = {
                "id": identifier,
                "Assembly": ref,
                "Chromosome": chrom.removeprefix("chr"),
                "PositionVCF": pos,
                "ReferenceAlleleVCF": base,
                "AlternateAlleleVCF": allele,
                "QUAL": qual,
                "FILTER": filt,
            }
            if identifier.startswith("rs"):
                row["rsID"] = identifier
            if clinvar and re.fullmatch("[1-9][0-9]{0,11}", identifier):
                row["VariationID"] = identifier
            for k in _VCF_INFO.keys() & info.keys():
                if (
                    len(alternatives) > 1
                    and k in ("ALLELEID", "CLNSIG", "CLNREVSTAT", "RS", "VCV", "VariationID")
                    and (declarations[k][0] not in ("A", "R"))
                ):
                    raise ValueError("ambiguous multiallelic VCF annotation")
                value = vcf_projection._value(k, info, declarations, alternatives, i)
                if k == "RS" and value.isdecimal():
                    value = "rs" + value
                if _VCF_INFO[k] in row and row[_VCF_INFO[k]] != value:
                    raise ValueError("VCF ID and INFO disagree")
                row[_VCF_INFO[k]] = value
            yield n, row, digest(line.encode())
    if not header:
        raise ValueError("missing site-only VCF header")


_SCOPE = ("population", "tissue", "condition", "unit", "timepoint", "cohort", "cell_type", "assay")


def _identity(row, *, legacy=False, scoped=False):
    stable = _STABLE if legacy else (*_STABLE, *_SCOPE)
    if scoped:
        stable = (*stable, *report_scope.EXTRA)
    identity = {k: row[k] for k in stable if k in row and row[k] not in _EMPTY}
    if any(not v.isprintable() or len(v) > 256 or v != v.strip() for v in identity.values()):
        return {}, "invalid_identity"
    # A VCV accession identifies a variation, never an AlleleID. Enforce redundant assertions.
    ids = [row.get("VCV", "")]
    if row.get("id", "").startswith("VCV"):
        ids.append(row["id"])
    if len({v for v in ids if "." in v and v not in _EMPTY}) > 1:
        return identity, "identity_mismatch"
    if (
        re.fullmatch(r"rs[1-9][0-9]*", row.get("id", ""))
        and row.get("rsID") not in (None, *_EMPTY)
        and row["id"] != row["rsID"]
    ):
        return identity, "identity_mismatch"
    if (
        row.get("allele")
        and row["allele"].startswith(("GRCh37:", "GRCh38:"))
        and "Assembly" in identity
        and all(k in identity for k in _LOCUS)
        and row["allele"] != identity["Assembly"] + ":" + "-".join(identity[k] for k in _LOCUS)
    ):
        return identity, "identity_mismatch"
    for accession in ids:
        if accession in _EMPTY:
            continue
        if not re.fullmatch(r"VCV[0-9]{9,12}(?:\.[0-9]+)?", accession):
            return identity, "invalid_identity"
        number = accession[3:].partition(".")[0].lstrip("0")
        if not number or identity.setdefault("VariationID", number) != number:
            return identity, "identity_mismatch"
    return identity, report_scope.conflict(identity) if scoped else None


def _keys(row):
    for name in KEYS:
        if name in row:
            yield name, row[name]
    for name in ("GeneSymbol", "symbol", "gene_id"):
        if name in row:
            yield "gene", row[name]
    if "allele" in row:
        yield "variant", row["allele"]
    if re.fullmatch("[1-9][0-9]{0,11}", row.get("VariationID", "")):
        yield "VCV", "VCV" + row["VariationID"].zfill(9)
    if row.get("id", "").startswith("VCV"):
        yield "VCV", row["id"]
    for accession in (row.get("VCV", ""), row.get("id", "")):
        if re.fullmatch(r"VCV[0-9]{9,12}", accession):
            yield "VariationID", accession[3:].lstrip("0")
    if re.fullmatch(r"rs[1-9][0-9]*", row.get("id", "")):
        yield "rsID", row["id"]
    if row.get("Assembly") in ASSEMBLIES and all(k in row for k in _LOCUS):
        yield "variant", row["Assembly"] + ":" + "-".join(row[k] for k in _LOCUS)


def _precision_loss(raw, value, rule):
    """Fail closed if conversion to the session's number type could cross a comparison boundary."""
    if Decimal(str(value)) == Decimal(raw):
        return False
    targets = rule["value"] if rule["op"] == "between" else [rule["value"]]
    return any(math.nextafter(value, -math.inf) <= x <= math.nextafter(value, math.inf) for x in targets)


class Edition:
    """Index just the requested identities. A duplicate is never resolved by file order."""

    def __init__(
        self,
        descriptor,
        raw,
        assembly,
        wanted,
        *,
        legacy=False,
        scoped=False,
        mapping=None,
        custom=(),
        baseline_table=None,
    ):
        self.mapping = None
        self.custom = custom
        self.legacy = legacy
        self.scoped = scoped
        self.joint = report_scope.Index(wanted) if scoped else None
        self.meta = descriptor
        self.index = defaultdict(list)
        self.excluded = set()
        self.filtered = set()
        self.records, self.in_scope = 0, 0
        kind = descriptor["format"]
        if mapping is not None:
            from . import review_mapping, review_tables

            content, self.decoded_size = review_tables.content_size(kind, raw)
            self.mapping = review_mapping.Projection(kind, content, mapping, baseline_table=baseline_table)
        else:
            content = unpack(raw)
            self.decoded_size = len(content)
        self.decoded_sha256 = digest(content)
        with io.StringIO("" if self.mapping else content.decode("utf-8-sig"), newline="") as stream:
            rows = (
                self.mapping.records()
                if self.mapping
                else (
                    _vcf(stream, assembly)
                    if kind == "vcf"
                    else _table(stream, "," if kind == "csv" else "\t", legacy=legacy, scoped=scoped)
                )
            )
            try:
                self.fields = next(rows)
                if "ReviewStatus" in self.fields:
                    self.fields.setdefault("stars", self.fields["ReviewStatus"])
                for n, row, pin in rows:
                    self.records += 1
                    if self.records > MAX_ROWS:
                        raise ValueError("too many evidence records")
                    excluded = assembly and row.get("Assembly", assembly) != assembly
                    filtered = self.mapping and any(row.get(k) != value for k, value in self.mapping.where.items())
                    if not excluded and not filtered:
                        self.in_scope += 1
                    pairs = _keys(row)
                    if self.mapping and self.mapping.key["role"] == "id":
                        pairs = (("id", row["id"]),)
                    keys = {pair for pair in pairs if pair[1] not in _EMPTY and pair in wanted}
                    if not keys:
                        continue
                    if filtered:
                        self.filtered.update(keys)
                        continue
                    if excluded:
                        self.excluded.update(keys)
                        continue
                    record = (n, row, pin)
                    for key in keys:
                        if len(self.index[key]) < 2:
                            self.index[key].append(record)
                        if self.joint and wanted[key]:
                            units = self.mapping.units if self.mapping and "unit" not in row else ()
                            self.joint.add(key, record, _identity(row, scoped=True)[0], units)
            except csv.Error as exc:
                raise ValueError("invalid delimited evidence") from exc

    def unreadable_keys(self, key):
        if not self.mapping or not self.mapping.skipped_count:
            return False
        role = self.mapping.key["role"]
        return key[0] == role or role == "gene_id" and key[0] == "gene"

    def matches(self, key, scope):
        if scope:
            return self.joint.find(key, scope)
        return self.index.get(key, [])

    def inapplicable(self, identity, scope, column=None):
        # An explicit table-wide selection can narrow the source. An explicit manuscript
        # constraint has already been matched independently and cannot be overridden here.
        if self.mapping:
            for role in sorted(self.mapping.spec["scope"]):
                if role not in identity:
                    return "unverified_" + role
            selected = {**self.mapping.where, **self.mapping.context}
            scope = {**{k: report_scope.expected(k, v) for k, v in selected.items()}, **scope}
            if "reference" in scope and not {"contrast", "group", "condition"}.intersection(scope):
                return "unspecified_contrast"
        return report_scope.inapplicable(identity, scope, column)

    def inspection(self, key, scope):
        """Find one exact row for manual reading. No predicate or numeric conversion is implied."""
        if not self.mapping:
            return None
        rows = self.matches(key, scope)
        if len(rows) != 1:
            return None
        line, row, pin = rows[0]
        identity, issue = _identity(row, scoped=True)
        if issue or self.inapplicable(identity, scope):
            return None
        return self.mapping.inspection(row, self.meta["sha256"], line, pin)

    def read(self, rule, scope=None, *, direction=False):
        key = (rule["key"], rule["row"])
        column = rule["column"]
        result = {"source_sha256": self.meta["sha256"], "field": self.fields.get(column), "value": None, "issue": None}
        rows = self.matches(key, scope)
        if scope and not rows and key in self.index:
            candidates = self.index[key]
            result["issue"] = "scope_mismatch"
            if len(candidates) == 1:
                identity, problem = _identity(candidates[0][1], scoped=True)
                result["issue"] = problem or report_scope.mismatch(identity, scope) or "unverified_scope"
            return result
        if len(rows) != 1:
            result["issue"] = (
                "ambiguous_row"
                if rows
                else "assembly_mismatch"
                if key in self.excluded
                else "scope_mismatch"
                if key in self.filtered
                else "invalid_key_cells"
                if self.unreadable_keys(key)
                else "missing_row"
            )
            return result
        n, row, pin = rows[0]
        identity, issue = _identity(row, legacy=self.legacy, scoped=self.scoped)
        if self.scoped and not issue:
            problem = self.inapplicable(identity, scope or {}, column)
            if problem:
                result["issue"] = problem
                return result
        if self.mapping:
            identity["mapping_sha256"] = self.mapping.pin
            if "_section_sha256" in row:
                identity["section_sha256"] = row["_section_sha256"]
        result.update(line=n, row_sha256=pin, identity=identity, issue=issue)
        if issue:
            return result
        if column not in self.fields:
            result["issue"] = "missing_column"
            return result
        derived_stars = column == "stars" and "stars" not in row
        if self.mapping:
            self.mapping.read(result, row, rule, scope or {}, direction=direction)
            if result["issue"]:
                return result
            raw = result["raw"]
        else:
            raw = row.get("ReviewStatus" if derived_stars else column, ".")
        if len(raw) > 500 or not raw.isprintable() or raw != raw.strip():
            result["issue"] = "invalid_value"
            return result
        result["raw"] = raw
        if derived_stars:
            status = raw.replace("_", " ")
            if status not in _stars():
                result["issue"] = "unknown_review_status" if status not in _EMPTY else "missing_value"
                return result
            raw = str(_stars()[status])
        if column == "ClinicalSignificance":
            if "|" in raw:
                result["issue"] = "ambiguous_value"
                return result
            if self.fields[column].endswith("CLNSIG"):
                raw = raw.replace("_", " ")
        try:
            numeric = predicate_core.is_number(rule["value"]) or rule["op"] == "between"
            value = predicate_core._cell(raw, numeric, column)
            if value is None:
                result["issue"] = "missing_value"
            elif not self.legacy and numeric and _precision_loss(raw, value, rule):
                result["issue"] = "precision_loss"
            elif column in ("AN", "submitters", "donors", "stars") and not (
                numeric and value.is_integer() and value >= 0 and (column != "stars" or value <= 4)
            ):
                result["issue"] = "invalid_value"
            elif column == "stars" and _stars().get(row.get("ReviewStatus", "").replace("_", " "), value) != value:
                result["issue"] = "ambiguous_value"
            else:
                result["value"] = value
        except (ValueError, InvalidOperation):
            result["issue"] = "invalid_value"
        return result
