"""Site-only field projection for streaming VCF and explicitly indexed BGZF VCF."""

from contextlib import contextmanager
import gzip
import re

from .snapshots import digest


@contextmanager
def _lines(path, index, assembly, ids):
    if index:
        try:
            import pysam
        except ImportError as exc:
            raise ValueError("install the optional tabix extra to use a BGZF index") from exc
        sites = set()
        for allele in ids:
            found = re.fullmatch(re.escape(assembly) + r":([a-zA-Z0-9_.]+)-([1-9][0-9]*)-[ACGT]+-[ACGT]+", allele)
            if not found:
                raise ValueError("tabix needs explicit alleles in the requested assembly")
            sites.add((found[1], int(found[2])))
        with pysam.TabixFile(str(path), index=str(index)) as reader:
            def lines():
                yield from reader.header
                seen = set(reader.contigs)
                for chrom, pos in sorted(sites):
                    if chrom in seen:
                        for line in reader.fetch(chrom, pos-1, pos):
                            if line.split("\t", 2)[:2] == [chrom, str(pos)]:
                                yield line
            yield lines()
    else:
        with path.open("rb") as file:
            zipped = file.read(2) == b"\x1f\x8b"
        with (gzip.open if zipped else open)(path, "rt", encoding="utf-8-sig") as file:
            yield file


def _annotation(raw, fields, subfield, alleles, index):
    if subfield is not None and fields.count(subfield) != 1:
        raise ValueError("unknown annotation subfield")
    if raw == ".":
        return raw
    answers = []
    for part in raw.split(","):
        record = part.split("|")
        if subfield is not None and len(record) <= fields.index(subfield):
            raise ValueError("truncated annotation record")
        if len(alleles) > 1:
            if "ALLELE_NUM" in fields:
                if len(record) <= fields.index("ALLELE_NUM"):
                    raise ValueError("missing VEP allele number")
                number = record[fields.index("ALLELE_NUM")]
                if not re.fullmatch("[1-9][0-9]*", number) or int(number) > len(alleles):
                    raise ValueError("invalid VEP allele number")
                if int(number) != index + 1:
                    continue
            elif not fields or fields[0].lower() != "allele" or record[0] not in alleles:
                raise ValueError("ambiguous annotation allele, provide ALLELE_NUM")
            elif record[0] != alleles[index]:
                continue
        value = part if subfield is None else record[fields.index(subfield)]
        if value:
            answers.append(value)
    return ",".join(dict.fromkeys(answers)) or "."


def _value(field, info, declarations, alleles, index):
    count = len(alleles)
    name = field.removeprefix("INFO.")
    subfield = None
    if name.startswith(("CSQ.", "ANN.")):
        name, subfield = name.split(".", 1)
    if name not in declarations:
        raise ValueError("select a declared VCF INFO field")
    number, kind, fields = declarations[name]
    raw = info.get(name, ".")
    if name in ("CSQ", "ANN"):
        return _annotation(raw, fields, subfield, alleles, index)
    if raw == ".":
        return raw
    if number in ("A", "R"):
        items = raw.split(",")
        offset = int(number == "R")
        if len(items) != count + offset:
            raise ValueError("VCF allele count differs from INFO cardinality")
        raw = items[index + offset]
    elif count > 1 and (number not in ("0", "1") or name in ("AF", "CLNSIG")):
        raise ValueError("ambiguous multiallelic INFO value, supply an allele-specific declaration")
    elif number == "1" and "," in raw:
        raise ValueError("expected a scalar INFO field")
    if name == "AF" and raw != ".":
        if kind != "Float" or not 0 <= float(raw) <= 1:
            raise ValueError("invalid INFO allele frequency")
    return raw


def _declare(line, declarations):
    declaration = re.match(r"##INFO=<ID=([^,]+),Number=([^,]+),Type=([^,>]+)", line)
    if declaration:
        tag, size, kind = declaration.groups()
        if tag in declarations:
            raise ValueError("duplicate INFO declaration")
        schema = re.search(r"(?:Format: |annotations: ')([^\x22']+)", line)
        fields = [k.strip() for k in schema[1].split("|")] if schema else []
        if (size == "0") != (kind == "Flag"):
            raise ValueError("INFO Flag declarations require Number=0")
        declarations[tag] = (size, kind, fields)


def _info(raw, declarations):
    info = {}
    if raw != ".":
        for item in raw.split(";"):
            name, sep, value = item.partition("=")
            if not name or name in info or sep and not value:
                raise ValueError("invalid or duplicate INFO key")
            if name in declarations and bool(sep) == (declarations[name][1] == "Flag"):
                raise ValueError("invalid INFO flag or missing field value")
            info[name] = value if sep else "true"
    return info


def variant_rows(path, assembly, public, ids, cols, index):
    if assembly not in ("GRCh37", "GRCh38") or any(not x.startswith(assembly + ":") for x in ids):
        raise ValueError("VCF selections require matching GRCh37 or GRCh38 alleles")
    header, width, declarations = sorted(cols), 0, {}
    fixed = {"allele", "CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"}
    if any(k not in fixed and not k.startswith("INFO.") for k in header):
        raise ValueError("select site fields or INFO.NAME")
    with _lines(path, index, assembly, ids) as lines:
        for line in lines:
            line = line.rstrip("\r\n")
            if not width and line.startswith("##"):
                _declare(line, declarations)
                continue
            cells = line.split("\t")
            if not width:
                width = len(cells)
                if (cells[:8] != "#CHROM POS ID REF ALT QUAL FILTER INFO".split()
                        or width > 8 and (public or cells[8] != "FORMAT")):
                    raise ValueError("public VCF requires a site-only header")
                for column in cols - fixed:
                    _value(column, {}, declarations, [], 0)
                yield header
                continue
            if len(cells) != width:
                raise ValueError("inconsistent VCF width")
            chrom, pos, ident, ref, alts, qual, flag, raw = cells[:8]
            if alts == ".":
                continue
            if not re.fullmatch("[A-Za-z0-9_.]+", chrom) or not re.fullmatch("[1-9][0-9]*", pos):
                raise ValueError("invalid VCF location")
            alleles = alts.split(",")
            for i, alt in enumerate(alleles):
                key = f"{assembly}:{chrom}-{pos}-{ref}-{alt}"
                if len(key) > 256:
                    key = assembly + ":sha256:" + digest(key.encode())
                if key not in ids:
                    continue
                if len(set(alleles)) != len(alleles):
                    raise ValueError("duplicate alternate allele")
                if not all(re.fullmatch("[ACGT]+", a) for a in (ref, alt)) or ref == alt:
                    raise ValueError("expected normalized nucleotide alleles")
                row = dict(allele=key, CHROM=chrom, POS=pos, ID=ident, REF=ref,
                           ALT=alt, QUAL=qual, FILTER=flag, INFO=raw)
                info = _info(raw, declarations)
                yield [row[k] if k in fixed else _value(k, info, declarations, alleles, i)
                       for k in header]
        if not width:
            raise ValueError("missing VCF header")
