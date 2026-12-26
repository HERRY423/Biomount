"""Read rectangular evidence without guessing a key or measurement."""

import csv
import io
import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from typing import NamedTuple

from . import execution

_MAX_COLUMNS = 1024
_MAX_ROWS = 1_000_000
_MAX_XML = 16 * 1024 * 1024
_MAX_TABLES = 128
_MAX_NODES = 300_000


class Row(NamedTuple):
    number: int  # physical line at end of CSV record, or 1-based tr within tbody
    cells: tuple
    section: str = ""
    # Inline non-text markup may change a number's meaning. Never turn a footnote into digits.
    substitutions: tuple = ()
    addresses: tuple = ()
    record: int = 0
    start: int = 0

    def address(self, column):
        return self.addresses[column - 1] if self.addresses else (self.number, column)


@dataclass
class Table:
    name: str
    headers: list
    rows: object
    caption: str = ""
    article: str = ""
    issue: str = ""
    merged: tuple = ()
    notes: str = ""
    header_rows: tuple = ()

    @property
    def schema(self):
        return self.schema_for(self.name)

    def schema_for(self, name):
        return execution.digest(
            [self.article, name, self.caption, self.headers, self.merged, self.notes, self.header_rows]
        )


def _delimited(text, delimiter):
    def rows():
        reader = csv.reader(io.StringIO(text, newline=""), delimiter=delimiter, strict=True)
        try:
            headings = next(reader, [])
            if not 2 <= len(headings) <= _MAX_COLUMNS or any(len(cell) > 512 for cell in headings):
                raise ValueError("expected 2–1024 delimited columns with short headings")
            yield [[value] for value in headings]
            start = reader.line_num + 1
            for ordinal, record in enumerate(reader, 1):
                if len(record) != len(headings) or reader.line_num > _MAX_ROWS + 1:
                    raise ValueError(f"malformed or oversized delimited evidence at line {reader.line_num}")
                yield Row(reader.line_num, tuple(record), record=ordinal, start=start)
                start = reader.line_num + 1
        except csv.Error as exc:
            raise ValueError("invalid delimited evidence") from exc

    data = rows()
    return Table("data", next(data), data)


def xml_root(text, *, article=False, limit=_MAX_NODES):
    # Decode before checking declarations. Do not resolve external DTDs, process XInclude or
    # allow internal subsets. NCBI efetch supplies an external PUBLIC doctype.
    if (
        (not article and "<!DOCTYPE" in text)
        or re.search(r"<!ENTITY|<!DOCTYPE[^>]*\[", text, re.IGNORECASE)
        or re.search(r"""^<\?xml[^>]*\bencoding\s*=\s*['"](?!UTF-?8['"])""", text, re.IGNORECASE)
    ):
        raise ValueError("expected UTF-8 XML without entities or internal DTDs")
    pull = ET.XMLPullParser(events=("start", "end"))
    depth = count = 0
    root = None
    try:
        for i in range(0, len(text), 32768):
            pull.feed(text[i : i + 32768])
            for event, node in pull.read_events():
                if event == "start":
                    depth += 1
                    count += 1
                    if depth > 96 or count > limit:
                        raise ValueError("XML exceeds the node or nesting limit")
                    if root is None:
                        root = node
                    node.tag = node.tag.rsplit("}", 1)[-1]
                else:
                    depth -= 1
        pull.close()
    except (ET.ParseError, LookupError) as exc:
        raise ValueError("invalid table XML") from exc
    if not article:
        return root
    if root.tag == "pmc-articleset" and len(root) == 1:
        root = root[0]
    if root.tag != "article" or len(list(root.iter("article"))) != 1:
        raise ValueError("expected a single JATS article")
    return root


def _span(cell, field):
    value = cell.get(field, "1")
    if not re.fullmatch(r"[1-9][0-9]{0,3}", value):
        raise ValueError("invalid_cell_span")
    return int(value)


def _text(cell):
    return "".join(cell.itertext())


def _headers(group):
    """Expand rowspan and colspan, retaining the ordered path of actual header cells."""
    rows = group.findall("tr")
    if not 1 <= len(rows) <= 16 or len(rows) != len(group):
        raise ValueError("unsupported_header")
    grid = [{} for _ in rows]
    for y, row in enumerate(rows):
        x = 0
        for cell in row:
            while x in grid[y]:
                x += 1
            dx, dy = _span(cell, "colspan"), _span(cell, "rowspan")
            if cell.tag not in ("td", "th") or y + dy > len(grid) or x + dx > _MAX_COLUMNS:
                raise ValueError("invalid_header_span")
            value = _text(cell)
            if len(value) > 512:
                raise ValueError("oversized_heading")
            for j in range(y, y + dy):
                for i in range(x, x + dx):
                    if i in grid[j]:
                        raise ValueError("overlapping_header_spans")
                    grid[j][i] = value if j == y else None
            x += dx
    width = len(grid[0])
    if width < 2 or any(set(line) != set(range(width)) for line in grid):
        raise ValueError("ragged_header")
    return [[line[x] for line in grid if line[x] is not None] for x in range(width)]


def _inline(cell):
    """Preserve original text separately. Interpret only explicit scientific superscripts."""
    extra = [el for el in cell.iter() if el is not cell and el.tag not in ("italic", "bold", "monospace", "underline")]
    if not extra:
        return None
    if len(cell) in (1, 2) and all(c.tag == "sup" and not len(c) and not (c.tail or "").strip() for c in cell):
        before, exponent = (cell.text or "").rstrip(), "".join(_text(c).strip() for c in cell)
        if len(cell) == 2 and _text(cell[0]).strip() not in ("+", "-", "−"):
            return False
        if re.search(r"[×x]\s*10$", before) and re.fullmatch("[−+-]?[0-9]{1,3}", exponent):
            return before + "^" + exponent
    return False


def _body(group, width):
    section = ""
    rows, merged, inherited = [], set(), {}
    for line, tr in enumerate(group, 1):
        if tr.tag != "tr" or any(c.tag not in ("td", "th") for c in tr):
            raise ValueError("unsupported_body_span")
        if len(tr) == 1 and _span(tr[0], "colspan") == width and not inherited and _span(tr[0], "rowspan") == 1:
            section = _text(tr[0])
            if len(section) > 512:
                raise ValueError("oversized_section")
            continue
        if len(tr) + len(inherited) != width or any(_span(c, "colspan") != 1 for c in tr):
            raise ValueError("ragged_or_merged_body")
        if (len(rows) + 1) * width > _MAX_NODES:
            raise ValueError("oversized_body")
        child = iter(enumerate(tr, 1))
        cells, changes, addresses = [], [], []
        for i in range(1, width + 1):
            if i in inherited:
                end, text, change, position = inherited[i]
                if end == line:
                    del inherited[i]
            else:
                number, cell = next(child)
                span = _span(cell, "rowspan")
                text, change, position = _text(cell), _inline(cell), (line, number)
                if span > 1:
                    if len(text) > 512 or line + span - 1 > len(group):
                        raise ValueError("invalid_body_span")
                    inherited[i] = (line + span - 1, text, change, position)
                    merged.add(i)
            cells.append(text)
            addresses.append(position)
            if change is not None:
                changes.append((i, change))
        rows.append(Row(line, tuple(cells), section, tuple(changes), tuple(addresses) if merged else ()))
    if not rows:
        raise ValueError("empty_table")
    return rows, tuple(sorted(merged))


def _tables(root):
    wraps = root.findall(".//table-wrap")
    if not 1 <= len(wraps) <= _MAX_TABLES:
        raise ValueError("expected 1–128 JATS table-wrap elements")
    ids = root.findall("./front/article-meta/article-id")
    article = " ".join(
        f"{node.get('pub-id-type')}:{_text(node)}"
        for node in ids
        if node.get("pub-id-type") in ("pmc", "pmcid", "doi", "pmid")
    )
    if len(article) > 1024:
        raise ValueError("oversized article identifier")
    seen = set()
    for index, wrap in enumerate(wraps, 1):
        name = wrap.get("id") or f"#{index}"
        if name in seen or len(name) > 128 or not name.isprintable():
            raise ValueError("missing, invalid or duplicate JATS table identifier")
        seen.add(name)
        caption = " ".join(_text(el) for el in wrap if el.tag in ("label", "caption"))
        notes = " ".join(_text(el) for el in wrap if el.tag == "table-wrap-foot")
        try:
            tables = wrap.findall(".//table")
            if len(tables) != 1 or len(caption) > 4096 or len(notes) > 16384:
                raise ValueError("unsupported_table")
            table = tables[0]
            if len(table.findall("thead")) != 1 or len(table.findall("tbody")) != 1 or table.findall("tr"):
                raise ValueError("missing_or_multiple_sections")
            headers = _headers(table.find("thead"))
            rows, merged = _body(table.find("tbody"), len(headers))
        except ValueError as exc:
            yield Table(name, [], [], caption[:4096], article, str(exc))
            continue
        yield Table(name, headers, iter(rows), caption, article, merged=merged, notes=notes)


def content_size(kind, raw):
    if kind == "xlsx":
        from . import review_workbook

        return raw, review_workbook.size(raw)
    from . import report_sources

    decoded = report_sources.unpack(raw)
    return decoded, len(decoded)


def read(kind, content):
    if kind == "xlsx":
        from . import review_workbook

        yield from review_workbook.read(content)
        return
    if kind == "xml" and len(content) > _MAX_XML:
        raise ValueError("JATS exceeds 16 MiB after decompression")
    text = content.decode("utf-8-sig")
    if kind == "xml":
        yield from _tables(xml_root(text, article=True))
    elif kind in ("tsv", "csv"):
        yield _delimited(text, "\t" if kind == "tsv" else ",")
    else:
        raise ValueError("table mapping requires CSV, TSV, XLSX or JATS XML")


def select(kind, content, name):
    chosen = None
    if kind == "xlsx":
        from . import review_workbook

        source = review_workbook.read(content, selected=name)
    else:
        source = read(kind, content)
    for table in source:
        if table.name == name:
            chosen = table
    if chosen is None or chosen.issue:
        raise ValueError("mapped table missing or unreadable. Create a new preview")
    return chosen
