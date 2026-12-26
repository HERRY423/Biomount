"""Bounded local XLSX reader for visible rectangular data. Never evaluate or follow workbook content."""

import io
import re
import xml.etree.ElementTree as ET
import zipfile
import zlib

from . import review_tables as tables
from .evidence_session import MAX_OBJECT, MAX_TOTAL

_ZIP_ERRORS = (OSError, EOFError, zipfile.BadZipFile, NotImplementedError, zlib.error, KeyError)
_COORD = re.compile(r"([A-Z]{1,3})([1-9][0-9]{0,6})")
_FORMATS = {"0", "1", "2", "3", "4", "11", "48", "49"}


def size(raw):
    try:
        with zipfile.ZipFile(io.BytesIO(raw)) as book:
            parts = book.infolist()
            total = sum(i.file_size for i in parts)
            if (
                total > MAX_TOTAL
                or len(parts) > 2048
                or len({i.filename for i in parts}) != len(parts)
                or any(
                    i.flag_bits & 1
                    or i.compress_type not in (zipfile.ZIP_STORED, zipfile.ZIP_DEFLATED)
                    or i.filename.lower().endswith("vbaproject.bin")
                    for i in parts
                )
            ):
                raise ValueError("expected a plain XLSX workbook with unique parts up to 256 MiB expanded")
            return total
    except _ZIP_ERRORS as exc:
        raise ValueError("invalid XLSX archive") from exc


def _xml(book, name):
    if book.getinfo(name).file_size > tables._MAX_XML:
        raise ValueError("oversized_workbook_part")
    raw = book.read(name)
    if b"\0" in raw:
        raise ValueError("expected UTF-8 worksheet")
    limit = 450_000 if name == "xl/sharedStrings.xml" else tables._MAX_NODES
    return tables.xml_root(raw.decode("utf-8-sig"), limit=limit)


def _strings(el):
    if el is None:
        return ""
    return "".join(s.text or "" for s in el.findall("t") + el.findall("r/t"))


def _coord(value):
    match = _COORD.fullmatch(value)
    if not match:
        raise ValueError("invalid_cell_reference")
    col = 0
    for c in match[1]:
        col = col * 26 + ord(c) - 64
    if not 1 <= col <= tables._MAX_COLUMNS or int(match[2]) > tables._MAX_ROWS:
        raise ValueError("worksheet_too_large")
    return int(match[2]), col


def letter(col):
    out = ""
    while col:
        col, n = divmod(col - 1, 26)
        out = chr(65 + n) + out
    return out


def _index(value, items):
    if not re.fullmatch("[0-9]{1,7}", value) or int(value) >= len(items):
        raise ValueError("invalid_workbook_index")
    return items[int(value)]


def _cell(c, strings, formats):
    value = c.findtext("v", "")
    kind = c.get("t", "n")
    if c.find("f") is not None or kind not in ("n", "inlineStr", "s"):
        return "", False
    if kind == "inlineStr":
        return _strings(c.find("is")), True
    if kind == "s":
        return _index(value, strings), True
    fmt = _index(c.get("s", "0"), formats)
    return value, not value or fmt in _FORMATS


class _Sheet(ET.TreeBuilder):
    """Discard each row's XML as soon as it closes. Delay publishing rows until all merges are checked."""

    def __init__(self, strings, formats):
        super().__init__()
        self.strings, self.formats = strings, formats
        self.rows = {}
        self.width = self.last = self.size = self.nodes = self.metadata = self.cells = 0
        self.path = []
        self.data_node = None

    def doctype(self, *args):
        raise ValueError("unexpected_worksheet_doctype")

    def start(self, tag, attrs):
        tag = tag.rsplit("}", 1)[-1]
        self.path.append(tag)
        self.nodes += 1
        if self.data_node is None:
            self.metadata += 1
        if len(self.path) > 96 or self.nodes > 4_500_000 or self.metadata > 100_000:
            raise ValueError("worksheet_too_large")
        if self.data_node is not None and len(self.path) == 3 and tag != "row":
            raise ValueError("unsupported_worksheet")
        node = super().start(tag, attrs)
        if len(self.path) == 2 and tag == "sheetData":
            self.data_node = node
        return node

    def end(self, tag):
        node = super().end(self.path.pop())
        if self.data_node is not None:
            if len(self.path) == 2:
                self._row(node)
                self.data_node.clear()
            elif len(self.path) == 1:
                self.data_node = None
        return node

    def _row(self, row):
        label = row.get("r", "")
        if not re.fullmatch(r"[1-9][0-9]{0,6}", label) or not self.last < int(label) <= tables._MAX_ROWS:
            raise ValueError("invalid_workbook_row")
        self.last = int(label)
        if row.get("hidden", "0") not in ("false", "0"):
            raise ValueError("hidden_rows")
        cells = {}
        invalid = []
        width = 0
        for cell in row.findall("c"):
            n, column = _coord(cell.get("r", ""))
            if n != self.last or column in cells:
                raise ValueError("invalid_cell_reference")
            value, valid = _cell(cell, self.strings, self.formats)
            self.size += len(value)
            self.cells += 1
            if self.size > MAX_OBJECT or self.cells > 2_000_000:
                raise ValueError("worksheet_too_large")
            cells[column] = value
            if not valid:
                invalid.append((column, False))
            if value or not valid:
                width = max(width, column)
        if width:
            self.width = max(width, self.width)
            if self.width * (len(self.rows) + 1) > 2_000_000 or len(self.rows) >= 200_000:
                raise ValueError("worksheet_too_large")
            values = tuple(cells.get(i, "") for i in range(1, width + 1))
            self.rows[self.last] = tables.Row(self.last, values, substitutions=tuple(invalid))

    def close(self):
        sheet = super().close()
        if sheet.tag != "worksheet" or len(sheet.findall("sheetData")) != 1:
            raise ValueError("unsupported_worksheet")
        if any(c.get("hidden", "0") not in ("false", "0") for c in sheet.findall("cols/col")):
            raise ValueError("hidden_columns")
        if any(c.get("zeroHeight", "0") not in ("false", "0") for c in sheet.findall("sheetFormatPr")):
            raise ValueError("hidden_rows")
        if self.width < 2 or len(self.rows) < 2:
            raise ValueError("empty_or_oversized_sheet")
        return sheet, self.rows, self.width


def _grid(book, target, strings, formats):
    if book.getinfo(target).file_size > MAX_OBJECT:
        raise ValueError("oversized_workbook_part")
    parser = ET.XMLParser(target=_Sheet(strings, formats))
    try:
        with book.open(target) as raw, io.TextIOWrapper(raw, encoding="utf-8-sig") as stream:
            first = True
            while chunk := stream.read(32768):
                if (
                    first
                    and chunk.startswith("<?xml")
                    and (
                        "?>" not in chunk
                        or re.search(r"""^<\?xml[^>]*\bencoding\s*=\s*['"](?!UTF-?8['"])""", chunk, re.IGNORECASE)
                    )
                ):
                    raise ValueError("expected UTF-8 worksheet")
                first = False
                parser.feed(chunk)
            return parser.close()
    except (ET.ParseError, LookupError, UnicodeError) as exc:
        raise ValueError("invalid_worksheet_xml") from exc


def _headers(sheet, data, width):
    """Use the first populated row. Accept merged headings only with a bounded vertical span."""
    rows = {}
    for n, row in data.items():
        if len(rows) == 17:
            break
        unreadable = dict(row.substitutions)
        rows[n] = {i: (v, i not in unreadable) for i, v in enumerate(row.cells, 1)}
    start = stop = min(rows)
    caption = ""
    # A single banner cell followed by a blank line and a full heading row is
    # presented as a candidate. The importer requires explicit confirmation.
    first, second = tuple(rows)[:2]
    banner = [v for v, ok in rows[first].values() if v and ok]
    if (
        len(banner) == 1
        and len(banner[0]) <= 4096
        and second > first + 1
        and sum(bool(v) for v, ok in rows[second].values() if ok) >= 2
    ):
        caption = banner[0]
        start = stop = second
    merges = []
    for node in sheet.findall("mergeCells/mergeCell"):
        parts = node.get("ref", "").split(":")
        if len(parts) != 2:
            raise ValueError("invalid_merge")
        a, b = _coord(parts[0])
        c, d = _coord(parts[1])
        if caption and a == c == first:
            continue
        if a < start or c < a or d < b or d > width or c >= start + 16:
            raise ValueError("invalid_merge")
        if a == start and b == d:
            stop = max(stop, c)
        merges.append((a, b, c, d))
    if merges and stop == start or any(c > stop for a, b, c, d in merges):
        raise ValueError("unsupported_body_or_header_merge")
    if any(n not in rows for n in range(start, stop + 1)):
        raise ValueError("empty_header_row")
    grid = {}
    for a, b, c, d in merges:
        value, valid = rows[a].get(b, ("", False))
        if not value or not valid or len(value) > 512:
            raise ValueError("invalid_merged_label")
        for y in range(a, c + 1):
            for x in range(b, d + 1):
                if (y, x) in grid or (y, x) != (a, b) and rows[y].get(x, ("", True)) != ("", True):
                    raise ValueError("overlapping_merge")
                grid[y, x] = value if y == a else None
    headers = []
    for x in range(1, width + 1):
        path = []
        for y in range(start, stop + 1):
            value, valid = rows[y].get(x, ("", True))
            if not valid or len(value) > 512:
                raise ValueError("invalid_workbook_heading")
            heading = grid.get((y, x), value)
            if heading is not None:
                path.append(heading)
        headers.append(path)
    return headers, tuple(range(start, stop + 1)), caption


def _rows(rows, width, last):
    for n, row in rows.items():
        if n > last:
            yield row if len(row.cells) == width else row._replace(cells=row.cells + ("",) * (width - len(row.cells)))


def _workbook(book, selected):
    workbook = _xml(book, "xl/workbook.xml")
    rels = _xml(book, "xl/_rels/workbook.xml.rels")
    sheets = workbook.findall("sheets/sheet")
    if workbook.tag != "workbook" or not 1 <= len(sheets) <= tables._MAX_TABLES:
        raise ValueError("expected 1–128 worksheets")
    links = {node.get("Id"): node for node in rels}
    if len(links) != len(rels):
        raise ValueError("duplicate workbook relationship")
    strings = []
    if "xl/sharedStrings.xml" in book.namelist():
        strings = [_strings(node) for node in _xml(book, "xl/sharedStrings.xml").findall("si")]
    formats = ["0"]
    if "xl/styles.xml" in book.namelist():
        styles = _xml(book, "xl/styles.xml")
        formats = [style.get("numFmtId", "0") for style in styles.findall("cellXfs/xf")] or formats
    seen = set()
    for node in sheets:
        name = node.get("name", "")
        if not name or not name.isprintable() or len(name) > 80 or name.casefold() in seen:
            raise ValueError("invalid or duplicate worksheet name")
        seen.add(name.casefold())
        if selected is not None and name != selected:
            continue
        try:
            if node.get("state", "visible") != "visible":
                raise ValueError("hidden_worksheet")
            ids = [v for k, v in node.attrib.items() if k.endswith("}id")]
            rel = links.get(ids[0]) if len(ids) == 1 else None
            if (
                rel is None
                or not rel.get("Type", "").endswith("/worksheet")
                or rel.get("TargetMode", "Internal") != "Internal"
            ):
                raise ValueError("not_a_local_worksheet")
            target = rel.get("Target", "").removeprefix("/xl/")
            if not re.fullmatch(r"worksheets/[A-Za-z0-9_.-]+\.xml", target):
                raise ValueError("invalid_sheet_target")
            sheet, rows, width = _grid(book, "xl/" + target, strings, formats)
            headers, head, caption = _headers(sheet, rows, width)
            if max(rows) <= head[-1]:
                raise ValueError("no_data_rows")
        except ValueError as exc:
            yield tables.Table(name, [], [], issue=str(exc))
            continue
        yield tables.Table(name, headers, _rows(rows, width, head[-1]), header_rows=head, caption=caption)


def read(raw, *, selected=None):
    try:
        with zipfile.ZipFile(io.BytesIO(raw)) as book:
            yield from _workbook(book, selected)
    except _ZIP_ERRORS as exc:
        raise ValueError("unreadable local XLSX parts") from exc
