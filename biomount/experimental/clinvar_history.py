"""Project selected GRCh38 AlleleIDs from a pinned, local ClinVar variant_summary archive."""

from datetime import datetime
import gzip
import hashlib
import json
from pathlib import Path
import re
import zlib

from .. import observatory_sources
from ..projects import json_bytes
from ..snapshots import digest

SOURCE = "clinvar-summary"
FORMAT = "biomount.clinvar-summary-panel.v1"
ROOT = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/"
REQUIRED = {"AlleleID", "Assembly", "GeneSymbol", "ClinicalSignificance", "ReviewStatus", "NumberSubmitters"}
MAX_SIZE = 64 << 20


def _panel(ids):
    if (not isinstance(ids, list) or not 1 <= len(ids) <= 10000 or
            any(type(i) is not int or not 0 < i < 10**12 for i in ids) or ids != sorted(set(ids))):
        raise ValueError("expected distinct, sorted, positive AlleleIDs")
    return ids


def panel(path):
    return _panel([int(line) for line in Path(path).read_text(encoding="ascii").splitlines()])


def archive(month, entry):
    if not isinstance(month, str) or not re.fullmatch(r"20\d\d-(0[1-9]|1[0-2])", month):
        raise ValueError("invalid archive month")
    name = "variant_summary_" + month + ".txt.gz"
    url = entry["url"]
    stamp = entry["released"]
    if (url not in (ROOT + name, ROOT + month[:4] + "/" + name)
            or datetime.strptime(stamp, "%Y-%m-%d %H:%M:%S").strftime("%Y-%m-%d %H:%M:%S") != stamp
            or type(entry["bytes"]) is not int or entry["bytes"] <= 0
            or not re.fullmatch("[a-f0-9]{64}", entry["sha256"])):
        raise ValueError("invalid release URL, directory date, size or SHA-256")
    return {name: entry[name] for name in ("url", "released", "bytes", "sha256")}


def _columns(header):
    names = header.removeprefix("#").split("\t")
    if (names[0] != "AlleleID" or len(names) != len(set(names)) or not REQUIRED <= set(names)
            or not all(n and n.isprintable() for n in names)):
        raise ValueError("invalid variant_summary columns")
    return names


def _text(line):
    return line.rstrip(b"\r\n").decode("utf-8")


def project(path, month, entry, ids):
    """Scan the entire gzip, checking the compressed bytes, CRC, size and selected rows."""
    meta = archive(month, entry)
    path = Path(path)
    if path.is_symlink() or not path.is_file() or path.stat().st_size != meta["bytes"]:
        raise ValueError("missing or truncated ClinVar archive")
    allowed = {str(i).encode() for i in _panel(ids)}
    selected = []
    checksum = hashlib.sha256()
    count = 0
    try:
        with path.open("rb") as raw:
            # Hash the same stream consumed by gzip, including its trailer.
            class Reader:
                def read(self, n=-1):
                    block = raw.read(n)
                    checksum.update(block)
                    return block

            with gzip.GzipFile(fileobj=Reader(), mode="rb") as stream:
                header = _text(stream.readline()).removeprefix("\ufeff")
                names = _columns(header)
                assembly = names.index("Assembly")
                for count, row in enumerate(stream, 1):
                    if row[:row.find(b"\t", 0, 15)] not in allowed:
                        continue
                    fields = row.split(b"\t")
                    if len(fields) != len(names):
                        raise ValueError("invalid selected variant_summary row")
                    if fields[assembly].rstrip(b"\r\n") == b"GRCh38":
                        selected.append([count + 1, _text(row)])
    except (EOFError, zlib.error, gzip.BadGzipFile) as exc:
        raise ValueError("damaged ClinVar gzip archive") from exc
    if (not count or checksum.hexdigest() != meta["sha256"]
            or entry.get("rows", count) != count):
        raise ValueError("ClinVar archive digest or row count mismatch")
    result = {"format": FORMAT, "month": month, "archive": meta, "total_rows": count, "alleles": ids,
              "header": header, "selected": selected}
    validate(result)
    return result


def validate(data):
    if (set(data) != {"format", "month", "archive", "total_rows", "alleles", "header", "selected"}
            or data["format"] != FORMAT or type(data["total_rows"]) is not int or data["total_rows"] < 1
            or not isinstance(data["selected"], list) or archive(data["month"], data["archive"]) != data["archive"]):
        raise ValueError("invalid ClinVar projection")
    ids = _panel(data["alleles"])
    keys = {str(i) for i in ids}
    names = _columns(data["header"])
    prev = 1
    for number, text in data["selected"]:
        if type(number) is not int or not prev < number <= data["total_rows"] + 1:
            raise ValueError("invalid or repeated source line")
        cells = text.split("\t")
        if (len(cells) != len(names) or cells[0] not in keys or cells[names.index("Assembly")] != "GRCh38"
                or "\n" in text or "\r" in text):
            raise ValueError("invalid GRCh38 projection row")
        prev = number
    return data["archive"]["released"][:10]


def read(path):
    with Path(path).open("rb") as stream:
        block = stream.read(MAX_SIZE + 1)
    if len(block) > MAX_SIZE:
        raise ValueError("oversized ClinVar panel")
    data = json.loads(block)
    if json_bytes(data) != block:
        raise ValueError("expected canonical ClinVar projection")
    validate(data)
    return data


def rows(data):
    """Keep alternative placements separate. Legacy VariantID is never treated as VariationID."""
    names = _columns(data["header"])
    groups = {str(i): [] for i in data["alleles"]}
    for number, line in data["selected"]:
        row = dict(zip(names, line.split("\t")))
        label = row["ReviewStatus"].strip().casefold()
        item = {"assembly": row["Assembly"], "gene": row["GeneSymbol"],
                "classification": row["ClinicalSignificance"], "review_status": row["ReviewStatus"],
                "review_stars": observatory_sources._stars().get(label)}
        for src, dst in (("VariationID", "variation_id"), ("NumberSubmitters", "submitters")):
            value = row.get(src, "")
            item[dst] = int(value) if value.isdecimal() else None
        groups[row["AlleleID"]].append(item)
    for key, values in groups.items():
        yield "A" + key, {"allele_id": int(key), "records": values}


def command(argv):
    import argparse
    from . import temporal

    parser = argparse.ArgumentParser(prog="bm exp timeline project", description=__doc__, allow_abbrev=False)
    parser.add_argument("--input", type=Path, required=True, help="local variant_summary_YYYY-MM.txt.gz")
    parser.add_argument("--month", required=True)
    parser.add_argument("--catalog", type=Path, required=True, help="independently pinned release catalog")
    parser.add_argument("--alleles", type=Path, required=True, help="one positive sorted AlleleID per line")
    dest = parser.add_mutually_exclusive_group(required=True)
    dest.add_argument("--out", type=Path)
    dest.add_argument("--verify", type=Path)
    args = parser.parse_args(argv)
    value = project(args.input, args.month, json.loads(args.catalog.read_bytes())[args.month], panel(args.alleles))
    block = json_bytes(value)
    if len(block) > MAX_SIZE:
        raise ValueError("oversized ClinVar panel")
    if args.verify:
        if read(args.verify) != value:
            raise ValueError("projection differs from source archive")
    else:
        path = temporal._output(args.out)
        path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
        with path.open("xb") as stream:
            stream.write(block)
    print(json.dumps({"projection_sha256": digest(block), "archive_sha256": value["archive"]["sha256"],
                      "rows": value["total_rows"], "selected": len(value["selected"]), "verified": bool(args.verify)}))
    return 0
