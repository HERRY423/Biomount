"""Versioned human primary chromosomes and bounded sequence access for small alleles."""

from __future__ import annotations

import base64
import csv
import gzip
import hashlib
import os
import re
import tempfile
from contextlib import contextmanager
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

from .assemblies import ToolInputError
from .config import CONFIG
from .fetch import LocalMiss, Request, UpstreamError, fetch
from .local_knowledge import data_file, observe
from .local import selected


@dataclass(frozen=True)
class Contig:
    assembly: str
    chrom: str
    accession: str
    length: int
    refget: str


def _rows(filename):
    with data_file(filename).open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


CONTIGS = {}
for row in _rows("chromosomes.tsv"):
    contig = Contig(row["assembly"], row["chrom"], row["refseq"], int(row["length"]), row["refget"])
    for key in (contig.chrom, contig.accession):
        CONTIGS[contig.assembly, key] = contig
WINDOWS = _rows("windows.tsv")


def chromosome(assembly, name):
    value = name.upper().removeprefix("CHR")
    if value.isdigit():
        value = str(int(value))
    result = CONTIGS.get((assembly, "MT" if value == "M" else value))
    if result is None:
        raise ToolInputError(f"unknown or incompatible primary chromosome for {assembly}: {name}")
    return result


def truncated(hasher):
    return base64.urlsafe_b64encode(hasher.digest()[:24]).decode("ascii")


def index_reference(fasta, store, assembly):
    """Verify primary chromosomes against pinned refget digests before publication."""
    store = Path(store)
    store.mkdir(parents=True, exist_ok=True)
    source = Path(fasta)
    opener = gzip.open if source.suffix.lower() == ".gz" else open
    with tempfile.TemporaryDirectory(dir=store) as tmp, opener(source, "rb") as stream:
        stage = Path(tmp)
        indexed = {}
        contig = handle = None
        seen_header = False

        def finish():
            if handle is not None:
                handle.close()
                if size != contig.length or "SQ." + truncated(hasher) != contig.refget:
                    raise ValueError(f"FASTA sequence does not match {contig.accession}")
                indexed[contig.accession] = contig.refget

        try:
            for line in stream:
                if line.startswith(b">"):
                    finish()
                    handle = None
                    seen_header = True
                    name = line[1:].split(maxsplit=1)[0].decode("ascii")
                    try:
                        contig = chromosome(assembly, name)
                    except ToolInputError:
                        if re.fullmatch(r"NC_0*(?:[1-9]|1[0-9]|2[0-4]|12920)\.\d+", name):
                            raise ValueError(f"FASTA accession {name} is incompatible with {assembly}") from None
                        continue
                    if contig.accession in indexed:
                        raise ValueError(f"duplicate chromosome {name}")
                    size, hasher = 0, hashlib.sha512()
                    handle = (stage / contig.refget).open("wb")
                elif handle is not None:
                    bases = line.strip().upper()
                    if not re.fullmatch(b"[ACGTRYSWKMBDHVN]*", bases):
                        raise ValueError("invalid FASTA residues")
                    hasher.update(bases)
                    handle.write(bases)
                    size += len(bases)
                elif not seen_header and line.strip():
                    raise ValueError("expected FASTA header")
            finish()
        finally:
            if handle is not None:
                handle.close()
        if not indexed:
            raise ValueError("FASTA contains no supported primary chromosomes")
        for refget in indexed.values():
            (stage / refget).replace(store / refget)
        return {"assembly": assembly, "sequences": indexed}


@lru_cache(maxsize=64)
def _verify_file(path, contig, stamp):
    with path.open("rb") as stream:
        if _file_stamp(stream) != stamp:
            raise ValueError("local reference changed during verification")
        hasher = hashlib.sha512()
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            hasher.update(chunk)
        if stream.tell() != contig.length or "SQ." + truncated(hasher) != contig.refget:
            raise ValueError(f"corrupt local reference for {contig.accession}")


def _file_stamp(stream):
    stat = os.fstat(stream.fileno())
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def preverify_local(assembly, chromosomes, byte_budget):
    """Prime normal refget verification for selected local contigs within an I/O budget."""
    dataset = selected("reference:" + assembly)
    directory = dataset.directory / "sequences" if dataset else CONFIG.reference_dir
    if not directory:
        return
    for name in chromosomes:
        contig = chromosome(assembly, name)
        path = Path(directory) / contig.refget
        if contig.length <= byte_budget and path.is_file():
            with path.open("rb") as stream:
                _verify_file(path, contig, _file_stamp(stream))
            byte_budget -= contig.length


class Sequence:
    def __init__(self, contig, *, online=False, capture=True):
        self.contig = contig
        self.online = online
        self.capture = capture
        self.spans = []
        self._observed = set()
        self._pinned = False
        self._stream = None

    @classmethod
    @contextmanager
    def pinned(cls, contig, dataset):
        """Pin one verified chromosome for a single-threaded, local-only scan."""
        seq = cls(contig, online=False, capture=False)
        seq._pinned = True
        directory = dataset.directory / "sequences" if dataset else CONFIG.reference_dir
        path = Path(directory) / contig.refget if directory else None
        if not path or not path.is_file():
            yield seq  # only bundled windows remain available
            return
        with path.open("rb") as stream:
            stamp = _file_stamp(stream)
            _verify_file(path, contig, stamp)
            seq._stream = stream
            yield seq
            if _file_stamp(stream) != stamp:
                raise ValueError("local reference changed during VCF scan")

    def _local(self, start, sequence, name, url, dataset=None):
        if self.capture and (start, len(sequence)) not in self._observed:
            observe(name, url, "reference sequence interval",
                    {"accession": self.contig.accession, "refget": self.contig.refget,
                     "start": start, "sequence": sequence}, **(
                         {"dataset": dataset.meta["dataset"], "release": dataset.meta["release"],
                          "files": dataset.meta["files"]} if dataset else {}))
            self._observed.add((start, len(sequence)))
        if self._pinned:
            self.spans.clear()
        self.spans.append((start, sequence))

    def read(self, start, end):
        c = self.contig
        if not 0 <= start <= end <= c.length:
            raise ToolInputError("reference interval outside the selected chromosome")
        if start == end:
            return ""
        for offset, bases in self.spans:
            if offset <= start and end <= offset + len(bases):
                return bases[start-offset:end-offset]
        if self._stream is not None:
            # One bounded window per active chromosome, independent of VCF length.
            lo = max(0, start - 16384)
            hi = min(c.length, max(end, lo + 65536))
            self._stream.seek(lo)
            bases = self._stream.read(hi - lo).decode("ascii")
            if len(bases) != hi - lo:
                raise ValueError("short reference read during VCF scan")
            self.spans[:] = [(lo, bases)]
            return bases[start-lo:end-lo]
        lo, hi = max(0, start - 128), min(c.length, end + 128)
        dataset = None if self._pinned else selected("reference:" + c.assembly)
        directory = None if self._pinned else (dataset.directory / "sequences" if dataset else CONFIG.reference_dir)
        if directory:
            path = Path(directory) / c.refget
            if path.is_file():
                with path.open("rb") as stream:
                    stamp = _file_stamp(stream)
                    _verify_file(path, c, stamp)
                    stream.seek(lo)
                    bases = stream.read(hi-lo).decode("ascii")
                    if _file_stamp(stream) != stamp:
                        raise ValueError("local reference changed during the read")
                if dataset:
                    dataset.track()
                url = dataset.meta["source_url"] if dataset else "https://www.ncbi.nlm.nih.gov/nuccore/" + c.accession
                self._local(lo, bases, "RefSeq", url, dataset)
                return bases[start-lo:end-lo]
        for w in WINDOWS:
            offset, bases = int(w["start"]), w["sequence"]
            if (w["assembly"], w["chrom"]) == (c.assembly, c.chrom) and offset <= start and end <= offset + len(bases):
                self._local(offset, bases, "UCSC Genome Browser", w["source"])
                return bases[start-offset:end-offset]
        if not self.online or CONFIG.restricted:
            raise LocalMiss("Reference sequence or flanking context is unavailable locally.")
        base = CONFIG.ensembl_grch37_url if c.assembly == "GRCh37" else CONFIG.ensembl_url
        region = f"{c.chrom}:{lo+1}..{hi}:1"
        response = fetch(Request(f"{base}/sequence/region/human/{region}", "Ensembl REST", input_class="S1",
                                 headers={"Accept": "text/plain", "Content-Type": "text/plain"}, parse="text"))
        bases = response.strip().upper()
        if len(bases) != hi-lo or not re.fullmatch("[ACGTRYSWKMBDHVN]+", bases):
            raise UpstreamError("Ensembl returned an incomplete reference interval")
        self.spans.append((lo, bases))
        return bases[start-lo:end-lo]
