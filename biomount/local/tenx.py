"""Self-contained 10x MEX and HDF5 gene expression inputs."""

from .projections import _text

MEX = {"matrix", "barcodes", "features"}
ROLES = MEX | {"matrix_h5"}


def _lines(path):
    with _text(path) as stream:
        for line in stream:
            yield line.rstrip("\r\n").split("\t")


def _mex(paths, consume):
    features, barcodes = [], []
    for row in _lines(paths["features"]):
        if len(row) not in (2, 3):
            raise ValueError("expected 10x feature ID, name and optional feature type")
        features.append(tuple(row) if len(row) == 3 else (*row, "Gene Expression"))
    for row in _lines(paths["barcodes"]):
        if len(row) != 1:
            raise ValueError("expected one 10x barcode per line")
        barcodes.append(row[0])

    def entries(stream):
        for line in stream:
            parts = line.split()
            if len(parts) != 3:
                raise ValueError("invalid Matrix Market coordinate")
            i, j, count = map(int, parts)
            yield i - 1, j - 1, count

    with _text(paths["matrix"]) as stream:
        header = next(stream, "").lower().split()
        if header != ["%%matrixmarket", "matrix", "coordinate", "integer", "general"]:
            raise ValueError("expected a 10x Matrix Market coordinate integer general matrix")
        dims = next((line for line in stream if not line.startswith("%")), "").split()
        if len(dims) != 3:
            raise ValueError("missing Matrix Market dimensions")
        return consume(features, barcodes, tuple(map(int, dims)), entries(stream))


def _h5(path, assembly, consume):
    try:
        import h5py
    except ImportError:
        raise ValueError("install biomount[h5] for 10x HDF5 import or supply Matrix Market files") from None

    def member(parent, key):
        # The recorded file digest must cover all data used by this import.
        if not isinstance(parent.get(key, getlink=True), h5py.HardLink):
            raise ValueError("expected a self-contained 10x HDF5 matrix")
        obj = parent[key]
        if isinstance(obj, h5py.Dataset) and (obj.is_virtual or obj.external):
            raise ValueError("external HDF5 storage is not part of the matrix input")
        return obj

    def entries(m, offsets):
        # 10x stores a CSC matrix. Read one column at a time without densifying.
        for j, (start, stop) in enumerate(zip(offsets, offsets[1:])):
            rows = m["indices"][start:stop].tolist()
            for i, value in zip(rows, m["data"][start:stop].tolist()):
                if type(value) not in (int, float) or not float(value).is_integer():
                    raise ValueError("10x HDF5 requires raw integer UMI counts")
                yield i, j, int(value)

    try:
        with h5py.File(path, "r") as handle:
            matrix = member(handle, "matrix")
            m = {k: member(matrix, k) for k in ("barcodes", "shape", "data", "indices", "indptr")}
            f = member(matrix, "features")
            names = [member(f, k).asstr()[:].tolist() for k in ("id", "name", "feature_type")]
            barcodes = m["barcodes"].asstr()[:].tolist()
            if len({len(col) for col in names}) != 1:
                raise ValueError("10x HDF5 feature columns have different lengths")
            if "genome" in f:
                genomes = member(f, "genome").asstr()[:].tolist()
                allowed = {"", assembly, "hg19" if assembly == "GRCh37" else "hg38"}
                if len(genomes) != len(names[0]) or any(g not in allowed for g, t in zip(genomes, names[2])
                                                        if t == "Gene Expression"):
                    raise ValueError("10x HDF5 genome conflicts with reference assembly")
            if any(m[key].ndim != 1 or m[key].dtype.kind not in "iu" for key in ("indices", "indptr", "shape")):
                raise ValueError("invalid 10x HDF5 index arrays")
            offsets, size = m["indptr"][:].tolist(), len(m["data"])
            if (m["data"].ndim != 1 or len(m["indices"]) != size or len(offsets) != len(barcodes) + 1
                    or offsets[0] != 0 or offsets[-1] != size or any(a > b for a, b in zip(offsets, offsets[1:]))):
                raise ValueError("invalid 10x HDF5 column pointers")
            return consume(list(zip(*names)), barcodes, (*m["shape"][:].tolist(), size), entries(m, offsets))
    except (KeyError, TypeError, AttributeError, OSError, IndexError) as exc:
        raise ValueError("expected a 10x feature-barcode HDF5 matrix") from exc


def read(paths, assembly, consume):
    roles = ROLES.intersection(paths)
    if roles == MEX:
        return _mex(paths, consume)
    if roles == {"matrix_h5"}:
        return _h5(paths["matrix_h5"], assembly, consume)
    raise ValueError("provide matrix, barcodes and features together or a single matrix_h5")


def coordinates(dims, entries, *, ordered=False):
    nf, nb, size = dims
    # CSC exports need only one column's worth of state. Unordered MEX uses sparse pages.
    last = -1
    seen = set() if ordered else {}
    n = 0
    for i, j, count in entries:
        if not (0 <= i < nf and 0 <= j < nb and 0 <= count < 2**63):
            raise ValueError("invalid expression matrix index or UMI count")
        if ordered:
            if j < last:
                raise ValueError("unsorted CSC coordinates")
            if j != last:
                last = j
                seen.clear()
            if i in seen:
                raise ValueError("duplicate expression matrix coordinate")
            seen.add(i)
        else:
            page, offset = divmod(j * nf + i, 4096)
            bit = 1 << offset
            old = seen.get(page, 0)
            if old & bit:
                raise ValueError("duplicate expression matrix coordinate")
            seen[page] = old | bit
        n += 1
        yield i, j, count
    if n != size:
        raise ValueError("expression matrix entry count differs from its header")
