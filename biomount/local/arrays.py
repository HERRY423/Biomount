"""Bounded reads of AnnData count layers in HDF5 or Zarr. Axes are observation × variable."""


def layout(matrix, observations, features):
    kind = matrix.attrs.get("encoding-type")
    if isinstance(kind, bytes):
        kind = kind.decode()
    if kind not in ("array", "csr_matrix", "csc_matrix"):
        raise ValueError("expected a dense, CSR or CSC AnnData count layer")
    shape = matrix.shape if kind == "array" else matrix.attrs["shape"]
    if not observations or not features or tuple(shape) != (observations, features):
        raise ValueError("AnnData dimensions must match observation and feature labels")
    return kind


def _counts(values):
    import numpy as np
    if (values.dtype.kind not in "iuf" or not np.isfinite(values).all() or (values < 0).any()
            or (values >= 2**63).any() or (values.dtype.kind == "f" and (values != np.floor(values)).any())):
        raise ValueError("expected raw nonnegative integer counts in AnnData")


def entries(matrix, observations, features):
    """Yield feature, observation, count. Check duplicates before any sparse conversion or summation."""
    import numpy as np
    kind = layout(matrix, observations, features)
    if kind == "array":
        batch = max(1, 262144 // features)
        for first in range(0, observations, batch):
            block = matrix[first:first+batch, :]
            _counts(block)
            obs, var = np.nonzero(block)
            for i, j, count in zip(var.tolist(), obs.tolist(), block[obs, var].tolist()):
                yield i, first + j, int(count)
        return
    csr = kind == "csr_matrix"
    major, minor = (observations, features) if csr else (features, observations)
    values, indices, pointers = (matrix[k] for k in ("data", "indices", "indptr"))
    if (any(a.ndim != 1 for a in (values, indices, pointers)) or indices.dtype.kind not in "iu"
            or pointers.dtype.kind not in "iu" or indices.shape != values.shape or pointers.shape != (major + 1,)
            or values.shape[0] > observations * features):
        raise ValueError("invalid AnnData sparse arrays")
    offsets = pointers[:]
    if (offsets[0] != 0 or offsets[-1] != values.shape[0] or (offsets[1:] < offsets[:-1]).any()
            or (np.diff(offsets) > minor).any()):
        raise ValueError("invalid AnnData sparse pointers")
    first = 0
    while first < major:
        start = int(offsets[first])
        last = min(major, max(first + 1, int(np.searchsorted(offsets, start + 262144, side="right")) - 1))
        stop = int(offsets[last])
        data = values[start:stop]
        _counts(data)
        ids = indices[start:stop]
        if (ids < 0).any() or (ids >= minor).any():
            raise ValueError("invalid AnnData sparse coordinate")
        for j in range(first, last):
            lo, hi = int(offsets[j]) - start, int(offsets[j+1]) - start
            idx = ids[lo:hi].tolist()
            if len(idx) != len(set(idx)):
                raise ValueError("duplicate AnnData sparse coordinate")
            for i, count in zip(idx, data[lo:hi].tolist()):
                if count:
                    yield (i, j, int(count)) if csr else (j, i, int(count))
        first = last
