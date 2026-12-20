"""Preflight the known dense allocations of a Modern wire preparation."""

import warnings

from .problem import MAX_WIRE_INTERVALS


class MatrixSizeWarning(UserWarning):
    """One dense matrix exceeds the ordinary full-size wire reaction array."""


# A warning at the ungraded input limit preserves larger blocked solves.
_COMPLEX_BYTES = 16  # complex128
_WARN_BYTES = _COMPLEX_BYTES * (3 * MAX_WIRE_INTERVALS) ** 2


def check_matrix(requested, n, patches, *, blocked, restoring, limit):
    """Bound one known allocation. Several arrays may coexist during a solve."""
    if restoring:
        # Unchanged GF reuses its factor. Only the trial and mean maps are
        # reconstructed, and the blocked path stores both maps sparsely.
        if blocked:
            return
        rows, cols = 3 * n, n
    else:
        # The operator has two tangential unknowns per patch. Full assembly
        # also stores all nine reactions for every wire pair before projection.
        operator = n + 2 * patches
        rows = cols = operator if blocked else max(operator, 3 * n)
    size = _COMPLEX_BYTES * rows * cols
    if size <= (_WARN_BYTES if limit is None else limit):
        return
    mode = "blocked" if blocked else "dense"
    surface = f", {patches} patches" if patches else ""
    gib = f" ({size / 2**30:.2f} GiB)" if size >= 2**30 else ""
    message = (
        f"Modern {mode} assembly ({requested} requested and {n} internal wire intervals{surface}) "
        f"needs {size} bytes{gib} for one {rows} x {cols} complex128 array"
    )
    if limit is not None:
        raise ValueError(f"{message}, exceeding max_matrix_bytes={limit}.")
    warnings.warn(f"{message}. Peak memory can be higher.", MatrixSizeWarning, stacklevel=4)
