"""Validate storage order and solver conventions before comparing the traces."""

import numpy as np

from ..intermediates.stages import relative
from ..printed.replay import records


def ordered(directory, n, blocks):
    """Validate the actual block walk. Return indices (observer, source) as written."""
    count, width, last = blocks or (1, n, n)
    spans = []
    for k in range(count):
        size = last if k == count - 1 else width
        spans.append((k + 1, k * width + 1, k * width + size, size, n))
    if not np.array_equal(np.loadtxt(directory / "fort.86", ndmin=2), spans):
        raise ValueError("unexpected matrix block walk")
    ix = np.array(
        [(i, j) for _, lo, hi, _, _ in spans for j in range(n) for i in range(lo - 1, hi)]
    )
    if blocks:
        # TRIO is regenerated for every block. Never add copies to the basis.
        aligned = directory.parent / "aligned"
        aligned.mkdir()
        for path in sorted(directory.glob("fort.*")):
            if int(path.suffix[1:]) < 88:
                continue
            data = path.read_bytes()
            if path.name == "fort.89":
                one = data[: len(data) // count]
                if one * count != data:
                    raise ValueError("TRIO changed across blocks")
                data = one
            elif path.name == "fort.90":
                lines = data.splitlines(keepends=True)
                if len(lines) != n * n:
                    raise ValueError("incomplete interaction trace")
                # Order by source then observer as in the unblocked trace.
                # stages.native checks both IDs after this permutation.
                data = b"".join(lines[k] for k in np.lexsort(ix.T))
            (aligned / path.name).write_bytes(data)
        directory = aligned
    return directory, ix.T


def branches(path, indices, plan, native, candidate):
    """Match every recorded EFLD branch against the expected KH test."""
    i, j = indices
    images = 2 if plan.ground in (0, 1) else 1
    rows = np.loadtxt(path, ndmin=2)
    if rows.shape != (len(i) * images, 4):
        raise ValueError("missing branch records")

    def radii(g, image):
        source = g.center[j] * ([1, 1, -1] if image else [1, 1, 1])
        delta = g.center[i] - source
        return np.sqrt((delta**2).sum(1) + g.radius[i] ** 2)

    for k in range(images):
        ip, ij, branch, r = rows[k::images].T
        if not np.all(ip == k + 1) or not np.array_equal(ij, i - j):
            raise ValueError("unexpected direct or image order")
        if not np.allclose(r, radii(native.geometry, k), atol=0, rtol=1e-13):
            raise ValueError("trace disagrees with electrical geometry")
        for radius in (r, radii(candidate.geometry, k)):
            expected = np.where(radius >= plan.kh, 0, 2 if plan.ek else 1)
            if not np.array_equal(branch, expected):
                raise ValueError("different KH or EK selection")
    return dict(
        direct=len(i),
        image=len(rows) - len(i),
        lumped=np.count_nonzero(rows[:, 2] == 0),
        thin=np.count_nonzero(rows[:, 2] == 1),
        extended=np.count_nonzero(rows[:, 2] == 2),
        min_KH_gap=np.min(abs(rows[:, 3] - plan.kh)),
    )


def unpack(packed, swaps):
    """Apply the later partial row swaps to previously computed L columns."""
    n = len(packed)
    lu = packed.copy()
    perm = np.arange(n)
    for i, j in enumerate(swaps):
        if not i <= j < n:
            raise ValueError("invalid pivot")
        perm[[i, j]] = perm[[j, i]]
        lu[[i, j], :i] = lu[[j, i], :i]
    return perm, lu


def factors(directory, matrix, disk):
    """Check both factorization orientations, pivot history and native scratch files."""
    n = len(matrix)
    pivots = np.loadtxt(directory / "fort.84", dtype=int, ndmin=2) - 1
    if pivots.shape != (n, 2 if disk else 1):
        raise ValueError("unexpected pivot layout")
    if disk:

        def blocks(unit):
            return list(records((directory / f"fort.{unit}").read_bytes()))

        def trace(unit):
            data = b"".join(blocks(unit))[: matrix.nbytes]
            return np.frombuffer(data, dtype="<c16").reshape(n, n)

        if trace(11).tobytes() != matrix.tobytes():
            raise ValueError("active disk entries differ from CMSET")
        perm, lu = unpack(trace(12).T, pivots[:, 0])
        if not np.array_equal(perm, pivots[:, 1]) or not np.array_equal(lu, trace(13).T):
            raise ValueError("LUNSCR did not preserve the recorded pivot order")
        if blocks(13) != blocks(14)[::-1]:
            raise ValueError("reverse factor blocks changed")
    else:
        data = np.loadtxt(directory / "fort.85")
        if data.shape != (n * n, 2):
            raise ValueError("unexpected in-core factors")
        perm, lu = unpack(data.view(np.complex128).reshape(n, n), pivots[:, 0])

    product = (np.eye(n) + np.tril(lu, -1)) @ np.triu(lu)
    target, opposite = (matrix.T, matrix) if disk else (matrix, matrix.T)
    error = relative(product - target[perm], target)
    if error > 1e-12:
        raise ValueError("unexpected factor product")
    return dict(
        factor="transpose" if disk else "ordinary",
        swaps=np.count_nonzero(pivots[:, 0] != np.arange(n)),
        LU_rel=error,
        opposite_rel=relative(product - opposite[perm], opposite),
    )
