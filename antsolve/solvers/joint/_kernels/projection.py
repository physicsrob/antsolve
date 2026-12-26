"""Panel overlap weights, tested ring blocks and sparse panel lifts.

V and D map the global trial functions to panel shapes. Keep only occupied
entries on each panel. In particular, never materialize a panel-by-panel
Gram matrix or multiply a dense N x N lift to project one interaction.
"""

from collections import namedtuple
from math import isfinite

import numpy as np
from numba import njit

from .geometry import dot
from .rings import MAX_ORDER, WIDTH, lift

# Entries start[i]:start[i+1] belong to panel i; row is local to the panel.
Sparse = namedtuple("Sparse", "start row col value")
Projection = namedtuple("Projection", "unknowns m vector scalar")


@njit
def weights(area, x, y, ux=0.0, uy=0.0):
    """Overlap moments (w, dx, dy, dxy) of the endpoint functions, in
    normalized panel coordinates."""
    w = np.empty((4, 4))
    cov = ux * uy / 12
    w[2, 2] = area
    w[1, 2] = area * x
    w[0, 2] = area * (1 - x)
    w[2, 1] = area * y
    w[2, 0] = area * (1 - y)
    w[1, 1] = area * (x * y + cov)
    w[0, 1] = area * ((1 - x) * y - cov)
    w[1, 0] = area * (x * (1 - y) - cov)
    w[0, 0] = area * ((1 - x) * (1 - y) + cov)

    # Exact fourth moments for 4u(1-u) on this overlap. ux and uy
    # are the signed changes in local coordinates along the overlap.
    bx = 4 * (x * (1 - x) - ux * ux / 12)
    by = 4 * (y * (1 - y) - uy * uy / 12)
    sx = 1 - 2 * x
    sy = 1 - 2 * y
    w[3, 2] = area * bx
    w[3, 1] = area * (bx * y + 4 * sx * cov)
    w[3, 0] = w[3, 2] - w[3, 1]
    w[2, 3] = area * by
    w[1, 3] = area * (by * x + 4 * sy * cov)
    w[0, 3] = w[2, 3] - w[1, 3]
    w[3, 3] = area * (bx * by + 16 * (sx * sy + 0.8 * cov) * cov)
    return w, area * sx, area * sy, area * (sx * sy + 4 * cov)


@njit
def add_block(i, j, n, m, moments, scalar, axial, tw, wt, ww, block):
    """Add one pair of harmonics i < n, j < m to the flat block: the
    (3n+1) x (3m+1) current part, then the (n+1) x (m+1) charge part.
    moments is the tuple returned by weights()."""
    w, dx, dy, dxy = moments
    v = 3 * m + 1
    s = m + 1
    if (
        i < 0
        or i >= n
        or j < 0
        or j >= m
        or w.shape[0] < 4
        or w.shape[1] < 4
        or block.shape[0] < (3 * n + 1) * v + (n + 1) * s
    ):
        raise ValueError("invalid ring block dimensions")
    a = i * v + j
    b = (3 * n + 1) * v + i * s + j
    for row in range(2):
        block[a + row * n * v] += w[row, 0] * axial
        block[a + row * n * v + m] += w[row, 1] * axial
        block[a + row * n * v + 2 * m] += w[row, 2] * tw
        block[a + 2 * n * v + row * m] += w[2, row] * wt
    block[a + 2 * n * v + 2 * m] += w[2, 2] * ww
    block[b] += w[2, 2] * scalar
    if i == 0:
        block[a + 3 * n * v] += w[3, 0] * axial
        block[a + 3 * n * v + m] += w[3, 1] * axial
        block[a + 3 * n * v + 2 * m] += w[3, 2] * tw
        block[b + n * s] += dx * scalar
    if j == 0:
        block[a + 3 * m] += w[0, 3] * axial
        block[a + n * v + 3 * m] += w[1, 3] * axial
        block[a + 2 * n * v + 3 * m] += w[2, 3] * wt
        block[b + m] += dy * scalar
    if i == 0 and j == 0:
        block[a + 3 * n * v + 3 * m] += w[3, 3] * axial
        block[b + n * s + m] += dxy * scalar


@njit
def accumulate(g, x, y, au, av, bu, bv, n, m, moments, block):
    """From the Fourier moments g of G or one derivative, form the tested
    current and charge blocks. n and m count the real harmonics including
    the mean, so both are odd. The last row and column hold the mean axial
    bubble.
    """
    if (
        n < 1
        or n > WIDTH - 2
        or n % 2 == 0
        or m < 1
        or m > WIDTH - 2
        or m % 2 == 0
        or g.shape[0] < n + 2
        or g.shape[1] < m + 2
    ):
        raise ValueError("invalid ring moment dimensions")
    tt, te, tf = dot(x.t, y.t), dot(x.t, y.e), dot(x.t, y.f)
    et, ee, ef = dot(x.e, y.t), dot(x.e, y.e), dot(x.e, y.f)
    ft, fe, ff = dot(x.f, y.t), dot(x.f, y.e), dot(x.f, y.f)
    lifted = np.empty((3, WIDTH), dtype=np.complex128)  # source side: t, e, f
    for j in range(m):
        for i in range(n + 2):
            lifted[0, i], lifted[1, i], lifted[2, i] = lift(g[i], j, bu, bv)
        for i in range(n):
            a, b, c = lift(lifted[0], i, au, av)
            h, l, r = lift(lifted[1], i, au, av)
            u, z, q = lift(lifted[2], i, au, av)
            axial = tt * a
            tw = te * h + tf * u
            wt = et * b + ft * c
            ww = ee * l + fe * r + ef * z + ff * q
            add_block(i, j, n, m, moments, g[i, j], axial, tw, wt, ww, block)


@njit
def _sparse(panels, stride, unknowns, rows, cols, values):
    count = rows.shape[0]
    if cols.shape[0] != count or values.shape[0] != count:
        raise ValueError("invalid triplet count")
    start = np.zeros(panels + 1, dtype=np.int64)
    for i in range(count):
        if (
            rows[i] < 0
            or rows[i] // stride >= panels
            or cols[i] < 0
            or cols[i] >= unknowns
            or not isfinite(values[i])
        ):
            raise ValueError("invalid panel lift")
        if values[i] != 0:
            start[rows[i] // stride + 1] += 1
    for panel in range(panels):
        start[panel + 1] += start[panel]
    kept = start[panels]
    row = np.empty(kept, dtype=np.int64)
    col = np.empty(kept, dtype=np.int64)
    value = np.empty(kept)
    fill = start[:panels].copy()
    for i in range(count):  # stable: keeps the triplet order on each panel
        if values[i] != 0:
            panel = rows[i] // stride
            at = fill[panel]
            fill[panel] += 1
            row[at] = rows[i] % stride
            col[at] = cols[i]
            value[at] = values[i]
    return Sparse(start, row, col, value)


@njit
def projection(panels, unknowns, m, rv, cv, vv, rd, cd, vd):
    """Sparse lifts V and D from triplets (rows, cols, values). Each panel
    owns 3(2m+1)+1 consecutive rows of V and 2m+2 rows of D."""
    if m < 0 or m > MAX_ORDER or panels < 1 or unknowns < 1:
        raise ValueError("invalid panel dimensions")
    return Projection(
        unknowns,
        m,
        _sparse(panels, 6 * m + 4, unknowns, rv, cv, vv),
        _sparse(panels, 2 * m + 2, unknowns, rd, cd, vd),
    )


@njit
def _panel_ok(lifts, panel):
    return 0 <= panel < lifts.vector.start.shape[0] - 1


@njit
def project_row(source, j, vector, scalar, out):
    """Add V^T vector - D^T scalar for source panel j to the row out."""
    m = source.m
    if (
        not _panel_ok(source, j)
        or vector.shape[0] < 6 * m + 4
        or scalar.shape[0] < 2 * m + 2
        or out.shape[0] < source.unknowns
    ):
        raise ValueError("invalid panel projection")
    a = source.vector
    for q in range(a.start[j], a.start[j + 1]):
        out[a.col[q]] += a.value[q] * vector[a.row[q]]
    b = source.scalar
    for q in range(b.start[j], b.start[j + 1]):
        out[b.col[q]] -= b.value[q] * scalar[b.row[q]]


@njit
def _add(a, i, b, j, block, offset, stride, sign, out, mirror):
    for p in range(a.start[i], a.start[i + 1]):
        base = offset + a.row[p] * stride
        factor = sign * a.value[p]
        for q in range(b.start[j], b.start[j + 1]):
            z = (factor * b.value[q]) * block[base + b.row[q]]
            out[a.col[p], b.col[q]] += z
            if mirror:
                out[b.col[q], a.col[p]] += z


@njit
def project(target, i, source, j, block, out, mirror=False):
    """Add Vt^T A Vs - Dt^T B Ds to out. A and B are consecutive row-major
    parts of the flat block. Self assembly visits one triangle of panel
    pairs, and mirrors by reciprocity (no conjugation). Symmetrize the
    diagonal blocks without double counting.
    """
    tv, td = 6 * target.m + 4, 2 * target.m + 2
    sv, sd = 6 * source.m + 4, 2 * source.m + 2
    rows, cols = target.unknowns, source.unknowns
    if mirror:
        rows = cols = max(rows, cols)
    if (
        not _panel_ok(target, i)
        or not _panel_ok(source, j)
        or block.shape[0] < tv * sv + td * sd
        or out.shape[0] < rows
        or out.shape[1] < cols
    ):
        raise ValueError("invalid panel projection")
    scale = 0.5 if mirror and i == j else 1.0
    _add(target.vector, i, source.vector, j, block, 0, sv, scale, out, mirror)
    _add(target.scalar, i, source.scalar, j, block, tv * sv, sd, -scale, out, mirror)
