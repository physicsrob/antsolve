"""Fields away from a swept metal sheet.

The source moments include its surface divergence, so the kernels need
only first derivatives of G.
"""

from math import asinh, atan2, ceil, cos, hypot, inf, pi, sin, sqrt

import numpy as np
from numba import njit

from . import kernel
from .geometry import at, bend, cross, dot, mul, norm, norm2, read, sub, unpack
from .radial import radial
from .rings import MAX_RING_NODES, WIDTH, fourier, grids, ring_grid

_EPS = float(np.finfo(np.float64).eps)
_MAX_DEPTH = 60  # axial bisections of one panel
_MAX_INTERVALS = 4096  # accepted axial strips per panel and observation
_STACK = _MAX_DEPTH + 2  # one pending sibling per level plus the current pair

_TRACE = "observation on a round source surface"
_UNRESOLVED = "cannot resolve this round near field at the given distance and frequency"


@njit
def _node(panel, frame, offset, basis, c, s, weight, a, k, modes, axial, mean, v, d, field):
    """Add one surface point at azimuth (c, s) with Fourier values basis[:modes]."""
    h = 1 - a * (panel.u * c + panel.v * s)
    r = sub(sub(offset, mul(frame.e, a * c)), mul(frame.f, a * s))
    az = sub(mul(frame.f, c), mul(frame.e, s))
    r2 = norm2(r)
    if not r2 > 0:
        raise ValueError(_TRACE)
    green, gradient, _ = radial(k, weight, r2, False, True)

    along, hoop, charge = 0j, 0j, mean
    for l in range(modes):
        along += axial[l] * basis[l]
        hoop += v[2 * modes + l] * basis[l]
        charge += d[l] * basis[l]
    along *= h
    # The scalar map gives div J / k. Accumulate 4 pi E / eta and 4 pi H,
    # with J = t along + az hoop and H from r x J.
    electric, scalar = -1j * k * green, -1j * gradient * charge
    t, rt, ra = frame.t, cross(r, frame.t), cross(r, az)
    for i in range(3):
        field[i] += electric * (t[i] * along + az[i] * hoop) + scalar * r[i]
        field[3 + i] += gradient * (rt[i] * along + ra[i] * hoop)


@njit
def _ring(
    panel,
    frame,
    fraction,
    weight,
    x,
    a,
    k,
    modes,
    phase_nodes,
    rule,
    v,
    d,
    field,
    cache,
    axial,
    basis,
):
    """Integrate one ring of the panel, at the given fraction of its length."""
    offset = sub(x, frame.p)
    y, z = dot(offset, frame.e), dot(offset, frame.f)
    rho = hypot(y, z)
    distance = hypot(dot(offset, frame.t), rho - a)
    if not distance > 0:
        raise ValueError(_TRACE)
    for l in range(modes):
        axial[l] = (1 - fraction) * v[l] + fraction * v[modes + l]
    axial[0] += 4 * fraction * (1 - fraction) * v[3 * modes]
    mean = (1 - 2 * fraction) * d[modes]

    # The closest complex angular singularity is at +/- i alpha
    # relative to the nearest azimuth. Far away use the periodic rule.
    alpha = 2 * asinh(distance / (2 * sqrt(a * rho))) if rho > 0 else inf
    m = modes // 2
    # Distance alone would underresolve the phase on a distant ring.
    # The gradient kernel can add one more harmonic to the far rule.
    count = max(float(phase_nodes), m + 3 + 37 / alpha + 2 * k * a)
    if count <= MAX_RING_NODES:
        n = int(ceil(count))
        grid = ring_grid(cache, n)
        for i in range(n):
            row = grid[i]
            _node(
                panel,
                frame,
                offset,
                row,
                row[1],
                row[2],
                weight / n,
                a,
                k,
                modes,
                axial,
                mean,
                v,
                d,
                field,
            )
        return

    # Close to the sheet, start with an interval of width alpha and
    # double it away from either side of the nearest point. Bound the
    # phase and current variation independently of that distance.
    center = atan2(z, y)
    step = 3 / (m + 2 + k * a)
    lo = 0.0
    while lo < pi:
        hi = min(pi, lo + step, 2 * lo if lo > 0 else alpha)
        if not hi > lo:
            raise ArithmeticError(_UNRESOLVED)
        for j in range(rule.shape[1]):
            delta = lo + (hi - lo) * rule[0, j]
            w = weight * rule[1, j] * (hi - lo) / (2 * pi)
            for phi in (center - delta, center + delta):
                c, s = cos(phi), sin(phi)
                fourier(basis, modes, c, s)
                _node(panel, frame, offset, basis, c, s, w, a, k, modes, axial, mean, v, d, field)
        lo = hi


@njit
def _panel(
    panel, x, a, k, modes, phase_nodes, rule, v, d, field, cache, axial, basis, spans, depths
):
    """Integrate one axial panel against one observation.

    The two local coefficient arrays already include all endpoint and
    charge constraints. Bisect the panel depth first on a bounded stack.
    """
    scale = max(a, panel.length, norm(x), norm(panel.start.p))
    intervals = 0
    spans[0, 0], spans[0, 1], depths[0] = 0.0, panel.length, 0
    top = 1
    while top > 0:
        top -= 1
        lo, hi, depth = spans[top, 0], spans[top, 1], depths[top]
        mid = 0.5 * (lo + hi)
        frame = at(panel, mid)
        offset = sub(x, frame.p)
        distance = hypot(
            dot(offset, frame.t), hypot(dot(offset, frame.e), dot(offset, frame.f)) - a
        )
        if distance <= 64 * _EPS * scale:
            raise ValueError(_TRACE)
        # Every point on this strip moves by at most bound from its
        # midpoint ring, including the outside of a curved panel.
        turn = bend(panel) * (hi - lo)
        bound = 0.5 * ((hi - lo) + a * turn)
        if bound > 0.45 * distance or k * bound > 1.25 or turn > 0.8:
            if depth >= _MAX_DEPTH or top + 2 > _STACK or mid <= lo or mid >= hi:
                raise ArithmeticError(_UNRESOLVED)
            spans[top, 0], spans[top, 1], depths[top] = mid, hi, depth + 1
            spans[top + 1, 0], spans[top + 1, 1], depths[top + 1] = lo, mid, depth + 1
            top += 2
            continue
        intervals += 1
        if intervals > _MAX_INTERVALS:
            raise ArithmeticError(_UNRESOLVED)
        for i in range(rule.shape[1]):
            s = lo + (hi - lo) * rule[0, i]
            _ring(
                panel,
                at(panel, s),
                s / panel.length,
                (hi - lo) * rule[1, i],
                x,
                a,
                k,
                modes,
                phase_nodes,
                rule,
                v,
                d,
                field,
                cache,
                axial,
                basis,
            )


@kernel
def round_exterior(mesh, a, k, m, phase_nodes, rule, vectors, charges, points):
    """Return 4 pi E / eta and 4 pi H as (points, 2, 3) for packed panels.

    rule holds Gauss nodes and weights on [0, 1] in its two rows. Each row
    of vectors has the start, end and hoop modes and the axial bubble; each
    row of charges has the modes and the slope of the mean.
    """
    modes = 2 * m + 1
    if m < 0 or modes + 2 > WIDTH or not k * a <= 100:
        raise ArithmeticError(_UNRESOLVED)
    if rule.shape[0] != 2 or rule.shape[1] < 1:
        raise ArithmeticError(_UNRESOLVED)
    panels, count = mesh.shape[0], points.shape[0]
    if (
        mesh.shape[1] != 16
        or points.shape[1] != 3
        or vectors.shape != (panels, 3 * modes + 1)
        or charges.shape != (panels, modes + 1)
    ):
        raise ValueError("inconsistent round field arrays")

    out = np.zeros((count, 6), dtype=np.complex128)
    cache = grids()
    axial = np.empty(WIDTH, dtype=np.complex128)
    basis = np.empty(WIDTH, dtype=np.float64)
    spans = np.empty((_STACK, 2), dtype=np.float64)
    depths = np.empty(_STACK, dtype=np.int64)
    for i in range(panels):
        panel = unpack(mesh[i])
        for p in range(count):
            _panel(
                panel,
                read(points[p]),
                a,
                k,
                modes,
                phase_nodes,
                rule,
                vectors[i],
                charges[i],
                out[p],
                cache,
                axial,
                basis,
                spans,
                depths,
            )
    return out.reshape(count, 2, 3)
