"""Physical-space reactions from a global open-cylinder basis onto swept panels.

Only for the separated doublet and passive vertical support in protocol.md.
Integrate entire support modes before sampling a doublet panel. No touching
or self kernels enter this interaction.
"""

from dataclasses import dataclass
from math import pi

import numpy as np
from scipy import fft, sparse
from scipy.special import roots_legendre

from experiments.bends import fields, surface

from .mast import CENTER_Z, HALF, K, KAPPA, RADIUS, RHO, axis
from .tables import ETA


@dataclass(frozen=True)
class Rule:
    axial: int = 10  # Gauss order per wire interval
    around: int = 10  # wire ring samples
    radial: int = 9  # half of the azimuthal rule about the support
    decay: int = 24  # target exponent for the closest axial alias
    ratio: float = 3.0  # maximum wire interval in local clearances


def samples(tube, gap, rule):
    """Yield wire locations on subintervals shortened near the support."""
    i = np.arange(tube.n)
    start = np.zeros(len(i))
    length = np.ones(len(i))
    x, w = roots_legendre(rule.axial)
    phi = np.arange(rule.around) * 2 * pi / rule.around
    while len(i):
        mid = tube.frame(i, start + length / 2)[0]
        r = np.hypot(mid[:, 0], mid[:, 1] - axis(gap)) - RADIUS
        z = np.maximum(abs(mid[:, 2] - CENTER_Z) - HALF, 0.0)
        clearance = np.hypot(r, z) - tube.a
        if (clearance <= 0).any():
            raise ValueError("support too close to the wire")
        split = tube.length[i] * length > rule.ratio * clearance
        kept = ~split
        j = i[kept]
        u = start[kept, None] + 0.5 * length[kept, None] * (1 + x)
        weight = (tube.length[j] * length[kept])[:, None] * w / (2 * rule.around)
        size = rule.axial * rule.around
        for a in range(0, len(j), max(1, 1536 // size)):
            sl = slice(a, a + max(1, 1536 // size))
            yield (
                np.repeat(j[sl], size),
                np.repeat(u[sl].ravel(), rule.around),
                np.tile(phi, u[sl].size),
                np.repeat(weight[sl].ravel(), rule.around),
            )
        i = np.repeat(i[split], 2)
        length = np.repeat(length[split] / 2, 2)
        start = np.repeat(start[split], 2)
        start[1::2] += length[1::2]


def tests(tube, order, maps, i, u, phi, weight):
    """Weighted maps for J_x, J_y, J_z and div(J)/k at each physical sample."""
    v, d = maps
    c, t, e, f = tube.frame(i, u)
    cs, sn = np.cos(phi)[:, None], np.sin(phi)[:, None]
    radial, hoop = cs * e + sn * f, cs * f - sn * e
    metric = 1 - tube.a * np.sum(tube.curvature[i] * np.hstack((cs, sn)), axis=1)
    b = fields.modes(phi, order) * weight[:, None]
    left = (1 - u[:, None]) * b
    right = u[:, None] * b
    bubble = 4 * u[:, None] * left[:, :1]

    def project(values, matrix):
        width = values.shape[1]
        indices = i[:, None] * width + np.arange(width)
        rows = np.arange(len(i) + 1) * width
        local = sparse.csr_matrix(
            (values.ravel(), indices.ravel(), rows), shape=(len(i), matrix.shape[0])
        )
        return (local @ matrix).T.tocsr()

    columns = []
    for j in range(3):
        z = (metric * t[:, j])[:, None]
        cols = np.hstack((z * left, z * right, hoop[:, j, None] * b, z * bubble))
        columns.append(project(cols, v))
    scalar = np.hstack((b, (1 - 2 * u[:, None]) * b[:, :1]))
    return c + tube.a * radial, (*columns, project(scalar, d))


def _moments(mast, points, gap, rule, derivative):
    """Cosine transforms in theta, z=8+6 cos(theta), and in relative azimuth."""
    x, y, z = points.T
    y = y - axis(gap)
    r = np.hypot(x, y)
    if np.any(r <= RADIUS):
        raise ValueError("observations must lie outside the cylindrical radius")
    psi = np.arctan2(y, x)
    z = z - CENTER_Z

    # Distance of the nearest possible Green singularity from the theta axis.
    # Midpoint cosine aliasing for order n starts at 2*count-n.
    strip = np.abs(np.arccos((z + 1j * (r - RADIUS)) / HALF).imag)
    width = mast.axial + 2
    target = np.maximum(width, (width + rule.decay / strip) / 2)
    counts = 2 ** np.ceil(np.log2(target)).astype(int)
    counts = np.where(3 * counts / 4 >= target, 3 * counts // 4, counts)
    delta = pi * (np.arange(rule.radial) + 0.5) / rule.radial
    cos = np.cos(delta)
    orders = np.arange(mast.angular + 2)
    transform = np.cos(np.outer(delta, orders)) / rule.radial
    shape = (len(points), len(orders), width)
    out = np.empty(shape, complex)
    if derivative:
        dy = np.empty_like(out)

    for count in np.unique(counts):
        ids = np.flatnonzero(counts == count)
        step = max(1, 300_000 // (rule.radial * count))
        heights = HALF * np.cos(pi * (np.arange(count) + 0.5) / count)
        for start in range(0, len(ids), step):
            ix = ids[start : start + step]
            rho = r[ix, None, None]
            radial2 = (rho - RADIUS) ** 2 + (2 * RADIUS) * rho * (1 - cos)
            distance = np.sqrt((z[ix, None, None] - heights[:, None]) ** 2 + radial2)
            g = np.exp(-1j * K * distance) / (4 * pi * distance)

            def convert(kernel):
                h = fft.dct(kernel @ transform, type=2, axis=1, overwrite_x=True)
                return (pi / (2 * count)) * h[:, :width, :].transpose(0, 2, 1)

            out[ix] = convert(g)
            if derivative:
                # The support moves in +y. Differentiate r first at fixed psi.
                gr = -g * (1 + 1j * K * distance) / distance**2
                dy[ix] = convert(gr * ((RADIUS * cos - rho) * np.sin(psi[ix, None, None])))
    phase = np.outer(psi, orders)
    cs, sn = np.cos(phase)[..., None], np.sin(phase)[..., None]
    yield out * cs, out * sn
    if derivative:
        # Rotation of the plane containing this observation and the support axis.
        du = -orders[None, :, None] * (np.cos(psi) / r)[:, None, None]
        yield dy * cs - out * sn * du, dy * sn + out * cs * du


def _reduce(mast, maps, cs, sn, out):
    """Recover support axial, hoop and charge reactions in both angular phases."""
    dx, dy, dz, div = maps
    p = cs.shape[0]
    j = np.arange(mast.width)
    m = (j + 1) // 2
    cosine = (j % 2 == 1)[None, :, None]
    a = np.where(cosine, cs[:, m], sn[:, m])
    a[:, 0] = cs[:, 0]
    # Products of the tangential (-sin,cos) direction and the angular
    # primitive sin(m phi) or -cos(m phi). The mean hoop is independent.
    hx = 0.5 * np.where(cosine, cs[:, m + 1] - cs[:, m - 1], sn[:, m + 1] - sn[:, m - 1])
    hy = 0.5 * np.where(cosine, sn[:, m + 1] + sn[:, m - 1], -cs[:, m + 1] - cs[:, m - 1])
    hx[:, 0], hy[:, 0] = -sn[:, 1], cs[:, 1]

    def integrate(matrix, field):
        return (matrix @ field.reshape(p, -1)).reshape(matrix.shape[0], mast.width, -1)

    # sin(theta) sin(n theta)/n from the current and surface measure.
    u = integrate(dz, a[:, :, :-2] - a[:, :, 2:]) * (HALF / 2) / np.arange(1, mast.axial + 1)
    # The f'_n=-cos(n theta)/sin(theta) factor cancels the surface measure.
    h = -HALF * (integrate(dx, hx[:, :, :-1]) + integrate(dy, hy[:, :, :-1]))
    d = (HALF / KAPPA) * integrate(div, a[:, :, :-1])
    u[:, 0] += d[:, 0, 1:]
    d[:, 0] = h[:, 0]
    h[:, 1:] *= (RHO / m[1:])[None, :, None]
    u[:, 1:] -= h[:, 1:, 1:]
    d[:, 1:] += h[:, 1:]
    end = mast.width * mast.axial
    out[:, :end] += u.reshape(len(out), -1)
    out[:, end:] += d.reshape(len(out), -1)


def mutual(tube, m, mast, gap, *, rule=Rule(), derivative=True):
    """Return support rows by wire columns and optionally the +y derivative."""
    maps = surface._maps(tube, m, True)
    if abs(tube.k - K) > 1e-13:
        raise ValueError("frequency does not match the support")
    out = np.zeros((1 + int(derivative), maps[0].shape[1], mast.size), complex)
    for points in samples(tube, gap, rule):
        xyz, tests_here = tests(tube, m, maps, *points)
        for i, (cs, sn) in enumerate(_moments(mast, xyz, gap, rule, derivative)):
            _reduce(mast, tests_here, cs, sn, out[i])
    out *= 1j * ETA * K
    return tuple(x.T for x in out)
