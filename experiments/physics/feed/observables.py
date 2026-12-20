"""Independent integrations for radiated power and first-order dielectric loading."""

from math import pi

import numpy as np
from scipy import sparse
from scipy.special import j0, j1, roots_legendre

from .meridian import ETA, HALF, _values
from .source import jinc


def _gauss(edges, n, tangencies=False):
    x, w = roots_legendre(n)
    x, w = (x + 1) / 2, w / 2
    if tangencies:
        # Quadratic grading at either end of each interval.
        x, w = np.sin(pi * x / 2) ** 2, w * pi / 2 * np.sin(pi * x)
    h = np.diff(edges)[:, None]
    return (edges[:-1, None] + h * x).ravel(), (h * w).ravel()


def _cut(edges, lo, hi):
    return np.r_[lo, edges[(lo < edges) & (edges < hi)], hi]


def _interpolate(axis, x, diff=False):
    i = np.searchsorted(axis.edges, x) - 1
    width = np.diff(axis.edges)[i]
    t = (x - axis.edges[i]) / width
    values = _values(axis.p, False, t)[int(diff)]
    if axis.power == -1 and axis.edges[0] == 0:
        values[i == 0] = _values(axis.p, True, t[i == 0])[int(diff)]
    if diff:
        values /= width[:, None]
    return sparse.csr_matrix(
        (values.ravel(), axis.index[i].ravel(), np.arange(len(x) + 1) * (axis.p + 1)),
        shape=(len(x), axis.size),
    )


def _partials(result, r, z):
    u = result.h[result.outer.ids]

    def field(dr, dz):
        return (_interpolate(result.outer.r, r, dr) @ u) @ _interpolate(result.outer.z, z, dz).T

    return field(True, False), field(False, True)


def radiation(result, n=18):
    """Integrate the far field of metal, source and polarization currents."""
    if result.kind == "disks":
        raise ValueError("radiation integral uses the dipole tip positions")
    mu, w = _gauss(np.array([0, 1]), n)
    sine = np.sqrt(1 - mu**2)
    k = result.k

    def waves(r, z, jr, jz):
        phase = k * np.outer(mu, z)
        bessel = k * np.outer(sine, r)
        # Even axial currents and odd radial currents at negative z.
        return -2 * (
            sine * ((j0(bessel) * np.cos(phase)) @ jz) + mu * ((j1(bessel) * np.sin(phase)) @ jr)
        )

    outer, inner, top = result.outer, result.inner, result.top
    h = result.h
    start = result.gap / 2 if result.kind == "rods" else 0
    z, dz = _gauss(_cut(outer.z.edges, start, HALF), 8)
    r, dr = _gauss(inner.r.edges, 8)
    side = _interpolate(outer.z, z) @ h[outer.ids[0]]
    tip = -_interpolate(top.r, r) @ h[top.ids[:, 0]]
    if result.kind == "rods":
        face = _interpolate(inner.r, r) @ h[inner.ids[:, -1]]
        wave = waves(r, start, dr * face, np.zeros_like(r))
        # Integrate the uniform volume source analytically.
        wave -= (
            sine
            * jinc(k * result.b * sine)
            * np.sinc(k * start * mu / pi)
            * result.gap
            * result.c
            / (2 * pi)
        )
    else:
        wave = 0
        side -= _interpolate(inner.z, z) @ h[inner.ids[-1]]
        tip += _interpolate(inner.r, r) @ h[inner.ids[:, -1]]
    wave += waves(1, z, np.zeros_like(z), dz * side)
    wave += waves(r, HALF, dr * tip, np.zeros_like(r))
    if result.eps != 1:
        r, dr = _gauss(_cut(outer.r.edges, 1.05, 1.5), 6)
        z, dz = _gauss(_cut(outer.z.edges, 0, 2), 6)
        hr, hz = _partials(result, r, z)
        weights = np.outer(dr, dz) * (1 - 1 / result.eps)
        wave += waves(
            np.repeat(r, len(z)),
            np.tile(z, len(r)),
            (-hz * weights).ravel(),
            (hr * weights).ravel(),
        )
    return 2 * pi / ETA * (w @ abs(k**2 / 2 * wave) ** 2)


# center x, y, z and side length in rod radii
NOMINAL = (-75, 25, 155, 80)
NEAR = (-1.28, 0, 0, 0.4)


def cube(result, location=NOMINAL, n=10):
    """dC/dchi and its x-derivative, in epsilon_0 a and epsilon_0."""
    if result.eps != 1:
        raise ValueError("cube slopes assume air with no collar")
    x, y, z, d = location
    lo, hi = -x - d / 2, -x + d / 2
    ys = np.array([d / 2 - y, d / 2 + y])
    assert lo > 1 and min(ys) > 0 and (z >= d / 2 or z == 0)
    outer = result.outer
    zz, dz = _gauss(_cut(outer.z.edges, max(0, z - d / 2), z + d / 2), n)
    if z == 0:
        dz *= 2

    def field_product(r):
        hr, hz = _partials(result, r, zz)
        return ((hr**2 + hz**2) @ dz) / r**2

    # Azimuthal coverage of the square at each radius.
    corners = np.hypot(ys[:, None], [lo, hi]).ravel()
    knots = _cut(outer.r.edges, lo, corners.max())
    r, w = _gauss(np.unique(np.r_[knots, hi, corners]), n, True)
    lower = np.arccos(np.minimum(hi / r, 1))
    upper = np.minimum(np.arccos(lo / r), np.arcsin(np.minimum(ys[:, None] / r, 1)))
    angle = np.maximum(0, upper - lower).sum(0)
    slope = (w * r * angle) @ field_product(r)

    def face(a):
        rho = _cut(outer.r.edges, a, np.hypot(a, ys.max()))
        cuts = np.sqrt(np.maximum(0, rho**2 - a**2))
        t, w = _gauss(np.unique(np.r_[cuts[:-1], ys]), n)
        return (w * (1.0 + (t < ys.min()))) @ field_product(np.hypot(a, t))

    return slope, face(lo) - face(hi)


def gap_derivative(result):
    """dc/d(g/a) at fixed tip positions by differentiating the field energy."""
    g = result.gap
    if g >= 4 or result.kind == "disks":
        raise ValueError("the affine gap motion must stop before z/a=2")
    response = 0
    for block in (result.outer, result.inner):
        u = result.h[block.ids]
        for lo, hi, strain in ((0, g / 2, 1 / g), (g / 2, 2, -1 / (4 - g))):
            kz, mz = block.z.forms(lo, hi)
            for mask, delta in [(False, 1), (True, 1 / result.eps - 1)]:
                if mask and (block is result.inner or not delta):
                    continue
                kr, mr = block.r.forms(1.05, 1.5) if mask else block.r.forms()
                # dz picks up the strain. Each z derivative loses one.
                term = delta * ((kr @ u) @ mz.T - (mr @ u) @ kz.T)
                if not mask:
                    term -= result.k**2 * ((mr @ u) @ mz.T)
                response += strain * np.sum(u * term)
    if result.kind == "rods":
        port = result.c / (2 * pi)
        # d' = d/g and F' = F/g. Use d^T h = F*port - 1/2.
        response += port / g - port**2 / result.b**2
    return -4 * pi * response
