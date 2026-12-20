"""Independent TM and electrostatic potential solves. Coordinates in rod radii."""

from dataclasses import dataclass
from functools import lru_cache
from math import pi

import numpy as np
from numpy.polynomial import Polynomial
from scipy import sparse
from scipy.special import roots_legendre

A = 0.001
HALF = 250.0
ETA = 376.73
SPEED = 299.8e6
EPS = 1 / (SPEED * ETA)


@dataclass(frozen=True)
class Mesh:
    degree: int = 3
    rim: float = 0.001
    growth: float = 2.5
    far: float = 1.0

    def edges(self, left, right, h, limit):
        """Geometric progression starting at the left or right edge."""
        sign = np.sign(right - left)
        v = [left]
        while abs(right - v[-1]) > 1.35 * h:
            v.append(v[-1] + sign * h)
            h = min(h * self.growth, limit)
        v.append(right)
        return np.array(v if sign > 0 else v[::-1])


@lru_cache(None)
def _basis(p, axis):
    """Lagrange polynomials. Enforce zero slope for H times r on the axis."""
    x = np.arange(p + 1) / p
    bubble = Polynomial.fromroots(x)
    polynomials = []
    for i in range(p + 1):
        v = Polynomial.fromroots(np.delete(x, i))
        v /= v(x[i])
        if axis:
            v -= bubble * (v.deriv()(0) / bubble.deriv()(0))
        polynomials.append(v)
    return polynomials


def _values(p, axis, x):
    polynomials = _basis(p, axis)
    v = np.array([f(x) for f in polynomials]).T
    d = np.array([f.deriv()(x) for f in polynomials]).T
    return v, d


class Line:
    """One coordinate of a tensor grid, including any absorbing layer."""

    def __init__(self, edges, p, power=0, depth=0):
        self.edges, self.p, self.power = edges, p, power
        self.index = np.arange(p + 1) + p * np.arange(len(edges) - 1)[:, None]
        self.size = self.index.max() + 1
        x, w = roots_legendre(p + 4)
        x, w = (1 + x) / 2, w / 2
        shape = (len(edges) - 1, len(x), p + 1)
        v, d = (np.broadcast_to(q, shape).copy() for q in _values(p, False, x))
        if edges[0] == 0 and power == -1:
            v[0], d[0] = _values(p, True, x)
        width = np.diff(edges)[:, None]
        coord = edges[:-1, None] + x * width
        jac = width
        if depth:
            # Cubic coordinate stretch in the outermost cells.
            start = edges[-1] - depth / 2
            t = np.maximum((coord - start) * 2 / depth, 0)
            coord = coord - 1j * depth * t**3
            jac = width * (1 - 6j * t**2)
        weight = w * coord**power
        self.blocks = (
            d.swapaxes(1, 2) @ ((weight / jac)[:, :, None] * d),
            v.swapaxes(1, 2) @ ((weight * jac)[:, :, None] * v),
        )

    def at(self, x):
        i = np.searchsorted(self.edges, x)
        assert self.edges[i] == x
        return self.p * i

    def forms(self, lo=-np.inf, hi=np.inf):
        cells = (self.edges[:-1] >= lo) & (self.edges[1:] <= hi)
        pos = self.index[cells]
        row = np.repeat(pos, self.p + 1, axis=1).ravel()
        col = np.tile(pos, (1, self.p + 1)).ravel()
        return tuple(
            sparse.coo_matrix((a[cells].ravel(), (row, col)), shape=(self.size,) * 2).tocsr()
            for a in self.blocks
        )


@dataclass
class Block:
    r: Line
    z: Line
    ids: np.ndarray

    def forms(self, mask=False):
        kr, mr = self.r.forms(1.05, 1.5) if mask else self.r.forms()
        kz, mz = self.z.forms(0, 2) if mask else self.z.forms()
        k = sparse.kron(kr, mz, format="csr") + sparse.kron(mr, kz, format="csr")
        return k, sparse.kron(mr, mz, format="csr")


@dataclass
class Result:
    # unit is epsilon_0 a for the complex ratio C=Y/(j omega)
    c: complex
    k: float
    h: np.ndarray
    outer: Block
    inner: Block
    top: Block
    kind: str
    gap: float
    b: float
    eps: complex
    slope: complex
    heat: float

    @property
    def y(self):
        return 1j * self.k / ETA * self.c


def solve(gap, kind="rods", mhz=0, *, b=0.5, eps=1.0, mesh=Mesh(), potential=False, base_gap=None):
    """Solve for h=eta r H_phi/(j k a V) or the electrostatic voltage."""
    if kind not in {"rods", "disks", "span", "open"} or not (0 < gap < 2 * HALF and 0 < b < 1):
        raise ValueError("expected a positive gap and a source inside the disks")
    if potential and (mhz or kind == "open"):
        raise ValueError("potential comparison needs static closed rods, disks or a capped span")
    rods = kind in {"rods", "disks"}
    k = 2 * pi * mhz * 1e6 * A / SPEED
    end = gap / 2 if kind == "disks" else HALF
    rim, p = mesh.rim, mesh.degree
    reach = (2 * pi / k if k else max(1, end) * 80) * mesh.far
    width = 2 * pi / (14 * k) if k else reach
    depth = 1.4 * reach if k else 0

    def tail(a, step):
        far = mesh.edges(a, a + 0.55 * reach, step, width)
        if depth:
            far = np.r_[far, far[-1] + np.linspace(0, depth / 2, round(12 * mesh.far) + 1)[1:]]
        return far

    def both(a, b, h1, h2):
        mid = (a + b) / 2
        return np.r_[mesh.edges(a, mid, h1, width)[:-1], mesh.edges(b, mid, h2, width)]

    # Retain the same tensor grid for the air and dielectric calculations.
    load_step = min(0.006, 5 * rim)
    ri = np.r_[0, mesh.edges(1, b, rim, width)]
    ro = np.r_[
        both(1, 1.05, rim, load_step)[:-1],
        both(1.05, 1.5, load_step, load_step)[:-1],
        tail(1.5, load_step),
    ]
    base = gap if base_gap is None else base_gap
    breaks = sorted(set((base / 2, 2.0, end)))
    ze = mesh.edges(breaks[0], 0, rim, width)
    for lo, hi in zip(breaks, breaks[1:]):
        ze = np.r_[ze[:-1], both(lo, hi, rim, rim)]
    ze = np.r_[ze[:-1], tail(breaks[-1], rim)]
    if base_gap is not None:
        if max(gap, base) >= 4 or kind == "disks":
            raise ValueError("fixed-grid displacement needs rods or span with g/a<4")
        ze = np.interp(ze, [0, base / 2, 2, ze[-1]], [0, gap / 2, 2, ze[-1]])
    power = 1 if potential else -1
    outer = Block(Line(ro, p, power, depth), Line(ze, p, depth=depth), None)
    outer.ids = np.arange(outer.r.size * outer.z.size).reshape(outer.r.size, -1)
    i = outer.z.at(gap / 2)
    j = outer.z.at(end)
    inner = Block(Line(ri, p, power), Line(ze[: (i if rods else j) // p + 1], p), None)
    top = Block(inner.r, Line(ze[j // p :], p, depth=depth), None)

    # Duplicate traces across a sheet and identify only the connected air.
    n = outer.ids.size
    for part in (inner, top):
        part.ids = np.arange(n, n + part.r.size * part.z.size).reshape(part.r.size, -1)
        if part is top:
            part.ids[-1] = outer.ids[0, j:]
        elif rods:
            part.ids[-1] = outer.ids[0, : i + 1]
        else:
            n += part.z.size
        n += part.ids.size - part.z.size
    if kind == "open":
        inner.ids[:, -1] = top.ids[:, 0]

    def scatter(part, local):
        loc = local.tocoo()
        ids = part.ids.ravel()
        return sparse.coo_matrix((loc.data, (ids[loc.row], ids[loc.col])), shape=(n, n)).tocsr()

    matrix = 0
    for part in (outer, inner, top):
        stiff, mass = part.forms()
        matrix += scatter(part, stiff - k**2 * mass)
    load = scatter(outer, outer.forms(mask=True)[0])
    matrix += (eps ** (1 if potential else -1) - 1) * load
    free = matrix.diagonal() != 0
    drive = np.zeros(n)
    wz = outer.z.forms(0, gap / 2)[1].sum(axis=1).A1.real
    if potential:
        free[outer.ids[:, 0]] = False
        free[inner.ids[:, 0]] = False
        for nodes in (inner.ids[:, -1], top.ids[:, 0], outer.ids[0, i : j + 1]):
            free[nodes] = False
            drive[nodes] = 0.5
        if not rods:
            free[inner.ids[-1, i:]] = False
            drive[inner.ids[-1, i:]] = 0.5
            coords = (ze[:-1, None] + np.arange(p) / p * np.diff(ze)[:, None]).ravel()[:i]
            for nodes in (outer.ids[0, :i], inner.ids[-1, :i]):
                free[nodes] = False
                drive[nodes] = coords / gap
        # Ground the artificial outer boundary.
        for nodes in (outer.ids[-1], outer.ids[:, -1], top.ids[:, -1]):
            free[nodes] = False
        rhs = -(matrix @ drive)
    else:
        free[inner.ids[0]] = free[top.ids[0]] = False
        if rods:
            drive[inner.ids[inner.r.at(b)]] = (2 / b**2) * wz[: i + 1]
        else:
            drive[outer.ids[0]] = wz / gap
            drive[inner.ids[-1]] = -wz[: j + 1] / gap
        rhs = drive
    sub = matrix[free, :][:, free].tocsc()
    u = np.zeros(n, dtype=matrix.dtype)
    u[free] = sparse.linalg.spsolve(sub, rhs[free], permc_spec="MMD_AT_PLUS_A")
    if potential:
        u += drive
        return 4 * pi * (u @ (matrix @ u))
    if rods:
        port = 0.5 / (gap / b**2 - drive @ u)
        u *= port
    else:
        port = 2 * (drive @ u)
    c = 2 * pi * port
    field_energy = load @ u
    slope = 4 * pi * (u @ field_energy) / eps**2
    heat = -2 * pi * k / ETA * (eps.imag / abs(eps) ** 2) * (u.conj() @ field_energy).real
    return Result(c, k, u, outer, inner, top, kind, gap, b, eps, slope, heat)
