"""Independent axisymmetric TM Maxwell solution for a finite PEC tube.

Tensor-product continuous elements on a meridian, with duplicated traces at
the sheet and complex coordinate stretching outside the physical rectangle.
"""

from dataclasses import dataclass

import numpy as np
from scipy import sparse, special

from .annulus import LENGTH, METAL, OUTER

ETA = 376.73
HALF = LENGTH / 2
WAVE = LENGTH / 0.435


def _graded(lo, hi, small, limit, growth):
    """Grade towards both ends, imposing a maximum element length."""
    step = small
    points = [0]
    while points[-1] + step < (hi - lo) / 2:
        points.append(points[-1] + step)
        step = min(growth * step, limit)
    if 2 * points[-1] + 0.5 * step > hi - lo and len(points) > 1:
        points.pop()
    return np.r_[lo + np.array(points), hi - np.array(points[::-1])]


def _axis(edges, degree, start, width, depth):
    """One-dimensional Lagrange values and derivatives at Gauss points."""
    n = len(edges) - 1
    grid = np.linspace(-1.0, 1.0, degree + 1)
    local = np.arange(degree + 1) + degree * np.arange(n)[:, None]
    x, w = special.roots_legendre(degree + 4)
    basis = np.polynomial.Polynomial
    shape = []
    for i in range(degree + 1):
        p = basis.fromroots(np.delete(grid, i))
        shape.append(p / p(grid[i]))
    v = np.stack([p(x) for p in shape], axis=1)
    u = np.stack([p.deriv()(x) for p in shape], axis=1)
    half = np.diff(edges) / 2
    nodes = (edges[:-1, None] + (grid + 1) * half[:, None]).ravel()
    coord = np.empty(local.max() + 1)
    coord[local.ravel()] = nodes
    z = edges[:-1, None] + (x + 1) * half[:, None]
    s = np.maximum(z - start, 0) / width
    transformed = z - 1j * depth * s**3
    jac = half[:, None] * (1 - 3j * depth / width * s**2)

    def integrate(mask, radial=False, flux=False, poisson=False):
        weight = w * mask[:, None] / (transformed if radial else 1)
        if poisson:
            weight = w * mask[:, None] * transformed.real
        i = np.repeat(local, degree + 1, axis=1).ravel()
        j = np.tile(local, (1, degree + 1)).ravel()

        def matrix(values, weights, right=None):
            blocks = (values.T * weights[:, None, :]) @ (values if right is None else right)
            a = sparse.coo_matrix((blocks.ravel(), (i, j)), shape=(len(coord),) * 2)
            return a.tocsr()

        if flux:
            # Average the Poynting flux across a family of rectangular
            # contours. The window equals one on the physical sources,
            # and is zero before the complex stretch begins.
            a, b = start - 0.75 * WAVE * 0.45, start - 0.2 * WAVE * 0.45
            a, b = edges[np.searchsorted(edges, [a, b])]
            window = np.clip((b - z) / (b - a), 0, 1)
            slope = -1.0 / (b - a) * ((z > a) & (z < b))
            return matrix(v, weight * slope, u), matrix(v, weight * jac * window)
        return matrix(u, weight / jac), matrix(v, weight * jac)

    return coord, integrate


def _combine(kr, mr, kz, mz):
    return sparse.kron(kr, mz, format="csr") + sparse.kron(mr, kz, format="csr")


@dataclass
class Axisymmetric:
    """Galerkin matrices in metres, for q=2 pi r H_phi and peak 1 V."""

    stiffness: sparse.spmatrix
    mass: sparse.spmatrix
    jacket: sparse.spmatrix
    port: np.ndarray
    flux: sparse.spmatrix | None

    @classmethod
    def build(cls, gap, *, degree=2, scale=1, strip=False, extend=False, pml=1.0, tip_strip=0.0):
        if not 0 < gap < LENGTH:
            raise ValueError("drive span must be inside the tube")
        start = WAVE * 0.45 * pml
        width = WAVE * 0.55 * pml
        depth = WAVE * 1.2 * pml
        smallest = 12e-6 / scale**2
        coarse = WAVE / (10 * scale)

        def graded(a, b):
            return _graded(a, b, smallest, coarse, 1 + 1.5 / scale)

        def exterior(a):
            # One-sided grading towards metal. The outermost PML spans
            # resolve both the smoothly growing attenuation and the phase.
            edges = [a]
            h = smallest
            while edges[-1] + h < a + start:
                edges.append(edges[-1] + h)
                h = min((1 + 1.5 / scale) * h, coarse)
            if a + start - edges[-1] < 0.3 * h:
                edges.pop()
            return np.r_[edges, a + start + np.linspace(0, width, int(9 * scale) + 1)]

        re = np.r_[graded(0, METAL)[:-1], graded(METAL, OUTER)[:-1], exterior(OUTER)]
        active = HALF - tip_strip
        if not gap / 2 < active <= HALF or (tip_strip and extend) or pml < 1:
            raise ValueError("invalid jacket or stretch")
        cap = graded(active, HALF)[:-1] if tip_strip else np.empty(0)
        ze = np.r_[graded(0, gap / 2)[:-1], graded(gap / 2, active)[:-1], cap, exterior(HALF)]
        r, radial = _axis(re, degree, OUTER + start, width, depth)
        z, axial = _axis(ze, degree, HALF + start, width, depth)

        # Duplicate the r=a trace in the discretization, and tie it back
        # together above the metal. q vanishes on the axis.
        cut = int(np.searchsorted(r, METAL))
        tip = int(np.searchsorted(z, HALF))
        assert r[cut] == METAL and z[tip] == HALF
        nr, nz = len(r), len(z)
        indices = np.arange(nr * nz).reshape(nr, nz)
        outside = indices[cut].copy()
        outside[:tip] = nr * nz + np.arange(tip)
        ndof = nr * nz + tip
        core = re[1:] <= METAL
        kz, mz = axial(np.ones_like(ze[1:]))
        zmask = np.ones_like(ze[1:], bool) if extend else ze[1:] <= active
        if strip:
            zmask &= ze[:-1] >= gap / 2
        material = (re[:-1] >= METAL) & (re[1:] <= OUTER)
        kcoat, mcoat = axial(zmask)

        def scatter(matrix, side):
            idx = indices.copy()
            if side == "out":
                idx[cut] = outside
            idx = idx.ravel()
            co = matrix.tocoo()
            full = sparse.coo_matrix(
                (co.data, (idx[co.row], idx[co.col])), shape=(ndof, ndof)
            ).tocsr()
            return full[nz:, nz:]

        stiffness, mass = 0, 0
        for active, side in ((core, "in"), (~core, "out")):
            kr, mr = radial(active, radial=True)
            stiffness += scatter(_combine(kr, mr, kz, mz), side)
            mass += scatter(sparse.kron(mr, mz, format="csr"), side)
        jacket = scatter(_combine(*radial(material, radial=True), kcoat, mcoat), "out")

        drive = axial(ze[1:] <= gap / 2)[1].sum(axis=1).A1.real / gap
        port = np.zeros(ndof)
        port[outside] += drive
        port[indices[cut]] -= drive
        flux = None
        if not extend:
            # The flux window lies in vacuum for a finite jacket.
            flux = 0
            gz, wz = axial(np.ones_like(ze[1:]), flux=True)
            for mask, side in ((core, "in"), (~core, "out")):
                gr, wr = radial(mask, radial=True, flux=True)
                flux += scatter(_combine(gr, wr, gz, wz), side)
        return cls(stiffness, mass, jacket, port[nz:], flux)

    def solve(self, ratio, eps):
        k = 2 * np.pi * ratio / LENGTH
        factor = 2j * np.pi * k / ETA
        system = self.stiffness + (1 / eps - 1) * self.jacket - k**2 * self.mass
        q = sparse.linalg.spsolve(system.tocsc(), factor * self.port, permc_spec="MMD_AT_PLUS_A")
        y = 2 * (self.port @ q)
        fields = self.jacket @ q
        slope = 2 * (q @ fields) / (factor * eps**2)
        heat = (-eps.imag / abs(eps) ** 2) * (q.conj() @ fields).real / factor.imag
        radiated = None if self.flux is None else (q.conj() @ (self.flux @ q) / factor).real
        return y, slope, heat, radiated


def step_poisson(h, d, eps, degree=2, far=80, cuts=16):
    """Resolve an actual jacket end for the triangular-current charge pair.

    Potential in 2*pi*epsilon0 units, with a=1. Ground the distant outer
    boundary. A natural axis condition permits finite potential at r=0.
    """
    step = h / cuts
    radius = np.r_[
        _graded(0, 1, step, 1, 1.9)[:-1],
        _graded(1, d, step, 2, 1.9)[:-1],
        _graded(d, far, 0.8, far / 4, 1.9),
    ]
    half = np.r_[
        _graded(0, h, step, h, 1.9)[:-1],
        _graded(h, far, step, far / 4, 1.9),
    ]
    axial = np.r_[-half[:0:-1], half]
    r, radial = _axis(radius, degree, far, 1, 0)
    z, along = _axis(axial, degree, far, 1, 0)
    k, m = radial(np.ones_like(radius[1:]), poisson=True)
    base = _combine(k, m, *along(np.ones_like(axial[1:]))).real
    inside = (radius[:-1] >= 1) & (radius[1:] <= d)
    kd, md = radial(inside, poisson=True)
    left = _combine(kd, md, *along(axial[1:] <= 0)).real
    right = _combine(kd, md, *along(axial[:-1] >= 0)).real
    load = np.zeros((len(r), len(z)))
    q = np.where((axial[:-1] >= -h) & (axial[1:] <= h), -np.sign(axial[:-1] + axial[1:]), 0)
    load[np.searchsorted(r, 1)] = along(q)[1].sum(axis=1).A1.real / h
    free = np.arange(load.size).reshape(load.shape)[:-1, 1:-1].ravel()
    load = load.ravel()[free]

    def energy(system):
        u = sparse.linalg.spsolve(
            system[free, :][:, free].tocsc(), load, permc_spec="MMD_AT_PLUS_A"
        )
        return load @ u

    return dict(
        bare_fem=energy(base),
        uniform_fem=energy(base + (eps - 1) * (left + right)),
        step_fem=energy(base + (eps - 1) * left),
    )
