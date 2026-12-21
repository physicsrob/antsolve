"""Axisymmetric solid PEC with a prescribed tangential field on its side.

Reuse the field equation, basis integrals and absorbing coordinates of
the earlier open-sheet calculation. Remove all volume inside the PEC.
This makes a flat PEC disk at each tip and eliminates the inner trace.
"""

import numpy as np
from scipy import sparse

from experiments.physics.jacket.maxwell import (
    ETA,
    HALF,
    LENGTH,
    METAL,
    OUTER,
    WAVE,
    _axis,
    _graded,
)
from .sweep import EPS

THICK = OUTER - METAL
PROBES = {
    "metal": METAL,
    "quarter": METAL + THICK / 4,
    "middle": METAL + THICK / 2,
    "jacket": OUTER,
    "twice": 2 * OUTER,
}


def _tail(surface):
    # Match the one-sided grading and PML in the reference calculation.
    end = surface + 0.45 * WAVE
    step, edges = 12e-6, [surface]
    while edges[-1] + step < end:
        edges.append(edges[-1] + step)
        step = min(2.5 * step, 0.1 * WAVE)
    if end - edges[-1] < 0.3 * step:
        edges.pop()
    return np.r_[edges, np.linspace(end, end + 0.55 * WAVE, 10)]


def _interval(lo, hi):
    return _graded(lo, hi, 12e-6, 0.1 * WAVE, 2.5)[:-1]


def _linear(r, order):
    # P.T K P confines the radial field in the annulus to continuous
    # piecewise linears. The exterior and axial bases remain high order.
    left, right = np.searchsorted(r, [METAL, OUTER])
    count = (right - left) // order
    rows = np.arange(len(r))
    before, after = rows[:left], rows[right:]
    inside = rows[left:right]
    index, fraction = np.divmod(inside - left, order)
    index += left
    t = fraction / order
    matrix = sparse.coo_matrix(
        (
            np.r_[np.ones(len(before)), 1 - t, t, np.ones(len(after))],
            (
                np.r_[before, inside, inside, after],
                np.r_[before, index, index + 1, after - (right - left) + count],
            ),
        )
    ).tocsr()
    return matrix, np.r_[r[:left], r[left:right:order], r[right:]]


def _sample(r, degree, point):
    """Evaluate the same finite element polynomial at a fixed radius."""
    start = ((np.searchsorted(r, point) - 1) // degree) * degree
    indices = np.arange(start, start + degree + 1)
    basis = np.ones(degree + 1)
    for i, ii in enumerate(indices):
        others = np.delete(indices, i)
        basis[i] = np.prod((point - r[others]) / (r[ii] - r[others]))
    return indices, basis


class Solid:
    def __init__(self, span, degree, mode="exact", count=0):
        if mode == "linear":
            coating = np.linspace(METAL, OUTER, count + 1)[:-1]
        else:
            # For a mixed shell put its edges exactly on element faces.
            knots = [METAL, OUTER]
            if mode != "exact" and count > 1:
                edge = OUTER - THICK / count if mode == "outer" else METAL + THICK / count
                knots.insert(1, edge)
            coating = np.concatenate([_interval(a, b) for a, b in zip(knots, knots[1:])])
        re = np.r_[_interval(0, METAL), coating, _tail(OUTER)]
        ze = np.r_[_interval(0, span / 2), _interval(span / 2, HALF), _tail(HALF)]
        r, radial = _axis(re, degree, OUTER + 0.45 * WAVE, 0.55 * WAVE, 1.2 * WAVE)
        z, axial = _axis(ze, degree, HALF + 0.45 * WAVE, 0.55 * WAVE, 1.2 * WAVE)
        if mode == "linear":
            lift, r = _linear(r, degree)

        def member(active):
            kr, mr = radial(active, radial=True)
            if mode == "linear":
                kr, mr = (lift.T @ a @ lift for a in (kr, mr))
            return kr, mr

        # E_r = -const*d_z Q/(r epsilon_r) and E_z = const*d_r Q/(r epsilon_z).
        # For a 50/50 shell average inverse normal permittivity and
        # tangential permittivity. The physical radii stay unchanged.
        jacket = (re[:-1] >= METAL) & (re[1:] <= OUTER)
        inv_r = inv_z = np.where(jacket, 1 / EPS, 1.0)
        if mode in ("inner", "outer"):
            if count == 1:
                mix = jacket
            elif mode == "outer":
                mix = jacket & (re[:-1] >= edge)
            else:
                mix = jacket & (re[1:] <= edge)
            assert np.isclose(np.sum(np.diff(re)[mix]), THICK / count)
            inv_r = np.where(mix, (1 + 1 / EPS) / 2, inv_r)
            inv_z = np.where(mix, 2 / (1 + EPS), inv_z)

        k, m = 0, 0
        for below in (True, False):
            valid = (re[:-1] >= METAL) if below else np.ones(len(re) - 1, bool)
            along = ze[1:] <= HALF if below else ze[:-1] >= HALF
            kz, mz = axial(along)
            kr, mr = member(valid)
            cross = member(valid * inv_z)[0] if below else kr
            along_weight = member(valid * inv_r)[1] if below else mr
            k += sparse.kron(cross, mz, format="csr") + sparse.kron(along_weight, kz, format="csr")
            m += sparse.kron(mr, mz, format="csr")

        self.free = (r[:, None] > 0) & np.logical_or.outer(r >= METAL, z >= HALF)
        index = np.flatnonzero(self.free)
        self.k, self.m = (a[index, :][:, index].tocsc() for a in (k, m))
        self.load = axial(ze[1:] <= span / 2)[1].sum(axis=1).A1.real / span
        self.edge = np.searchsorted(z, span / 2)
        self.row = np.searchsorted(r, METAL)
        assert z[self.edge] == span / 2 and r[self.row] == METAL
        assert abs(self.load.sum() - 0.5) < 1e-14
        source = np.zeros(self.free.shape)
        source[self.row] = self.load
        self.port = source[self.free]
        sample = PROBES if mode == "exact" else {"metal": METAL}
        self.test = {name: _sample(r, degree, p) for name, p in sample.items()}

    def evaluate(self, ratio):
        """Return 2 pi r H_phi in mA for one peak volt, at each probe."""
        k = 2 * np.pi * ratio / LENGTH
        q = np.zeros(self.free.shape, complex)
        q[self.free] = sparse.linalg.spsolve(
            self.k - k * k * self.m, 2j * np.pi * k / ETA * self.port, permc_spec="MMD_AT_PLUS_A"
        )
        for name, (indices, basis) in self.test.items():
            samples = 1000 * (basis @ q[indices])
            avg = 2 * (self.load @ samples)
            if name == "metal":
                assert abs(avg - 2000 * (self.port @ q[self.free])) < 1e-9
            yield name, avg, samples[0], samples[self.edge]
