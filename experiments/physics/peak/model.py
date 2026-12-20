"""PMCHWT transmission and coupled impedance at the chosen Fig. 6 frequency."""

from dataclasses import dataclass
from functools import cached_property

import numpy as np
from numpy.polynomial.legendre import legder, legmul
from scipy import linalg

from ..ilic.wire import geometry
from .gauss import axis, contour, integrate, sample
from .surface import Basis, DIV, parity

WIRE = geometry(10 + 26 * 590 / 60)
ETA = 376.73
K = WIRE.k
DEGREE = 6


def product(matrices, weights):
    """Weighted sum of a tensor product of three projected Gaussians."""
    dimensions = np.array([a.shape[1:] for a in matrices])
    order = np.argsort(-np.prod(dimensions, axis=1))
    x, y, z = (matrices[d].reshape(len(weights), -1) for d in order)
    result = (x.T * weights) @ (y[:, :, None] * z[:, None, :]).reshape(len(weights), -1)
    inverse = np.argsort(order) * 2
    return (
        result.reshape(*dimensions[order].ravel())
        .transpose(*inverse, *(inverse + 1))
        .reshape(np.prod(dimensions[:, 0]), np.prod(dimensions[:, 1]))
    )


def gradient(a, b):
    """For a dot (grad G cross b), return derivative axis and orientation."""
    if DIV in (a, b) or a == b:
        return None, 0
    return 3 - a - b, (1 if (a - b) % 3 == 1 else -1)


def assemble(j, m, blocks, w, eps):
    n = j.n + m.n
    d = np.zeros((n, n), complex)

    def get(a, b, source, deriv=None):
        terms = []
        for i, (r, s) in enumerate(zip(a.ids, b.ids)):
            data = blocks[i][int(i == deriv)]
            if i > 0:
                data = data[0] + parity(b.component, source, i) * data[1]
            else:
                data = data[0]
            terms.append(data[:, r[:, None], s])
        raw = product(terms, w)
        return a.local.T @ (raw @ b.local)

    # Keep each quarter-domain test on its own side. Sum the four images
    # on the source side. For curls reflect the source before differentiating.
    for magnetic, basis, dest in ((False, j, d[: j.n, : j.n]), (True, m, d[j.n :, j.n :])):
        for r, a in enumerate(basis.pieces):
            for s, b in enumerate(basis.pieces[: r + 1]):
                if a.component != b.component:
                    continue
                fac = 1j * K * (eps if magnetic else 1.0)
                if a.component == DIV:
                    fac *= -1 / (K * K * eps)
                local = fac * get(a, b, magnetic)
                dest[np.ix_(a.dofs, b.dofs)] += local
                if r != s:
                    dest[np.ix_(b.dofs, a.dofs)] += local.T
    for a in j.pieces:
        for b in m.pieces:
            deriv, orient = gradient(a.component, b.component)
            if orient:
                d[np.ix_(a.dofs, b.dofs + j.n)] += orient * get(a, b, True, deriv)
    d[j.n :, : j.n] = -d[: j.n, j.n :].T
    return d


def arms(degree=DEGREE):
    """Expand each positive-length p6 wire function in local Legendre modes."""
    return np.stack(
        [np.pad(legmul([0.5, -0.5], x), (0, degree - i - 1)) for i, x in enumerate(np.eye(degree))],
        axis=1,
    )


def wire_field(j, m, grid, p, t, w, count, around):
    """Direct Gaussian projection of the wire and charge onto the cube face tests."""
    phi = 2 * np.pi * np.arange(around) / around
    x, y, z = grid
    xg = sample(t, x, p, WIRE.radius_m * np.cos(phi), count)
    yg = sample(t, y, p, WIRE.radius_m * np.sin(phi), count)

    def axial(sign):
        u = np.array([0.0, WIRE.half_length_m])
        interior = integrate(t, z, u, p, DEGREE, sign, count)[0]
        edge = sample(t, u, DEGREE, sign * z[[0, -1]], count)[0, :, :-2, :]
        return np.concatenate((interior, edge.swapaxes(-1, -2)), axis=1)

    plus, minus = axial(+1), axial(-1)
    coeff = arms()
    f = (plus + minus) @ coeff
    df = (plus - minus)[:, :, :-1] @ legder(coeff, scl=2 / WIRE.half_length_m)
    rhs = np.zeros((j.n + m.n, DEGREE), complex)

    def component(g, transverse, longitudinal):
        a, b, c = g.ids
        xy = transverse[:, a[:, None], b].reshape(len(t), -1)
        u = (xy.T * w) @ longitudinal[:, c].reshape(len(t), -1)
        return g.matrix.T @ u.reshape(-1, DEGREE)

    def ring(dx, dy):
        return xg[dx] @ yg[dy].swapaxes(-1, -2) / around

    v = ring(0, 0)
    for g in j.pieces:
        if g.component == 2:
            rhs[: j.n] += -1j * K * component(g, v, f)
        elif g.component == DIV:
            rhs[: j.n] += 1j / K * component(g, v, df)
    a, b = ring(0, 1), ring(1, 0)
    for g in m.pieces:
        if g.component == 0:
            rhs[j.n :] += component(g, a, f)
        elif g.component == 1:
            rhs[j.n :] -= component(g, b, f)
    return rhs


@dataclass
class Problem:
    axes: tuple
    p: int = 2
    order: int = 10
    interval_rule: int = 32
    around: int = 8
    bend: float = 1.0

    def __post_init__(self):
        self.j, self.m = (Basis(self.axes, self.p, b) for b in (False, True))

    def rule(self, eps):
        pitch = min(min(np.diff(x)) for x in self.axes)
        return contour(
            K * np.sqrt(eps), min(pitch, self.axes[0][0] - WIRE.radius_m), self.order, self.bend
        )

    def medium(self, eps):
        t, w = self.rule(eps)
        data = [
            np.stack(
                [axis(t, x, self.p, sign, self.interval_rule) for sign in ([1, -1] if k else [1])],
                axis=1,
            )
            for k, x in enumerate(self.axes)
        ]
        d = assemble(self.j, self.m, data, w, eps)
        d *= ETA
        return d

    @cached_property
    def rhs(self):
        return ETA * wire_field(
            self.j, self.m, self.axes, self.p, *self.rule(1.0), self.interval_rule, self.around
        )

    def solve(self, exterior, w, eps):
        d = 2 * exterior if eps == 1.0 else self.medium(eps)
        if eps != 1.0:
            d += exterior
        currents = linalg.lu_solve(linalg.lu_factor(d.T, overwrite_a=True), self.rhs, trans=1)
        v = (-1.0) ** np.arange(DEGREE)
        reverse = self.rhs.T.copy()
        reverse[:, : self.j.n] *= -1
        # The reaction is over all four quarters. The incident field and
        # boundary equations were tested over just one quarter.
        r = 4 * reverse @ currents
        sol = np.linalg.solve(w + r, v)
        bare = np.linalg.solve(w, v)
        return dict(
            n=self.j.n + self.m.n,
            eps=eps,
            dy=1e6 * (v @ (sol - bare)),
            z=1 / (v @ sol),
            reciprocity=linalg.norm(r - r.T) / linalg.norm(r),
            current=sol,
            q=currents @ sol,
        )
