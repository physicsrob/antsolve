"""Electrostatic energy bounds for arbitrary nodal currents on a round tube.

Lengths are in metal radii. The charge is the axial derivative of a
piecewise-linear current vanishing at the two outer knots. Multiply by
exp(i m theta) for angular harmonic m. Energies omit the usual half.
"""

from dataclasses import dataclass

import numpy as np
from scipy import linalg, sparse, special


@dataclass(frozen=True)
class Sleeve:
    """A concentric piece of dielectric from the metal to outer."""

    start: float
    end: float
    outer: float
    epsilon: float


@dataclass(frozen=True)
class Bounds:
    lower: np.ndarray
    upper: np.ndarray
    potentials: int
    fluxes: int

    @property
    def gap(self):
        """Worst relative energy interval over all currents on these knots."""
        return linalg.eigvalsh(self.upper, self.lower)[-1] - 1


def _edges(start, stops, end, sizes, growth):
    """Resolve each interior edge on both sides, expanding into the exterior."""

    def grow(x, stop, h, sign):
        points = [x]
        while abs(stop - x) > 1.4 * h:
            next_x = x + sign * h
            if x == next_x:
                raise ValueError("unresolvable edge spacing")
            x = next_x
            points.append(x)
            h *= growth
        return points

    edges = [start]
    for i, x in enumerate(stops):
        lo = start if i == 0 else (x + stops[i - 1]) / 2
        hi = end if i == len(stops) - 1 else (x + stops[i + 1]) / 2
        edges.extend(reversed(grow(x, lo, sizes[i], -1)))
        edges.extend(grow(x, hi, sizes[i], 1)[1:])
        edges.append(hi)
    return np.asarray(edges)


@dataclass(frozen=True)
class Mesh:
    knots: np.ndarray
    r: np.ndarray
    z: np.ndarray

    @classmethod
    def build(cls, knots, sleeves, *, cuts=16, growth=2.25, far=32):
        """Retain the same stations for every material or air comparison."""
        knots = np.asarray(knots, dtype=float)
        if len(knots) < 3 or not np.all(np.diff(knots) > 0):
            raise ValueError("need at least three ordered current knots")
        if not (0 < cuts < np.inf and 1 < growth < np.inf and max(abs(knots)) < far < np.inf):
            raise ValueError("invalid grid scales")
        zs = set(knots)
        rs = {1.0}
        for s in sleeves:
            if not (1 < s.outer < far and s.start < s.end and 1 <= s.epsilon < np.inf):
                raise ValueError("expected a positive dielectric outside the sheet")
            rs.add(s.outer)
            zs.update(x for x in (s.start, s.end) if abs(x) < far)
        z = np.array(sorted(zs))
        r = np.array(sorted(rs))
        dz = np.diff(np.r_[-far, z, far])
        dr = np.diff(np.r_[0, r, far])
        corner = min(np.min(dz), np.min(dr), 1.0)
        rsizes = np.minimum(1.0, np.minimum(dr[1:], dr[:-1]))
        rsizes[0] = corner
        zsizes = np.minimum(1.0, np.minimum(dz[1:], dz[:-1]))
        return cls(
            knots,
            _edges(0, r, far, rsizes / cuts, growth),
            _edges(-far, z, far, zsizes / cuts, growth),
        )

    def material(self, sleeves):
        coefficient = np.ones((len(self.r) - 1, len(self.z) - 1))
        occupied = np.zeros_like(coefficient, dtype=bool)
        for s in sleeves:
            if not (1 < s.outer < self.r[-1] and s.start < s.end and 1 <= s.epsilon < np.inf):
                raise ValueError("invalid material")
            if s.outer not in self.r or any(
                self.z[0] < z < self.z[-1] and z not in self.z for z in (s.start, s.end)
            ):
                raise ValueError("sleeve is missing mesh stations")
            mask = ((self.r[:-1] >= 1) & (self.r[1:] <= s.outer))[:, None] & (
                (self.z[:-1] >= s.start) & (self.z[1:] <= s.end)
            )
            if np.any(occupied & mask):
                raise ValueError("overlapping sleeves")
            occupied |= mask
            coefficient[mask] = s.epsilon
        return coefficient

    def hats(self):
        """Current jump at element ends and prescribed charge on each element."""
        v = np.column_stack(
            [
                np.interp(self.z, self.knots[i - 1 : i + 2], [0, 1, 0], left=0.0, right=0.0)
                for i in range(1, len(self.knots) - 1)
            ]
        )
        return v, np.diff(v, axis=0) / np.diff(self.z)[:, None]


def _lobatto(n):
    # The positive quadrature error on P(r)^2/r (see method.md)
    # preserves the direction of both variational inequalities.
    x = np.r_[-1.0, special.roots_jacobi(n - 2, 1, 1)[0], 1.0]
    w = 1 / (n * (n - 1) * special.eval_legendre(n - 1, x) ** 2)
    return (x + 1) / 2, w


class _Axis:
    def __init__(self, edges, nodes, x, w, *, continuous=True, axis_factor=False):
        h = np.diff(edges)
        values, derivatives = [], []
        for j, node in enumerate(nodes):
            p = np.polynomial.Polynomial.fromroots(np.delete(nodes, j))
            p /= p(node)
            values.append(p(x))
            derivatives.append(p.deriv()(x))
        shape = (len(h), len(x), len(nodes))
        self.v = np.broadcast_to(np.stack(values, axis=1), shape).copy()
        self.d = np.stack(derivatives, axis=1) / h[:, None, None]
        if axis_factor:
            # Streamfunction vanishes quadratically at the axis.
            # A discontinuous axial flux only needs to vanish linearly.
            first = int(continuous)
            ratio = x[:, None] / nodes[first:]
            self.d[0, :, first:] *= ratio
            self.d[0, :, first:] += self.v[0, :, first:] / (h[0] * nodes[first:])
            self.v[0, :, first:] *= ratio
        self.w = w * h[:, None]
        self.r = edges[:-1, None] + h[:, None] * x
        self.inv = np.divide(1.0, self.r, where=self.r != 0, out=np.zeros_like(self.r))
        stride = len(nodes) - int(continuous)
        self.ids = stride * np.arange(len(h))[:, None] + np.arange(len(nodes))
        self.count = self.ids[-1, -1] + 1

    def form(self, weight=1.0, *, gradient=False):
        b = self.d if gradient else self.v
        return b.transpose(0, 2, 1) @ ((weight * self.w)[:, :, None] * b)


def _product(r, z):
    """Element matrices in axial-fastest order."""
    return np.einsum("aij,bkl->abikjl", r, z).reshape(
        len(r), len(z), r.shape[1] * z.shape[1], r.shape[2] * z.shape[2]
    )


def _index(r, z):
    ids = r.ids[:, None, :, None] * z.count + z.ids[None, :, None, :]
    return ids.reshape(len(r.ids), len(z.ids), -1)


def _gradient(r, z, weight):
    return _product(r.form(weight, gradient=True), z.form()) + _product(
        r.form(weight), z.form(gradient=True)
    )


def _solve(ids, cells, rhs, free):
    n = ids.shape[-1]
    i = np.repeat(ids, n, axis=-1).ravel()
    j = np.tile(ids, (1, 1, n)).ravel()
    full = sparse.coo_matrix((cells.ravel(), (i, j)), shape=(free.size,) * 2).tocsr()
    keep = free.ravel()
    system = full[keep, :][:, keep]
    inv = 1 / np.sqrt(system.diagonal())
    scale = sparse.diags(inv)
    lu = sparse.linalg.splu(
        (scale @ system @ scale).tocsc(),
        permc_spec="MMD_AT_PLUS_A",
        diag_pivot_thresh=0,
        options={"SymmetricMode": True},
    )
    y = np.zeros_like(rhs)
    y[keep] = inv[:, None] * lu.solve(inv[:, None] * rhs[keep])
    return y


def _potential(r, z, epsilon, mode, q, seam):
    """Lower bound. The potential vanishes at the artificial boundary."""
    cells = _gradient(r, z, r.r)
    free = np.ones((r.count, z.count), dtype=bool)
    free[-1] = False
    free[:, [0, -1]] = False
    if mode:
        free[0] = False
        cells += mode**2 * _product(r.form(r.inv), z.form())
    cells *= epsilon[:, :, None, None]
    rhs = np.zeros((free.size, q.shape[-1]))
    if q.ndim == 2:  # Piecewise-constant charge
        load = (z.w[:, None, :] @ z.v).transpose(0, 2, 1) * q[:, None, :]
    else:
        load = z.v.transpose(0, 2, 1) @ (z.w[:, :, None] * q)
    np.add.at(rhs, r.ids[seam, 0] * z.count + z.ids, load)
    ids = _index(r, z)
    u = _solve(ids, cells, rhs, free)
    # Use the full variational value so the lower bound applies even
    # when the potential fails to solve its equations exactly.
    local = u[ids]
    energy = 2 * rhs.T @ u - np.einsum("...ia,...ib->ab", local, cells @ local, optimize=True)
    return (energy + energy.T) / 2, int(free.sum())


def _meridional(r, z, v, nodes):
    """Axisymmetric displacement given by a scalar streamfunction."""
    lift = (
        v
        if v.ndim == 3
        else ((1 - nodes[:, None]) * v[:-1, None, :] + nodes[:, None] * v[1:, None, :])
    )
    free = np.ones((r.count, z.count), dtype=bool)
    free[[0, -1]] = False
    free[:, [0, -1]] = False
    return _gradient(r, z, r.inv), _index(r, z), lift, free


def _angular(mesh, r, z, q, mode, degree, x, w):
    """Normal-continuous meridian fluxes R, Z. Gauss' law fixes D_theta."""
    interior = (1 + special.roots_legendre(degree)[0]) / 2
    u = _Axis(mesh.r, interior, x, w, continuous=False, axis_factor=True)
    v = _Axis(mesh.z, interior, x, w, continuous=False)
    rr = _product(r.form(r.inv) + r.form(r.r, gradient=True) / mode**2, v.form())
    zz = _product(u.form(u.inv), z.form()) + _product(u.form(u.r), z.form(gradient=True)) / mode**2
    rz = (
        _product(
            r.d.transpose(0, 2, 1) @ ((r.r * r.w)[:, :, None] * u.v),
            v.v.transpose(0, 2, 1) @ (z.w[:, :, None] * z.d),
        )
        / mode**2
    )
    cells = np.block([[rr, rz], [rz.swapaxes(-1, -2), zz]])
    radial = np.ones((r.count, v.count), dtype=bool)
    radial[[0, -1]] = False
    axial = np.ones((u.count, z.count), dtype=bool)
    axial[:, [0, -1]] = False
    ids = np.concatenate((_index(r, v), _index(u, z) + radial.size), axis=2)
    lift = np.repeat(q[:, None, :], degree, axis=1)
    return cells, ids, lift, np.r_[radial.ravel(), axial.ravel()]


def _displacement(cells, ids, lift, free, epsilon, seam):
    """Upper bound. Enforce the charge jump by lifting one exterior trace."""
    cells /= epsilon[:, :, None, None]
    n = lift.shape[1]
    rhs = np.zeros((free.size, lift.shape[-1]))
    np.add.at(rhs, ids[seam], -cells[seam, :, :, :n] @ lift)
    y = _solve(ids, cells, rhs, free)
    # Evaluate the reconstructed field energy. A subtraction of two
    # large energies in the Schur complement would lose precision.
    field = y[ids]
    field[seam, :, :n] += lift
    energy = np.einsum("...ia,...ib->ab", field, cells @ field, optimize=True)
    return (energy + energy.T) / 2, int(free.sum())


def bounds(mesh, sleeves, *, degree=3, mode=0, order=None, trace=None):
    """Bracket the complete energy matrix for one real, positive material.

    The default columns are piecewise-linear currents on mesh.knots.
    For axisymmetry, trace can instead supply currents of degree p,
    one column per basis, sampled at the shared equidistant element nodes.
    """
    if degree < 2 or mode < 0 or int(mode) != mode:
        raise ValueError("need degree >= 2 and an integer angular order >= 0")
    if order is None:
        order = degree + 7
    if order < degree + 3:
        raise ValueError("insufficient integration order")
    eps = mesh.material(sleeves)
    seam = np.searchsorted(mesh.r, 1.0)
    x, w = _lobatto(order)
    nodes = np.linspace(0.0, 1.0, degree + 1)
    r = _Axis(mesh.r, nodes, x, w)
    z = _Axis(mesh.z, nodes, x, w)
    if trace is None:
        v, q = mesh.hats()
    else:
        trace = np.asarray(trace, dtype=float)
        if (
            mode
            or trace.ndim != 2
            or len(trace) != z.count
            or not np.isfinite(trace).all()
            or trace[[0, -1]].any()
        ):
            raise ValueError("expected real nodal currents vanishing at both ends, m=0")
        v = trace[z.ids]
        q = z.d @ v
    lower, npot = _potential(r, z, eps, mode, q, seam)
    if mode:
        first = _angular(mesh, r, z, q, mode, degree, x, w)
    else:
        stream = _Axis(mesh.r, nodes, x, w, axis_factor=True)
        first = _meridional(stream, z, v, nodes)
    upper, nflux = _displacement(*first, eps, seam)
    return Bounds(lower, upper, npot, nflux)


def calibrated(bare, empty, loaded):
    """Add a grounded material correction to the bare ring matrix.

    empty and loaded must use the same charge space and test mesh.
    Return the matrix and its worst possible relative energy discrepancy,
    considering every linear combination of the input basis.
    """
    estimate = bare + (loaded.lower - empty.lower)
    if linalg.eigvalsh(empty.lower, bare)[-1] > 1 + 1e-10:
        raise ArithmeticError("the bare operator is below its variational lower bound")
    if linalg.eigvalsh(loaded.lower, loaded.upper)[-1] > 1 + 1e-10:
        raise ArithmeticError("the complementary energy bounds crossed")
    if linalg.eigvalsh(loaded.lower, empty.lower)[-1] > 1 + 1e-10:
        raise ArithmeticError("material increased the fixed-charge energy")
    # For L <= W <= U, (x'Ax)/(x'Wx) is bracketed by the
    # generalized Rayleigh quotients for (A,U) and (A,L).
    low = linalg.eigvalsh(estimate, loaded.upper)[0]
    high = linalg.eigvalsh(estimate, loaded.lower)[-1]
    return estimate, max(1 - low, high - 1)
