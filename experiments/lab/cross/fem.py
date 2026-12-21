"""Independent open-boundary transverse electrostatics with conforming quadrilaterals."""

from dataclasses import dataclass
from math import acosh, asinh, cosh, hypot, log, pi, sinh, sqrt

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.special import roots_jacobi, roots_legendre

SPEED = 2 * pi / (6.283185308 / 299.8e6)
EPS0 = 1 / (376.73 * SPEED)
OMEGA = 2 * pi * 10e6


@dataclass(frozen=True)
class Wire:
    a: float  # metal radius, m
    b: float  # outer radius, m
    eps: complex


@dataclass(frozen=True)
class Pair:
    left: Wire
    right: Wire
    D: float  # axis spacing, m


def fixtures() -> dict[str, Pair]:
    def wire(a, b, eps):
        return Wire(a * 1e-3, b * 1e-3, eps)

    one = wire(0.5, 1, 2.3)
    two = wire(0.8, 0.8, 1)
    x = wire(0.5, 1, 2.3 - 0.04j)
    y = wire(0.8, 1.3, 4 - 0.16j)
    return {
        "bare": Pair(wire(0.5, 0.5, 1), two, 3e-3),
        "equal": Pair(one, one, 2.2e-3),
        "one": Pair(wire(0.6, 1.1, 3.1 - 0.08j), two, 2.8e-3),
        "unequal": Pair(x, y, 2.4e-3),
        "far": Pair(x, y, 5e-3),
        "close": Pair(wire(0.5, 1, 12 - 0.3j), wire(0.8, 1.3, 2.3 - 0.04j), 2.32e-3),
    }


@dataclass(frozen=True)
class Grid:
    degree: int
    angles: int
    air: int
    coating: int
    extra: int = 6  # quadrature points above polynomial degree


GRIDS = {
    "coarse": Grid(3, 8, 3, 1),
    "medium": Grid(4, 12, 5, 2),
    "fine": Grid(5, 18, 7, 3),
}


class Axis:
    """Assemble weighted 1D mass and stiffness on a continuous nodal basis."""

    def __init__(self, knots, grid):
        p = grid.degree
        x, weight = roots_legendre(p + grid.extra)
        nodes = np.r_[-1, roots_jacobi(p - 1, 1, 1)[0], 1]
        poly = np.polynomial.legendre
        nodal = np.linalg.inv(poly.legvander(nodes, p))
        self.basis = poly.legvander(x, p) @ nodal
        self.gradient = poly.legvander(x, p - 1) @ poly.legder(nodal, axis=0)
        self.scale = np.diff(knots)[:, None] / 2
        self.points = knots[:-1, None] + (1 + x) * self.scale
        self.weights = weight * self.scale
        indices = np.arange(len(knots) - 1)[:, None] * p + np.arange(p + 1)
        rows, cols = np.broadcast_arrays(indices[:, :, None], indices[:, None, :])
        self.indices = rows.ravel(), cols.ravel()

    def form(self, coefficient=1.0, *, derivative=False):
        basis = self.gradient if derivative else self.basis
        weight = self.weights * coefficient
        if derivative:
            weight = weight / self.scale**2
        blocks = np.einsum("eq,qi,qj->eij", weight, basis, basis)
        return sparse.coo_matrix((blocks.ravel(), self.indices)).tocsr()


@dataclass
class Strip:
    region: str
    eps: complex
    stiffness: sparse.csr_matrix  # includes reflection in y = 0, excludes permittivity
    slope: sparse.csr_matrix  # derivative of stiffness with respect to spacing in metres


def strips(pair, grid):
    """Map both annuli and all intervening air to adjoining rectangular strips."""
    left, right, D = pair.left, pair.right, pair.D
    if any(not 0 < w.a <= w.b for w in (left, right)) or D <= left.b + right.b:
        raise ValueError("Requires positive radii and a positive air gap")
    f = sqrt((D**2 - (left.b + right.b) ** 2) * (D**2 - (left.b - right.b) ** 2)) / (2 * D)
    s1, s2 = asinh(f / left.b), asinh(f / right.b)
    t = np.linspace(0, 1, grid.angles + 1)
    theta = Axis(pi * t * (0.25 + 0.75 * t), grid)
    angle_cosine = np.cos(theta.points)

    def product(length, count, w=1.0, dw=None):
        radial = Axis(np.linspace(0, length, count + 1), grid)
        kr = radial.form(derivative=True)
        mr = radial.form()

        def form(a, b):
            normal = sparse.kron(kr, theta.form(a), format="csr")
            tangent = sparse.kron(mr, theta.form(b, derivative=True), format="csr")
            return 2 * (normal + tangent)

        # In air both metric factors cancel. Only the strip width changes with D.
        matrix = form(w, 1 / w)
        if dw is None:
            return matrix, form(-1, 1) / (length * f)
        return matrix, form(dw, -dw / w**2)

    def jacket(region, wire, s, other):
        ds = hypot(f, other.b) / (D * f)
        denominator = cosh(s) - angle_cosine
        w = sinh(s) / denominator
        dw = ds * (1 - cosh(s) * angle_cosine) / denominator**2
        terms = product(log(wire.b / wire.a), grid.coating, w, dw)
        return Strip(region, wire.eps, *terms)

    if left.b > left.a:
        yield jacket("1", left, s1, right)
    yield Strip("air", 1.0, *product(s1 + s2, grid.air))
    if right.b > right.a:
        yield jacket("2", right, s2, left)


def solve(pair: Pair, grid: Grid):
    """Return terminal, field, and variational observables for ±1 V peak."""
    n = grid.angles * grid.degree + 1
    patches = []
    data, row, column = [], [], []
    start = 0
    for strip in strips(pair, grid):
        k = strip.stiffness.tocoo()
        stop = start + k.shape[0]
        patches.append((strip, slice(start, stop)))
        data.append(strip.eps * k.data)
        row.append(k.row + start)
        column.append(k.col + start)
        start = stop - n  # consecutive strips share every interface node
    matrix = sparse.coo_matrix(
        (np.concatenate(data), (np.concatenate(row), np.concatenate(column)))
    ).tocsr()
    free = slice(n, -n)
    u = np.zeros(matrix.shape[0], dtype=matrix.dtype)
    u[:n], u[-n:] = 1, -1
    u[free] = spsolve(matrix[free, free], -(matrix @ u)[free], permc_spec="MMD_AT_PLUS_A")
    reaction = EPS0 * (matrix @ u)
    q1, q2 = reaction[:n].sum(), reaction[-n:].sum()
    capacitance = q1 / 2
    conductance = -OMEGA * capacitance.imag

    field = {"W1": 0.0, "W2": 0.0, "H1": 0.0, "H2": 0.0}
    dD, deps1 = 0.0, 0.0
    for patch, indices in patches:
        v = u[indices]
        flux = patch.stiffness @ v
        integral = np.vdot(v, flux).real
        field["W" + patch.region] = EPS0 * patch.eps.real * integral / 4
        if patch.region != "air":
            field["H" + patch.region] = -OMEGA * EPS0 * patch.eps.imag * integral / 2
        # The complex symmetric Dirichlet functional is stationary with transpose,
        # whereas dissipation and electric field intensity use the conjugate above.
        dD += EPS0 * patch.eps * (v @ (patch.slope @ v)) / 4
        if patch.region == "1":
            deps1 = EPS0 * (v @ flux) / 4

    a1, a2 = pair.left.a, pair.right.a
    width = acosh((pair.D**2 - a1**2 - a2**2) / (2 * a1 * a2))
    inductance = width / (2 * pi * EPS0 * SPEED**2)
    return {
        "C": capacitance,
        "G": conductance,
        "Z0": np.sqrt(inductance / capacitance),
        "gamma": 1j * OMEGA * np.sqrt(inductance * capacitance),
        **field,
        "dD": dD,
        "deps1": deps1,
        "free": len(u[free]),
        "charge_error": abs(q1 + q2) / abs(q1),
        "residual": np.linalg.norm(reaction[free]) / abs(q1),
    }
