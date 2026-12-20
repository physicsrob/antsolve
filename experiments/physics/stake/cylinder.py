"""Independent axisymmetric exterior finite elements for the capped 7 MHz stake."""

from dataclasses import dataclass
from math import ceil, pi

import numpy as np
from scipy.sparse import coo_matrix, kron
from scipy.sparse.linalg import spsolve
from scipy.special import roots_legendre

from .transmission import ETA, K, SOIL

RADIUS = 0.010
FEED = (0.100, 0.150)
TOP = FEED[1] + 10.0


def linear(left, right, h):
    return np.linspace(left, right, ceil((right - left) / h) + 1)


def graded(left, right, h, density, *, reverse=False):
    """Grade from the first endpoint, merging a narrow last panel."""
    edges = [0]
    step = 0.005 / density
    while edges[-1] + 1.4 * step < right - left:
        edges.append(edges[-1] + step)
        step = min(h, step * (1 + 0.65 / density))
    result = np.r_[edges, right - left]
    if reverse:
        result = right - result[::-1]
    else:
        result = left + result
    result[0], result[-1] = left, right
    return result


def both(left, right, h, density):
    center = (left + right) / 2
    return np.r_[
        graded(left, center, h, density)[:-1], graded(center, right, h, density, reverse=True)
    ]


def pml(x, lo, hi, strength, edges):
    """Return complex position and Jacobian with cubic imaginary displacement."""
    length = np.where(x < lo, lo - edges[0], edges[-1] - hi)
    length = np.maximum(length, 1e-6)
    offset = x - np.clip(x, lo, hi)
    stretch = -1j * strength * (offset / length) ** 2
    return x + offset * stretch / 3, 1 + stretch


def shape(t):
    return np.stack(((1 - t) * (1 - 2 * t), 4 * t * (1 - t), t * (2 * t - 1)), -1)


def derivative(t):
    return np.stack((4 * t - 3, 4 - 8 * t, 4 * t - 1), -1)


class Axis:
    """Quadratic elements, using polynomials in r² in the cell touching the axis."""

    def __init__(self, pieces, lo, hi, strength, *, radial=False):
        edges = np.concatenate([p[:-1] for p in pieces] + [pieces[-1][-1:]])
        self.x = np.empty(2 * len(edges) - 1)
        self.x[::2] = edges
        self.x[1::2] = (edges[:-1] + edges[1:]) / 2
        self.radial = radial
        if radial:
            self.x[1] = edges[1] / np.sqrt(2)
        self.id = 2 * np.arange(len(edges) - 1)[:, None] + np.arange(3)
        self.h = np.diff(edges)
        self.center = (edges[:-1] + edges[1:]) / 2
        x, w, basis, grad = self.quadrature(8)
        mapped, stretch = pml(x, lo, hi, strength, edges)
        weight = w / mapped if radial else w
        self.mass = self.local(basis, weight * stretch)
        self.stiff = self.local(grad, weight / stretch)

    def quadrature(self, order):
        x, w = roots_legendre(order)
        t = np.broadcast_to((x + 1) / 2, (len(self.h), order))
        points = self.x[:-1:2, None] + t * self.h[:, None]
        basis = shape(t)
        grad = derivative(t) / self.h[:, None, None]
        if self.radial:
            basis[0] = shape(t[0] ** 2)
            grad[0] = derivative(t[0] ** 2) * (2 * t[0] / self.h[0])[:, None]
        return points, self.h[:, None] * w / 2, basis, grad

    @staticmethod
    def local(basis, weight):
        return basis.transpose(0, 2, 1) @ (basis * weight[..., None])

    def assemble(self, local, scale):
        row, col = np.broadcast_arrays(self.id[:, :, None], self.id[:, None, :])
        data = local * scale[:, None, None]
        m = coo_matrix((data.ravel(), (row.ravel(), col.ravel())), (len(self.x),) * 2).tocsr()
        m.eliminate_zeros()
        return m

    def index(self, x):
        return int(np.where(self.x == x)[0][0])

    def sample(self, values, left, right, order=6):
        """Gauss samples of a trace along this axis."""
        x, w, basis, _ = self.quadrature(order)
        active = (self.center > left) & (self.center < right)
        v = np.einsum("eqi,ei->eq", basis, values[self.id])
        return tuple(a[active].ravel() for a in (x, w, v))

    def normal(self, values, coord, side):
        """One-sided derivative along increasing coordinate, values indexed first here."""
        cell = self.index(coord) // 2 - (side == -1)
        return derivative(float(side == -1)) @ values[self.id[cell]] / self.h[cell]


@dataclass
class Solution:
    r: Axis
    z: Axis
    current: np.ndarray
    impedance: complex
    bottom: float
    extent: float
    depth: float
    dofs: int
    dz_dlength: complex
    span: tuple
    top: float

    def slopes(self):
        line = self.current[:, self.r.index(RADIUS)]
        return self.z.normal(line, 0, 1), self.z.normal(line, 0, -1)


def solve(
    density=1,
    *,
    length=2.0,
    extent=32.0,
    depth=24.0,
    strength=4.5,
    thickness=48.0,
    span=FEED,
    top=TOP,
):
    """Solve for U=2πrHφ with a negative axial electric field on the feed span."""
    bottom = -length
    h = 2.5 / density
    r = Axis(
        [
            linear(0, RADIUS, 0.005 / density),
            graded(RADIUS, extent, h, density),
            linear(extent, extent + thickness, h),
        ],
        0,
        extent,
        strength,
        radial=True,
    )
    # Affinely deform a fixed reference grid as the burial length changes.
    below = graded(-depth, -2, h, density, reverse=True)
    below = bottom + (below + 2) * (depth - length) / (depth - 2)
    below[0] = -depth
    z = Axis(
        [
            linear(-depth - thickness / 2, -depth, h),
            below,
            both(-2, 0, h, density) * (length / 2),
            both(0, span[0], h, density),
            both(*span, h, density),
            both(span[1], top, h, density),
            graded(top, extent, h, density),
            linear(extent, extent + thickness, h),
        ],
        -depth,
        extent,
        strength,
    )
    eps = np.where(z.center < 0, SOIL, 1)
    # Two rectangular pieces cover the exterior exactly, excluding the PEC interior.
    system = 0
    derivative_blocks = []
    rate = np.where(z.center > bottom, 1 / length, -1 / (depth - length))
    rate *= (z.center > -depth) & (z.center < 0)
    for interior in (False, True):
        rm = (r.center < RADIUS) == interior
        zm = (z.center < bottom) | (z.center > top) | (not interior)
        mass_z = z.assemble(z.mass, zm / eps)
        grad_z = z.assemble(z.stiff, zm / eps) - K**2 * z.assemble(z.mass, zm)
        kr, mr = r.assemble(r.stiff, rm), r.assemble(r.mass, rm)
        system += kron(mass_z, kr, format="csr")
        system += kron(grad_z, mr, format="csr")
        # Mass scales with cell height. Stiffness scales inversely.
        derivative_blocks.append((z.assemble(z.mass, rate * zm / eps), kr))
        derivative_blocks.append(
            (z.assemble(z.stiff, -rate * zm / eps) - K**2 * z.assemble(z.mass, rate * zm), mr)
        )

    active = (r.x >= RADIUS) | (z.x[:, None] <= bottom) | (z.x[:, None] >= top)
    active[:, [0, -1]] = False
    active[[0, -1]] = False
    matrix = system[active.ravel()][:, active.ravel()].tocsc()
    del system
    feed = (z.center > span[0]) & (z.center < span[1])
    port = np.zeros(active.shape)
    weights = z.h[feed, None] * np.array([1, 4, 1]) / (6 * (span[1] - span[0]))
    np.add.at(port[:, r.index(RADIUS)], z.id[feed], weights)
    result = np.zeros(active.shape, dtype=complex)
    result[active] = spsolve(matrix, (2j * pi * K / ETA) * port[active], permc_spec="MMD_AT_PLUS_A")
    impedance = 1 / np.sum(result * port)
    work = sum(np.sum((a @ result) * (b @ result.T).T) for a, b in derivative_blocks)
    dz = impedance**2 * work / (2j * pi * K / ETA)
    return Solution(
        r, z, result, impedance, bottom, extent, depth, int(active.sum()), dz, span, top
    )


def flux(solution, *, horizontal, at, start, stop, sign, side, eps):
    """Outward flux from reconstructed fields at a physical boundary."""
    r, z, u = solution.r, solution.z, solution.current
    normal, tangent, values = (z, r, u) if horizontal else (r, z, u.T)
    trace = values[normal.index(at)]
    slope = normal.normal(values, at, side)
    x, w, current = tangent.sample(trace, start, stop)
    _, _, grad = tangent.sample(slope, start, stop)
    radius = x if horizontal else at
    return -sign * ETA / (4 * pi * K) * np.real(w @ (current.conj() * grad / (1j * eps * radius)))


def heating(solution, order=6):
    """Volume integral of σ|E|²/2 excluding the PEC and all absorbing layers."""
    r, z, u = solution.r, solution.z, solution.current
    rx, rw, rb, rg = r.quadrature(order)
    _, zw, zb, zg = z.quadrature(order)
    integral = 0.0
    for i in np.where((z.center > -solution.depth) & (z.center < 0))[0]:
        cells = (r.center < solution.extent) & (
            (r.center > RADIUS) | (z.center[i] < solution.bottom)
        )
        local = u[z.id[i]][:, r.id[cells]].transpose(1, 0, 2)
        dr = zb[i] @ local @ rg[cells].transpose(0, 2, 1)
        dz = zg[i] @ local @ rb[cells].transpose(0, 2, 1)
        density = zw[i] @ (abs(dr) ** 2 + abs(dz) ** 2)
        integral += np.sum(density * rw[cells] / rx[cells])
    return 0.005 * ETA**2 / (4 * pi * K**2 * abs(SOIL) ** 2) * integral


def balance(solution):
    """Peak-phasor powers in W. Outgoing fluxes use physical-side derivatives."""
    s = solution
    rad, depth = s.extent, s.depth
    accepted = (1 / s.impedance).real / 2
    soil = heating(s)

    def down(side, eps):
        return flux(s, horizontal=True, at=0, start=RADIUS, stop=rad, sign=-1, side=side, eps=eps)

    def box(sign, height, eps):
        cap = flux(s, horizontal=True, at=height, start=0, stop=rad, sign=sign, side=-sign, eps=eps)
        wall = flux(
            s,
            horizontal=False,
            at=rad,
            start=min(0, height),
            stop=max(0, height),
            sign=1,
            side=-1,
            eps=eps,
        )
        return cap + wall

    return dict(
        accepted=accepted,
        heat=soil,
        plane_air=down(1, 1),
        plane_soil=down(-1, SOIL),
        box_air=box(1, rad, 1),
        box_soil=box(-1, -depth, SOIL),
    )


def leakage(solution, cuts):
    """Integrate outward currents from the metal below each cut, including the tip."""
    r, z, u = solution.r, solution.z, solution.current
    _, w, _, grad = r.quadrature(5)
    cap = r.center < RADIUS
    bottom = u[z.index(solution.bottom), r.id]
    tip = -np.einsum("iq,iqk,ik->", w[cap], grad[cap], bottom[cap])
    line = u[:, r.index(RADIUS)]
    x, weight = roots_legendre(3)
    out = []
    for cut in cuts:
        # Integrate −∂zU on the side, including the fractional cell at the cut.
        reach = np.clip((cut - z.x[:-1:2]) / z.h, 0, 1)
        reach[z.center < solution.bottom] = 0
        t = reach[:, None] * (x + 1) / 2
        side = -np.einsum("i,q,iqk,ik->", reach, weight / 2, derivative(t), line[z.id])
        total = side + tip
        conduction = total * (SOIL - SOIL.real) / SOIL
        displacement = total * SOIL.real / SOIL
        out.append((conduction, displacement))
    return np.array(out)
