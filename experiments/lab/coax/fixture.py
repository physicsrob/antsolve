"""Half-space axial Maxwell solve with a multimode coaxial input aperture.

All dimensions in metres. Q = 2 pi r H_phi. Time convention exp(+j omega t).
The reference plane is z=0. The line occupies z<0 and the rod z>=0.
"""

from dataclasses import dataclass
from math import log, pi, sqrt

import numpy as np
from scipy import linalg, optimize, sparse, special
from scipy.sparse.linalg import spsolve
import torch

from antsolve.solvers.axial import _meridian as fem
from antsolve.solvers.axial._radiation import far, radiated
from antsolve.solvers.axial._types import Field, Section
from antsolve.solvers.joint.types import ETA


@dataclass(frozen=True)
class Fixture:
    height: float = 0.1016
    rod: float = 0.000315
    jacket: float = 0.00185
    eps: float = 2.3
    pin: float = 0.000315
    wall: float = 0.00185
    fill: float = 2.3
    start: float = 0
    exposed: float = 0
    step: float = 0

    @property
    def end(self):
        return self.height - self.exposed

    @property
    def z0(self):
        return ETA * log(self.wall / self.pin) / (2 * pi * sqrt(self.fill))


def _axis(elements, mask):
    """Assemble a row of p-degree line elements, retaining all nodal indices."""
    n, p, _ = elements.shape
    p -= 1
    grid = np.flatnonzero(mask)[:, None] * p + np.arange(p + 1)
    i, j = np.broadcast_arrays(grid[:, :, None], grid[:, None, :])
    return sparse.coo_matrix(
        (elements[mask].ravel(), (i.ravel(), j.ravel())), shape=(n * p + 1,) * 2
    ).tocsr()


def _forms(kr, mr, kz, mz):
    gradient = sparse.kron(kr, mz, format="csr") + sparse.kron(mr, kz, format="csr")
    return gradient, sparse.kron(mr, mz, format="csr")


def _stamp(a, idx, size):
    coo = sparse.coo_matrix(a)
    return sparse.coo_matrix((coo.data, (idx[coo.row], idx[coo.col])), shape=(size, size)).tocsc()


def _cutoff(pin, wall):
    """Independent first non-constant axisymmetric radial mode, in inverse metres."""

    def boundary(t):
        return special.j0(t * pin) * special.y0(t * wall) - special.y0(t * pin) * special.j0(
            t * wall
        )

    scale = pi / (wall - pin)
    return optimize.brentq(boundary, scale / 2, 1.5 * scale)


class Aperture:
    """Exact TEM eigenvector and the mass-orthogonal evanescent subspace."""

    def __init__(self, geo, kr, mr):
        self.geo = geo
        self.kr, self.mr = kr, mr
        m = mr.toarray()
        self.weight = m.sum(1)
        self.norm = self.weight.sum()
        if abs(self.norm / log(geo.wall / geo.pin) - 1) > 1e-8:
            raise ArithmeticError("coax quadrature under-resolved")
        # Restrict the generalized Neumann problem to zero weighted mean.
        # The omitted constant mode has exactly zero cutoff.
        zero_mean = linalg.null_space(self.weight[None])
        eig, vec = linalg.eigh(zero_mean.T @ kr @ zero_mean, zero_mean.T @ m @ zero_mean)
        if eig[0] <= 0:
            raise ArithmeticError("expected positive higher-mode cutoffs")
        self.chi2 = eig
        self.dual = m @ zero_mean @ vec
        self.cutoff = _cutoff(geo.pin, geo.wall)

    def matched(self, k):
        beta = k * sqrt(self.geo.fill)
        if self.chi2[0] <= beta**2:
            raise ValueError("higher-order propagating mode")
        # The lower half-line supports one incident TEM wave of unit voltage.
        # Outgoing Q ~ exp(+j beta z) or exp(+alpha z) for z<0.
        alpha = np.sqrt(self.chi2 - beta**2)
        matrix = (self.dual * alpha) @ self.dual.T
        coef = 1j * beta / self.geo.fill
        operator = matrix / self.geo.fill + coef * np.outer(self.weight, self.weight) / self.norm
        drive = 2 * coef * self.weight / self.geo.z0
        return operator, drive

    def finite(self, k, degree, depth, first):
        """Separate control meshing a bounded line and driving its remote end."""
        # Coordinate s=-z, from the aperture down the cable. Grade to the
        # fringing fields at s=0. Resolve the midplane and the far terminal.
        edges = [0.0]
        step = first
        while edges[-1] + 1.4 * step < depth / 2:
            edges.append(edges[-1] + step)
            step = min(step * 1.8, depth / 20)
        edges = np.r_[edges, np.linspace(depth / 2, depth, 11)]
        nodes = fem._nodes(edges, degree)
        kz, mz = fem._line(edges, degree, depth + 1, False)
        mask = np.ones(len(edges) - 1, bool)
        a, b = _forms(self.kr, self.mr, _axis(kz, mask).real, _axis(mz, mask).real)
        size = a.shape[0]
        end = np.arange(len(nodes) - 1, size, len(nodes))
        # Local impedance at the cable end. No dependence on aperture modes.
        beta = k * sqrt(self.geo.fill)
        coef = 1j * beta / self.geo.fill
        system = a / self.geo.fill - k**2 * b + _stamp(coef * self.mr, end, size)
        rhs = np.zeros(size, complex)
        rhs[end] = 2 * coef * self.weight / self.geo.z0
        return system, rhs, nodes


def y_dipole(gamma, z0):
    """Equivalent image dipole admittance in siemens at the indicated TEM plane."""
    return (1 - gamma) / (2 * z0 * (1 + gamma))


class Domain:
    def __init__(self, geo, level):
        if not (
            0 < geo.rod <= geo.pin < geo.wall
            and geo.jacket > geo.rod
            and 0 <= geo.step <= geo.start < geo.end <= geo.height
            and geo.eps > 0
            and geo.fill > 0
        ):
            raise ValueError("invalid coax or rod geometry")
        self.geo = geo
        rule = fem._rule(level)
        p = self.p = rule.degree
        k_mesh = 2 * pi * 0.435 / (2 * geo.height)
        # A station one corner step above the flange restores two-sided
        # grading at this physical edge (the ordinary solver has symmetry).
        self.first = rule.corner * geo.rod
        rs = [0, geo.rod, geo.jacket, geo.pin, geo.wall]
        zs = [0, self.first, geo.step, geo.start, geo.end, geo.height]
        re, self.air_r = fem._edges(rs, geo.rod, k_mesh, rule)
        ze, self.air_z = fem._edges(zs, geo.rod, k_mesh, rule)
        self.r, self.z = fem._nodes(re, p), fem._nodes(ze, p)
        kr, mr = fem._line(re, p, self.air_r, True)
        kz, mz = fem._line(ze, p, self.air_z, False)
        total = len(self.r) * len(self.z)
        self.full = total
        stiffness, mass = sparse.csr_matrix((total, total)), sparse.csr_matrix((total, total))
        # Partition the meridian into disjoint rectangles of air and jacket.
        # Removed PEC cells have natural Neumann boundaries.
        bands = sorted({0, geo.step, geo.start, geo.end, geo.height, ze[-1]})
        for bottom, top in zip(bands, bands[1:]):
            mask = (ze[:-1] >= bottom) & (ze[1:] <= top)
            ka, ma = _axis(kz, mask), _axis(mz, mask)
            radius = geo.pin if bottom < geo.step else geo.rod if bottom < geo.height else 0
            parts = [(radius, re[-1], 1.0)]
            if geo.start <= bottom < geo.end and geo.eps != 1.0:
                parts = [(radius, geo.jacket, geo.eps), (geo.jacket, re[-1], 1.0)]
            for left, right, eps in parts:
                use = (re[:-1] >= left) & (re[1:] <= right)
                a, b = _forms(_axis(kr, use), _axis(mr, use), ka, ma)
                stiffness = stiffness + a / eps
                mass = mass + b

        active = mass.getnnz(axis=1) > 0
        active[: len(self.z)] = False  # Q=0 on axis
        self.keep = np.flatnonzero(active)
        self.a = stiffness[active][:, active].tocsc()
        self.b = mass[active][:, active].tocsc()
        # Consistent radial quadrature for the aperture trace and coax modes.
        ids = np.flatnonzero((self.r >= geo.pin) & (self.r <= geo.wall))
        self.slot = np.searchsorted(self.keep, ids * len(self.z))
        if not np.array_equal(self.keep[self.slot], ids * len(self.z)):
            raise ValueError("incomplete aperture")
        use = (re[:-1] >= geo.pin) & (re[1:] <= geo.wall)
        ka, ma = (_axis(t, use).real[ids][:, ids] for t in (kr, mr))
        self.port = Aperture(geo, ka, ma)

    def _finite(self, k, base, depth):
        wire, load, nodes = self.port.finite(k, self.p, depth, self.first)
        interior = wire.shape[0] - len(self.slot)
        order = len(self.keep) + interior
        maps = np.empty((len(self.slot), len(nodes)), dtype=int)
        maps[:, 0] = self.slot
        maps[:, 1:] = np.arange(len(self.keep), order).reshape(len(self.slot), -1)
        block = sparse.block_diag((base, sparse.csc_matrix((interior, interior))), format="csc")
        operator = block + _stamp(wire, maps.ravel(), order)
        rhs = np.zeros(order, complex)
        rhs[maps.ravel()] = load
        return operator, rhs, maps, nodes

    def _radiation(self, k, q):
        # Mirror the upper field only outside the aperture and the antenna.
        # The packaged contour requires duplicate nodes on the nominal radius.
        g = self.geo
        radius = max(g.jacket, g.wall)
        section = Section(2 * g.height, g.rod, 0, outer=radius)
        i = np.searchsorted(self.r, g.rod)
        r = np.insert(self.r, i, g.rod)
        value = torch.from_numpy(np.insert(q, i, q[i], axis=0))
        zero = value.new_zeros(())
        f = Field(section, k, self.p, r, self.z, self.air_r, self.air_z, value, zero, zero.real, 0)
        power = radiated(f).item() / 2
        broadside = far(f, [[1, 0, 0]])[0, 2].item()
        return power, 2 * pi * abs(broadside) ** 2 / (ETA * power)

    def solve(self, x, depth=0):
        """Fixed meridian for x=full image length divided by wavelength."""
        g, port = self.geo, self.port
        if not 0.34 <= x <= 0.53:
            raise ValueError("outside the study band")
        k = 2 * pi * x / (2 * g.height)
        beta = k * sqrt(g.fill)
        base = self.a - k * k * self.b
        if depth:
            op, rhs, maps, nodes = self._finite(k, base, depth)
        else:
            boundary, load = port.matched(k)
            op = base + _stamp(boundary, self.slot, len(self.keep))
            rhs = np.zeros(len(self.keep), complex)
            rhs[self.slot] = load
        q = spsolve(op.tocsc(), rhs, permc_spec="MMD_AT_PLUS_A")
        residual = np.linalg.norm(op @ q - rhs) / np.linalg.norm(rhs)
        field = np.zeros(self.full, complex)
        field[self.keep] = q[: len(self.keep)]
        field = field.reshape(len(self.r), len(self.z))
        current = port.weight @ q[self.slot] / port.norm
        gamma = 1 - g.z0 * current * np.exp(1j * beta * depth)
        accepted = (1 - abs(gamma) ** 2) / (2 * g.z0)
        power, directivity = self._radiation(k, field)
        result = dict(
            n=len(q),
            residual=residual,
            cutoff_error=sqrt(port.chi2[0]) / port.cutoff - 1,
            gamma=gamma,
            Y=y_dipole(gamma, g.z0),
            accepted=accepted,
            radiated=power,
            dBi=10 * np.log10(directivity),
        )
        if depth:
            # Recover voltage from the radial electric field inside the cable.
            profile = port.weight @ q[maps]
            incident = np.exp(-1j * beta * depth)
            at_end = 1 - g.z0 * profile[-1] / port.norm
            i = np.searchsorted(nodes, depth / 2)
            span = slice(i, i + self.p + 1)
            _, _, v, d = fem._basis(self.p, 1)
            current_mid = v[0] @ profile[span] / port.norm
            voltage_mid = (
                (d[0] @ profile[span])
                / (nodes[i + self.p] - nodes[i])
                * ETA
                / (2j * pi * k * g.fill)
            )
            s = (nodes[i] + nodes[i + self.p]) / 2
            delta = voltage_mid - g.z0 * current_mid
            total = voltage_mid + g.z0 * current_mid
            middle = delta / total * np.exp(2j * beta * s)
            result.update(
                remote=y_dipole(at_end * np.exp(2j * beta * depth), g.z0),
                middle=y_dipole(middle, g.z0),
                incident_error=abs(total / 2 * np.exp(-1j * beta * s) - incident),
                input_power=(1 - abs(at_end) ** 2) / (2 * g.z0),
            )
        return result
