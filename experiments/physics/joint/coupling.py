"""Two-way coupling for a 1 V source. All test functions are real.

Port powers use the complex conjugate. Reaction, including the reverse path
from the polarized cube to the metal, uses an ordinary transpose.
"""

from dataclasses import dataclass
from functools import cached_property

import numpy as np
from scipy import linalg, sparse

from ...bends import sectors
from .interpolate import CENTER, air_targets


class Metal:
    """Test and excite the same surface currents, optionally restricting the tube."""

    def __init__(self, model, *, modes=None, around=None):
        self.model = model
        self.k = model.k
        self.modes = modes
        if modes is None:
            self.lift = None
            self.Z, self.v = model.Z, model.v
        else:
            tube = sectors.projection(
                model.inc[: 3 * model.tube_faces, : model.nwire], around, modes
            )
            self.lift = sparse.block_diag(
                (tube, sparse.eye(len(model.v) - model.nwire)), format="csr"
            )
            self.Z = self.lift.T @ (model.Z @ self.lift)
            self.v = self.lift.T @ model.v

    @cached_property
    def _factor(self):
        return linalg.lu_factor(self.Z)

    def solve(self, rhs):
        return linalg.lu_solve(self._factor, rhs)

    def current(self, x):
        return self.lift @ x if self.lift is not None else x

    def voltage(self, w):
        return self.lift.T @ w if self.lift is not None else w

    @cached_property
    def empty(self):
        return self.solve(self.v)

    def impedance(self, x):
        return 1 / (self.v @ x)

    @cached_property
    def z0(self):
        return self.impedance(self.empty)


@dataclass(frozen=True)
class Coupled:
    metal: Metal
    coeff: np.ndarray
    feedback: np.ndarray
    state: object
    iterations: int
    change: float
    residual: float

    @property
    def z(self):
        return self.metal.impedance(self.coeff)

    @property
    def current(self):
        return self.metal.current(self.coeff)

    @property
    def dz(self):
        """Direct reciprocal impedance difference, including feed normalization."""
        m = self.metal
        return -self.z * m.z0 * (m.empty @ self.feedback)


def solve(metal, material, *, tol=5e-11, limit=32):
    """Iterate mutual scattering and check the *coupled* equation before return.

    A i = v + scattered voltage. An individual response to one incident
    field includes all scattering internal to that object. This iteration
    presumes weak inter-object feedback. It explicitly fails on divergence.
    """
    x = metal.empty
    for it in range(1, limit + 1):
        voltage, state = material.scatter(metal.current(x))
        f = metal.voltage(voltage)
        dx = metal.empty + metal.solve(f) - x
        change = np.linalg.norm(dx) / np.linalg.norm(x)
        if change <= tol:
            residual = np.linalg.norm(metal.Z @ x - metal.v - f) / np.linalg.norm(metal.v)
            if residual < max(3e-10, 100 * tol):
                return Coupled(metal, x, f, state, it, change, residual)
        x = x + dx
    raise ArithmeticError(f"coupled iteration stalled, last relative change {change:.2g}")


class Volume:
    """The electric dipole moment here is a *current* moment in ampere metres."""

    def __init__(self, cube, region, operator, chi, *, center=CENTER, nsource=None):
        self.cube, self.region, self.operator = cube, region, operator
        self.chi, self.center = np.asarray(chi, complex), center
        if self.chi.shape not in ((), (cube.n**3,)) or np.any(self.chi.imag > 0):
            raise ValueError("expected passive scalar contrast or one value per voxel")
        self.mapping = region.maps(cube.n, cube.side, center)
        # Set nsource to the wire count to exclude direct plate–block coupling.
        self.active = slice(None, nsource)
        self.scale = 1j * cube.k / cube.eta

    def sample(self, i):
        return self.operator[:, self.active] @ i[self.active]

    def scatter(self, i):
        incident = self.mapping.apply(self.sample(i))
        moment, total = self.cube.solve(incident, self.chi, method="fft", rtol=1e-12)
        f = np.zeros_like(i)
        f[self.active] = self.operator[:, self.active].T @ self.mapping.transpose(moment)
        return f, (moment, total)

    def air(self, metal):
        """Independent of the voxel grid. Units are ohms and ohms/metre."""
        sampled = self.sample(metal.current(metal.empty)) * metal.z0
        return -self.scale * air_targets(self.region, sampled, self.cube.side, self.center)

    def linearized(self, metal):
        """Differentiate this discretization at unit relative permittivity."""
        sampled = self.sample(metal.current(metal.empty)) * metal.z0
        e = self.mapping.apply(sampled)
        eprime = [self.mapping.apply(sampled, axis=d) for d in range(3)]
        factor = -self.scale * self.cube.dv
        return factor * np.asarray([(e * e).sum(), *(2 * (e * de).sum() for de in eprime)])

    def gradients(self, result):
        """Adjoint slopes of Z for uniform contrast and rigid translation.

        Each field here is normalized by port current. All internal
        self-interactions stay unchanged under rigid translation. Both
        cross interactions contribute the same reaction by reciprocity.
        """
        m, e = result.state
        sampled = self.sample(result.current)
        dchi = -self.scale * self.cube.dv * (e * e).sum()
        dx = [-2 * (m * self.mapping.apply(sampled, axis=d)).sum() for d in range(3)]
        return result.z**2 * np.array([dchi, *dx])

    def watts(self, result):
        _, total = result.state
        power = np.sum(self.chi.imag * (abs(total) ** 2).sum(axis=1))
        return -0.5 * self.scale.imag * self.cube.dv * power

    def material_slopes(self, result):
        """Complex derivative with respect to each voxel's scalar permittivity."""
        e = result.z * result.state[1]
        return -self.scale * self.cube.dv * (e * e).sum(axis=1)
