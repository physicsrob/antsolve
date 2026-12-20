"""Differentiate a volume integral equation with the conductors eliminated.

The 3N unknowns are complex mean electric fields in N cubic cells. All
translations are rigid. The static interaction G between cells is therefore
fixed. Translating the body changes both directions of the metal interaction
and the propagation phase in the outgoing field.
"""

from dataclasses import dataclass

import numpy as np
from scipy.sparse.linalg import LinearOperator, gmres

from ...physics.joint.coupling import Metal
from ...physics.joint.interpolate import ETA, Region, Transfer
from ...physics.joint.power import metal_far
from ...physics.joint.receive import ANALYZERS, SIGHT
from ...physics.plate import model as plate
from ...physics.volume import wave
from ...physics.volume.vie import Cube

VIEW = SIGHT[None, :]
ANALYSIS = np.stack((ANALYZERS["p"], ANALYZERS["q"]))


@dataclass(frozen=True)
class State:
    current: np.ndarray
    field: np.ndarray
    moment: np.ndarray
    residual: float


@dataclass(frozen=True)
class Context:
    metal: Metal
    region: Region
    operator: np.ndarray

    @classmethod
    def sample(cls, metal, center, order=10, field_order=8):
        region = Region(order, center=tuple(center))
        operator = plate.electric(metal.model, region.points, order=field_order)
        return cls(metal, region, operator)


class VolumeSystem:
    """L E = E0 with L = 1 - chi (G + alpha B Z^-1 B^T)."""

    def __init__(self, context, cube: Cube, center, chi):
        self.metal, self.samples = context.metal, context.operator
        self.center = np.asarray(center, float)
        self.cube = cube
        self.chi = chi
        self.alpha = 1j * cube.k * cube.dv / ETA
        self.b = context.region.maps(cube.n, cube.side, center)
        # Differentiate the averaging map in x only, holding samples fixed.
        dx = self.b.average.copy()
        dx[0] = self.b.slope[0]
        self.bx = Transfer(dx, self.b.slope)

    def incident(self, current, *, motion=False):
        """Map a metal current to cell averages B i or B' i."""
        transfer = self.bx if motion else self.b
        return transfer.apply(self.samples @ current)

    def induced(self, moment, *, motion=False):
        """Return the induced current Z^-1 B^T m or Z^-1 B'^T m."""
        transfer = self.bx if motion else self.b
        voltage = self.samples.T @ transfer.transpose(moment)
        return self.metal.solve(voltage)

    def apply(self, field):
        body = self.chi * field
        current = self.induced(self.alpha * body)
        return field - self.cube.apply(body) - self.incident(current)

    def invert(self, rhs):
        # All solves share the same linear operator, including the slopes.
        def product(y):
            return self.apply(y.reshape(-1, 3)).ravel()

        op = LinearOperator((rhs.size, rhs.size), matvec=product, dtype=complex)
        x, info = gmres(op, rhs.ravel(), rtol=3e-12, restart=25, maxiter=6)
        x = x.reshape(-1, 3)
        scale = np.linalg.norm(rhs)
        residual = np.linalg.norm(self.apply(x) - rhs) / (scale if scale else 1.0)
        if info or not residual < 1e-10:
            raise ArithmeticError(f"volume residual {residual}, GMRES status {info}")
        return x, residual

    def solve(self):
        e, residual = self.invert(self.incident(self.metal.empty))
        m = self.alpha * self.chi * e
        current = self.metal.empty + self.induced(m)
        voltage = self.samples.T @ self.b.transpose(m)
        lhs = self.metal.Z @ current
        defect = np.linalg.norm(lhs - self.metal.v - voltage) / np.linalg.norm(self.metal.v)
        if not defect < 2e-9:
            raise ArithmeticError(f"metal residual {defect}")
        return State(current, e, m, max(residual, defect))

    def derivative(self, base, *, motion):
        if motion:
            # Differentiate the forward path and the field returned to the metal.
            fixed = self.induced(base.moment, motion=True)
            rhs = self.incident(base.current, motion=True) + self.incident(fixed)
        else:
            # dchi = 1 with imaginary permittivity held fixed.
            fixed = self.induced(self.alpha * base.field)
            rhs = self.cube.apply(base.field) + self.incident(fixed)
        de, residual = self.invert(rhs)
        dm = self.alpha * (self.chi * de + (0 if motion else base.field))
        di = fixed + self.induced(self.alpha * self.chi * de)
        return State(di, de, dm, residual)

    def emitted(self, moment, view):
        phase = np.exp(1j * self.cube.k * (view @ self.center))
        return phase[:, None] * wave.far(self.cube, moment, view)

    def far(self, state, view=VIEW, *, moved=None):
        outgoing = self.emitted(state.moment, view)
        if moved is not None:
            outgoing += 1j * self.cube.k * view[:, :1] * self.emitted(moved.moment, view)
        return outgoing + metal_far(self.metal.model, state.current, view)

    def powers(self, state, order=10):
        directions, weights = wave.sphere_rule(order)
        f = self.far(state, directions)
        total = weights @ np.sum(abs(f) ** 2, axis=1) / (2 * ETA)
        heat = -0.5 * self.alpha.imag * self.chi.imag * np.vdot(state.field, state.field).real
        accepted = 0.5 * (self.metal.v @ state.current).real
        return dict(
            feed_W=accepted,
            radiated_W=total,
            heat_W=heat,
            imbalance=(total + heat - accepted) / accepted,
        )

    def observables(self, state, *, base=None, motion=False):
        if base is None:
            z = 1 / (self.metal.v @ state.current)
            f = self.far(state)
        else:
            i = self.metal.v @ base.current
            z = -(self.metal.v @ state.current) / i**2
            f = self.far(state, moved=base if motion else None)
        return np.r_[z, ANALYSIS @ f[0]]

    def air(self):
        f = metal_far(self.metal.model, self.metal.empty, VIEW)
        return np.r_[self.metal.z0, ANALYSIS @ f[0]]
