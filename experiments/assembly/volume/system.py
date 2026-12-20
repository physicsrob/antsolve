"""Eliminate the metal and solve for the internal electric fields in two lossy blocks."""

from dataclasses import dataclass
from functools import cached_property

import numpy as np
from scipy import linalg
from scipy.sparse.linalg import LinearOperator, gmres

from ...bends import rwg
from ...physics.joint.interpolate import ETA, Region, Transfer
from ...physics.plate import model as plate
from ...physics.volume import wave
from .check import EPS
from .green import Pair

VIEW = np.array([[2.0, -1, 2]]) / 3
POLAR = np.array([[-4.0, 2, 5], [3, 6, 0]]) / (3 * np.sqrt(5))
SLOPES = ("dx_", "dx_B_", "deps_A_", "deps_B_")


class Metal:
    """Unrestricted metal coefficients, real reciprocal trial and test functions."""

    def __init__(self, model):
        self.model = model
        self.k = model.k
        self.Z = model.Z
        self.v = model.v

    @cached_property
    def factor(self):
        return linalg.lu_factor(self.Z)

    def solve(self, voltage):
        return linalg.lu_solve(self.factor, voltage)

    @cached_property
    def empty(self):
        return self.solve(self.v)

    def samples(self, points, order):
        return plate.electric(self.model, points, order)

    def far(self, current, directions):
        outgoing = (self.model.inc @ current).reshape(-1, 3)
        xyz, weights = rwg.elements(self.model.mesh, outgoing)
        f = np.empty_like(directions, complex)
        for i in range(0, len(f), 32):
            sl = slice(i, i + 32)
            f[sl] = np.exp(1j * self.k * (directions[sl] @ xyz.T)) @ weights
        transverse = f - (directions * f).sum(axis=1)[:, None] * directions
        return (-1j * self.k * ETA / (4 * np.pi)) * transverse


@dataclass(frozen=True)
class Samples:
    metal: Metal
    regions: tuple
    matrices: tuple

    @classmethod
    def compute(cls, metal, centers, cheb, field):
        regions = tuple(Region(cheb, tuple(p)) for p in centers)
        return cls(metal, regions, tuple(metal.samples(r.points, field) for r in regions))


@dataclass(frozen=True)
class State:
    current: np.ndarray
    field: np.ndarray
    moment: np.ndarray
    residual: float


class System:
    """E = B i + G chi E and Z i = v + B^T alpha chi E."""

    def __init__(self, samples: Samples, pair: Pair, eps=EPS, *, omit=False):
        self.metal = samples.metal
        self.pair = pair
        self.cube = pair.cube
        self.alpha = 1j * self.cube.k * self.cube.dv / ETA
        self.chi = (np.asarray(eps, complex) - 1).reshape(2, 1, 1)
        self.omit = omit
        self.matrices = samples.matrices
        self.maps = []
        for region, center in zip(samples.regions, pair.centers, strict=True):
            b = region.maps(self.cube.n, self.cube.side, center)
            dx = b.average.copy()
            dx[0] = b.slope[0]
            self.maps.append((b, Transfer(dx, b.slope)))

    def incident(self, current, moving=None):
        """Cell means of the metal field. For a motion, only differentiate moving blocks."""
        out = np.zeros((2, self.cube.n**3, 3), complex)
        for i, mat in enumerate(self.matrices):
            if moving is None or i in moving:
                out[i] = self.maps[i][moving is not None].apply(mat @ current)
        return out

    def feedback(self, moments, moving=None):
        """Test the radiated field against the real conductor functions."""
        voltage = np.zeros_like(self.metal.v, complex)
        for i, mat in enumerate(self.matrices):
            if moving is None or i in moving:
                voltage += mat.T @ self.maps[i][moving is not None].transpose(moments[i])
        return voltage

    def apply(self, field):
        polarized = self.chi * field
        induced = self.metal.solve(self.feedback(self.alpha * polarized))
        return field - self.incident(induced) - self.pair.apply(polarized, omit=self.omit)

    def invert(self, rhs):
        op = LinearOperator(
            (rhs.size,) * 2, lambda v: self.apply(v.reshape(rhs.shape)).ravel(), dtype=complex
        )
        x, status = gmres(op, rhs.ravel(), rtol=1e-11, restart=25, maxiter=6)
        field = x.reshape(rhs.shape)
        residual = np.linalg.norm(self.apply(field) - rhs) / (np.linalg.norm(rhs) or 1.0)
        if status or not residual < 1e-10:
            raise ArithmeticError(f"volume solve residual {residual} with status {status}")
        return field, residual

    def solve(self):
        field, residual = self.invert(self.incident(self.metal.empty))
        moments = self.alpha * self.chi * field
        rhs = self.metal.v + self.feedback(moments)
        current = self.metal.solve(rhs)
        defect = np.linalg.norm(self.metal.Z @ current - rhs) / np.linalg.norm(self.metal.v)
        if not defect < 2e-9:
            raise ArithmeticError(f"metal residual {defect}")
        return State(current, field, moments, max(defect, residual))

    def derivative(self, base, name):
        """Return a full tangent solution, including both paths between the two moving grids."""
        if self.omit or name not in SLOPES:
            raise ValueError(
                "differentiate the physical model in one of the four prescribed directions"
            )
        moved = None
        if name.startswith("dx"):
            moved = (0, 1) if name == "dx_" else (1,)
            fixed = self.metal.solve(self.feedback(base.moment, moved))
            change = self.incident(base.current, moved)
            rhs = change + self.incident(fixed)
            reaction = -2 * np.sum(base.moment * change)
            if moved == (1,):
                cross = self.pair.apply(self.chi * base.field, slope=True)
                rhs += cross
                reaction -= np.sum(base.moment * cross)
            extra = 0
        else:
            select = 0 if name == "deps_A_" else 1
            extra = np.zeros_like(base.field)
            extra[select] = base.field[select]
            fixed = self.metal.solve(self.feedback(self.alpha * extra))
            rhs = self.incident(fixed) + self.pair.apply(extra)
            reaction = -self.alpha * np.sum(extra**2)
        field, residual = self.invert(rhs)
        response = self.alpha * self.chi * field
        current = fixed + self.metal.solve(self.feedback(response))
        # The reaction calculation does not require the tangent field.
        np.testing.assert_allclose(-self.metal.v @ current, reaction, rtol=1e-8, atol=1e-14)
        return State(current, field, response + self.alpha * extra, residual), moved

    def far(self, state, directions=VIEW, *, base=None, moving=None):
        out = self.metal.far(state.current, directions)
        for i, center in enumerate(self.pair.centers):
            field = wave.far(self.cube, state.moment[i], directions)
            if moving and i in moving:
                phase_slope = 1j * self.cube.k * directions[:, :1]
                field += phase_slope * wave.far(self.cube, base.moment[i], directions)
            out += np.exp(1j * self.cube.k * (directions @ center))[:, None] * field
        return out

    def air(self):
        current = self.metal.empty
        far = self.metal.far(current, VIEW)
        return np.r_[1 / (self.metal.v @ current), POLAR @ far[0]]

    def observations(self, state, *, base=None, moving=None):
        current = self.metal.v @ state.current
        z = 1 / current if base is None else -current / (self.metal.v @ base.current) ** 2
        far = self.far(state, base=base, moving=moving)
        return np.r_[z, POLAR @ far[0]]

    def powers(self, state, order=10):
        directions, weights = wave.sphere_rule(order)
        field = self.far(state, directions)
        rad = weights @ (abs(field) ** 2).sum(1) / (2 * ETA)
        heat = (
            -0.5
            * self.alpha.imag
            * self.chi.imag.ravel()
            * (abs(state.field) ** 2).sum(axis=(1, 2))
        )
        feed = 0.5 * (self.metal.v @ state.current).real
        return dict(
            feed_W=feed,
            radiated_W=rad,
            heat_A_W=heat[0],
            heat_B_W=heat[1],
            imbalance=(rad + heat.sum() - feed) / feed,
        )
