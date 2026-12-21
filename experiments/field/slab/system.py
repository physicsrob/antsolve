"""Eliminate the antenna and solve for the mean internal electric field in each voxel."""

from dataclasses import dataclass

import numpy as np
from scipy.sparse.linalg import LinearOperator, gmres

from ...assembly.wirecheck.cylinders import N, P, Q
from ...assembly.wirecheck.mast import K
from ...assembly.wirecheck.tables import ETA
from ...bends import fields
from ...physics.volume import wave
from .coupling import Rule, sources
from .grid import CENTER, EPS

POL = np.stack((P, Q))
FACTOR = -1j * K * ETA / (4 * np.pi)


@dataclass(frozen=True)
class State:
    current: np.ndarray
    field: np.ndarray
    moment: np.ndarray
    residual: float
    iterations: int


def wire_far(feed, current, directions):
    """Actual vector currents on the swept wire, integrated separately for radiation."""
    xyz, j = fields.elements(feed.currents(current), order=8, around=12)
    result = np.empty_like(directions, complex)
    for start in range(0, len(result), 16):
        sl = slice(start, start + 16)
        result[sl] = np.exp(1j * K * (directions[sl] @ xyz.T)) @ j
    return FACTOR * (result - directions * (directions * result).sum(axis=1, keepdims=True))


class System:
    def __init__(self, feed, coupling, grid, *, epsilon=EPS, shift=0.0):
        self.feed = feed
        self.coupling = coupling
        self.grid = grid
        self.chi = epsilon - 1
        self.center = np.add(CENTER, (0, shift, 0))
        self.maps = coupling.sampler.maps(grid, shift)
        self.dy = coupling.sampler.maps(grid, shift, slope=True)

    def wire(self, current):
        return self.coupling.forward(self.maps, current)

    def feedback(self, moment):
        return self.coupling.transpose(self.maps, moment)

    def apply(self, field):
        polarization = self.chi * field
        returning = self.feedback(self.grid.alpha * polarization)
        response = self.feed.admittance.solve(returning)
        return field - self.grid.apply(polarization) - self.wire(response)

    def solve(self, *, drive=None, incoming=None):
        """Apply the full Schur complement on every matrix product."""
        if drive is None:
            drive = self.feed.b
            bare = self.feed.j0
        else:
            bare = self.feed.admittance.solve(drive)
        rhs = self.wire(bare)
        if incoming is not None:
            rhs += incoming
        size = rhs.size
        count = 0

        def product(x):
            nonlocal count
            count += 1
            return self.apply(x.reshape(-1, 3)).ravel()

        op = LinearOperator((size, size), matvec=product, dtype=complex)
        solution, status = gmres(op, rhs.ravel(), rtol=5e-11, restart=24, maxiter=5)
        field = solution.reshape(-1, 3)
        moment = self.grid.alpha * self.chi * field
        returning = self.feedback(moment)
        current = bare + self.feed.admittance.solve(returning)
        residual = max(
            np.linalg.norm(self.apply(field) - rhs) / np.linalg.norm(rhs),
            np.linalg.norm(self.feed.a @ current - drive - returning) / np.linalg.norm(drive),
        )
        if status or not residual < 1e-8:
            raise ArithmeticError(f"coupled solve residual {residual} with status {status}")
        return State(current, field, moment, residual, count)

    def impedance(self, state):
        return 1 / (self.feed.b @ state.current)

    def reaction(self, state):
        """Independent difference from the reaction on the unloaded wire."""
        return (
            -self.feed.z0 * self.impedance(state) * np.sum(self.wire(self.feed.j0) * state.moment)
        )

    def slope(self, state):
        """Both directions of the moving coupling contribute the same reaction."""
        change = self.coupling.forward(self.dy, state.current)
        return -2 * self.impedance(state) ** 2 * np.sum(change * state.moment)

    def born(self):
        """Return the continuum and voxel-mean estimates of dZ/dRe(epsilon) in air."""
        if self.center[1] != CENTER[1]:
            raise ValueError("the continuous Born integral is fixed at the original position")
        sampled = self.coupling.sample(self.feed.j0)
        continuous = self.coupling.sampler.born(sampled, 1 / self.feed.z0)
        voxel = -self.grid.alpha * self.feed.z0**2 * np.sum(self.wire(self.feed.j0) ** 2)
        return continuous, voxel

    def transmit(self, state):
        air = wire_far(self.feed, self.feed.j0, N[None, :])
        metal = wire_far(self.feed, state.current, N[None, :])
        wall = self.grid.far(state.moment, N[None, :], self.center)
        return POL @ air[0], POL @ (metal + wall - air)[0]

    def receive(self):
        """Excite the wire and the entire wall with a 1 V/m wave incoming from N."""
        xyz, weights = sources(self.feed.tube, self.feed.m, Rule(axial=9, angular=10))
        phase = np.exp(1j * K * (xyz @ N))
        wave_test = np.column_stack([matrix @ phase for matrix in weights[:3]])
        for pol in POL:
            voltage = wave_test @ pol
            incident = self.grid.plane(N, pol, self.center)
            state = self.solve(drive=voltage, incoming=incident)
            yield FACTOR * (self.feed.b @ state.current), state.residual

    def powers(self, state, order=12):
        directions, w = wave.sphere_rule(order)
        metal = wire_far(self.feed, state.current, directions)
        scattered = self.grid.far(state.moment, directions, self.center)

        def integral(field):
            return w @ (abs(field) ** 2).sum(axis=1) / (2 * ETA)

        total = integral(metal + scattered)
        heat = -0.5 * self.grid.alpha.imag * self.chi.imag * np.vdot(state.field, state.field).real
        accepted = 0.5 * (self.feed.b @ state.current).real
        extinction = 0.5 * np.vdot(self.wire(state.current), state.moment).real
        return dict(
            feed_W=accepted,
            radiated_W=total,
            heat_W=heat,
            extinction_W=extinction,
            scattered_W=integral(scattered),
            imbalance=(total + heat - accepted) / accepted,
        )
