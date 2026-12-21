"""A detached volume above soil, retaining the reflected field of the wall on itself."""

from dataclasses import dataclass
from functools import cached_property

import numpy as np
from numpy.polynomial import chebyshev as cheb

from ...assembly.wirecheck.cylinders import N
from ...assembly.wirecheck.mast import K
from ...assembly.wirecheck.system import Feed
from ...physics.joint.interpolate import _tensor_product
from ..reference import dyad, matrix, projection, radiation
from .coupling import Axis, Rule, sources
from .grid import CENTER, SIZE
from .system import FACTOR, POL, System


@dataclass(frozen=True)
class ReflectedWall:
    """Global interpolation for ground reflection. Unlike the direct field it is very smooth."""

    orders: tuple = (6, 3, 9)
    shift: float = 0.0

    @cached_property
    def axes(self):
        center = np.add(CENTER, (0, self.shift, 0))
        return tuple(Axis(n, h, 1, h, c) for n, h, c in zip(self.orders, SIZE, center, strict=True))

    @cached_property
    def xyz(self):
        return np.stack(
            np.meshgrid(*(a.points for a in self.axes), indexing="ij"), axis=-1
        ).reshape(-1, 3)

    def averages(self, grid):
        return tuple(a.averages(n) for a, n in zip(self.axes, grid.shape, strict=True))

    def evaluate(self, sampler, values):
        """Evaluate a reflected field at the direct-field interpolation nodes."""
        weights = []
        for a, b in zip(self.axes, sampler.axes, strict=True):
            x = (b.points - a.center) * 2 / a.width
            weights.append(cheb.chebvander(x, a.order - 1) @ a.expansion)
        return _tensor_product(weights, values).ravel()


@dataclass
class GroundWire:
    wire_map: projection.Map
    impedance: np.ndarray
    lookup: object

    @classmethod
    def assemble(cls, wire, *, rule=projection.Rule(), medium=dyad.Rule()):
        view = projection.wire_map(wire, rule)
        lookup = dyad.table(medium)
        point = matrix.fill(view.xyz, view.xyz, lookup)
        return cls(view, matrix.projected(view, view, point), lookup)

    def feed(self, wire, angular, cache):
        return Feed(wire, wire.matrix(cache) + self.impedance, angular)


class Reflections:
    """Reflected impedance reactions, including the wall-by-wire translation derivative."""

    def __init__(self, ground, wall=ReflectedWall()):
        self.wall = wall
        self.wire = ground.wire_map

        def project(diff):
            d = matrix.fill(wall.xyz, self.wire.xyz, ground.lookup, diff=diff)
            return self.wire.test(d.T).T

        self.cross = project(None)
        self.derivative = project("gap")
        self.self_term = matrix.fill(wall.xyz, wall.xyz, ground.lookup)


class SoilSystem(System):
    def __init__(self, feed, coupling, grid, reflection):
        super().__init__(feed, coupling, grid, shift=reflection.wall.shift)
        self.reflection = reflection
        self.average = reflection.wall.averages(grid)
        self.cross = reflection.cross[:, feed.cols]
        self.derivative = reflection.derivative[:, feed.cols]

    def lift(self, values):
        return _tensor_product(self.average, values)

    def compress(self, moments):
        return _tensor_product([a.T for a in self.average], moments)

    def wire(self, current):
        # The field is the negative of the reflected impedance reaction.
        return super().wire(current) - self.lift(self.cross @ current)

    def feedback(self, moment):
        return super().feedback(moment) - self.cross.T @ self.compress(moment).ravel()

    def apply(self, field):
        moment = self.grid.alpha * self.chi * field
        reaction = self.reflection.self_term @ self.compress(moment).ravel()
        return super().apply(field) + self.lift(reaction)

    def slope(self, state):
        # All wall cells translate together. The reflected wall self term is invariant in y.
        direct = self.coupling.forward(self.dy, state.current)
        reflected = -self.lift(self.derivative @ state.current)
        return -2 * self.impedance(state) ** 2 * np.sum((direct + reflected) * state.moment)

    def born(self):
        sampler = self.coupling.sampler
        direct = self.coupling.sample(self.feed.j0)
        reflected = -self.reflection.wall.evaluate(sampler, self.cross @ self.feed.j0)
        continuous = sampler.born(direct + reflected, 1 / self.feed.z0)
        voxel = -self.grid.alpha * self.feed.z0**2 * np.sum(self.wire(self.feed.j0) ** 2)
        return continuous, voxel

    def points(self, state=None):
        wire = self.reflection.wire
        full = np.zeros(wire.n, complex)
        full[self.feed.cols] = self.feed.j0 if state is None else state.current
        metal = wire.points(full)
        if state is None:
            return wire.xyz, metal
        xyz = np.vstack((wire.xyz, self.reflection.wall.xyz))
        return xyz, np.vstack((metal, self.compress(state.moment)))

    def transmit(self, state):
        bare = radiation.field(*self.points(), True)
        loaded = radiation.field(*self.points(state), True)
        return bare, loaded - bare

    def receive(self):
        """The incident wave and its Fresnel reflection illuminate both wire and wall."""
        xyz, weights = sources(self.feed.tube, self.feed.m, Rule(axial=9, angular=10))
        mirror = N * np.array([1.0, 1.0, -1.0])
        u = np.linalg.norm(N[:2])
        c, s = N[:2] / u
        te = np.array([-s, c, 0.0])
        tm = np.array([N[2] * c, N[2] * s, -u])
        down = np.array([-N[2] * c, -N[2] * s, -u])
        ((rte, rtm),) = radiation.boundary(N[2:3])[0]

        def voltage(direction):
            phase = np.exp(1j * K * (xyz @ direction))
            return np.column_stack([a @ phase for a in weights[:3]])

        v, ref = voltage(N), voltage(mirror)
        for pol in POL:
            image = rte * (te @ pol) * te + rtm * (tm @ pol) * down
            drive = v @ pol + ref @ image
            incoming = self.grid.plane(N, pol, self.center) + self.grid.plane(
                mirror, image, self.center
            )
            state = self.solve(drive=drive, incoming=incoming)
            yield FACTOR * (self.feed.b @ state.current), state.residual

    def powers(self, state, rule=radiation.Rule()):
        bare = radiation.flux(*self.points(), True, rule)
        flux = radiation.flux(*self.points(state), True, rule)
        absorbed = (
            -0.5 * self.grid.alpha.imag * self.chi.imag * np.vdot(state.field, state.field).real
        )
        accepted = 0.5 * (self.feed.b @ state.current).real
        work = 0.5 * (self.feed.b @ self.feed.j0).real
        scattered = radiation.flux(
            self.reflection.wall.xyz, self.compress(state.moment), True, rule
        ).sum()
        return dict(
            feed_W=accepted,
            radiated_W=flux.sum(),
            heat_W=absorbed,
            extinction_W=0.5 * np.vdot(self.wire(state.current), state.moment).real,
            scattered_W=scattered,
            sky_W=flux[0],
            ground_prop_W=flux[1],
            ground_evan_W=flux[2],
            imbalance=(flux.sum() + absorbed - accepted) / accepted,
            bare_feed_W=work,
            bare_sky_W=bare[0],
            bare_ground_prop_W=bare[1],
            bare_ground_evan_W=bare[2],
            bare_imbalance=(bare.sum() - work) / work,
        )
