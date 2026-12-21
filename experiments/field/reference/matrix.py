"""Test the half-space dyad on the smooth-field current moments."""

from dataclasses import dataclass

import numpy as np

from . import dyad, projection


@dataclass
class Geometry:
    wire: projection.Map
    rod: projection.Map
    lift: float

    @classmethod
    def make(cls, wire, rod, lift, rule=projection.Rule()):
        return cls(projection.wire_map(wire, rule), projection.rod_map(rod, rule), lift)

    def coordinates(self):
        up = np.array([0.0, 0.0, self.lift])
        return self.wire.xyz + up, self.rod.xyz + up


@dataclass
class Blocks:
    wire: np.ndarray
    rod: np.ndarray
    cross: np.ndarray

    def bilinear(self, wire, rod):
        u = wire.ravel()
        value = u @ (self.wire @ u)
        if rod is not None:
            v = rod.ravel()
            value += v @ (self.rod @ v + 2 * (self.cross @ u))
        return value


def fill(x, y, lookup, diff=None):
    """Bound temporary tensors, using reciprocity only within one object."""
    same = x is y
    out = np.empty((x.size, y.size), complex)
    for start in range(0, len(x), 48):
        stop = min(len(x), start + 48)
        j = start if same else 0
        data = dyad.dyadic(x[start:stop], y[j:], lookup=lookup, diff=diff)
        sl = slice(3 * start, 3 * stop)
        out[sl, 3 * j :] = data
        if same:
            out[3 * j :, sl] = data.T
    return out


def projected(target, source, kernel):
    work = target.test(kernel)
    return source.test(work.T).T


class Ground:
    def __init__(self, geometry, rule=dyad.Rule()):
        self.w, self.r = geometry.coordinates()
        lookup = dyad.table(rule)

        def matrices(diff):
            return Blocks(
                fill(self.w, self.w, lookup, diff),
                fill(self.r, self.r, lookup, diff),
                fill(self.r, self.w, lookup, diff),
            )

        self.value = matrices(None)
        self.height = matrices("height")
        self.gap = fill(self.r, self.w, lookup, "gap")

    def project(self, geometry):
        w, r = geometry.coordinates()
        if (
            w.shape != self.w.shape
            or r.shape != self.r.shape
            or not np.allclose(self.w, w, atol=1e-12, rtol=0)
            or not np.allclose(self.r, r, atol=1e-12, rtol=0)
        ):
            raise ValueError("the spatial kernel belongs to different source points")
        a, b = geometry.wire, geometry.rod
        return Blocks(
            projected(a, a, self.value.wire),
            projected(b, b, self.value.rod),
            projected(b, a, self.value.cross),
        )
