"""Use boundary currents on the same solid as the full volume calculation."""

from functools import cached_property

import numpy as np

from .interpolate import ETA


def test_sources(body, metal, fields, *, order=6):
    """Wire and sheet fields tested on the closed dielectric boundary."""
    e, h = fields(metal, body.points, order=order)
    shape = (*body.points.shape, len(metal.v))
    return body.test(e.reshape(shape), h.reshape(shape))


class Boundary:
    """Explicitly test at the actual triangle nodes for direct comparisons."""

    def __init__(self, body, b, chi):
        self.body, self.b, self.chi = body, b, chi

    def scatter(self, i):
        q = self.body.solve(1 + self.chi, self.b @ i)
        return -self.body.reaction(self.b, q), q

    def slope(self, result):
        # Derivative of the material block, holding the tested incident
        # fields fixed. Port normalization accounts for metal feedback.
        b0 = (self.b @ result.current) * result.z
        return self.body.reaction(b0, self.body.derivative(1 + self.chi, b0))


class Sampled:
    """Project sampled metal fields onto a rigidly translated solid.

    Keep the dense matrix of *samples*, independent of the block mesh.
    Apply the remaining interpolation and testing only on vectors.
    """

    def __init__(self, body, fields, region):
        from numpy.polynomial import chebyshev as cheb

        self.body = body
        self.fields = fields
        pos = (body.points - region.center) * 2 / region.width
        if np.abs(pos).max() > 1 + 1e-13:
            raise ValueError("block lies outside the metal-field samples")
        p = cheb.chebvander(pos.T, region.order - 1)
        self.w = p @ region.expansion
        self.dw = p[..., :-1] @ cheb.chebder(region.expansion, scl=2 / region.width)

    def _interpolate(self, axis):
        w = (self.dw[j] if j == axis else self.w[j] for j in range(3))
        return np.einsum("ia,ib,ic->iabc", *w).reshape(len(self.body.points), -1)

    @cached_property
    def full(self):
        return self._interpolate(None).astype(complex)

    def test(self, i, *, axis=None):
        w = self.full if axis is None else self._interpolate(axis)
        return self.body.test(*(w @ (f @ i).reshape(-1, 3) for f in self.fields))

    def feedback(self, q):
        j, m = self.body.moments(q)
        # Undo testing with the magnetic minus sign in the electric reaction.
        e, h = self.fields
        return e.T @ (self.full.T @ j).ravel() - ETA * h.T @ (self.full.T @ m).ravel()


class SampledBoundary:
    """PMCHWT response. No air subtraction, even at epsilon_r = 1."""

    def __init__(self, sampling, chi):
        self.sampling, self.body, self.chi = sampling, sampling.body, chi

    def scatter(self, i):
        q = self.body.solve(1 + self.chi, self.sampling.test(i))
        return self.sampling.feedback(q), q

    def gradients(self, result):
        # For the interior term use the derivative of the tested matrix.
        # M = magnetic currents divided by eta_air. The reaction metric
        # diag(-I,+I) makes the transmission matrix transpose symmetric.
        q = result.state * result.z
        dm = self.body.medium(1 + self.chi, derivative=True)
        slope = -self.body.reaction(q, dm @ q)
        motion = [
            2 * self.body.reaction(self.sampling.test(result.current * result.z, axis=d), q)
            for d in range(3)
        ]
        return np.asarray([slope, *motion])

    def watts(self, result):
        from ..boundary.reference import sphere_rule

        directions, weights = sphere_rule(9)
        f = self.body.far(result.state, directions)
        sca = weights @ np.sum(np.abs(f) ** 2, axis=1) / (2 * ETA)
        ext = 0.5 * np.vdot(result.state, self.sampling.test(result.current)).real
        return ext - sca
