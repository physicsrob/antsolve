"""Rectangular rooftop EFIE for the mirror symmetries of the driven dipole."""

from dataclasses import dataclass
from functools import cached_property

import numpy as np
from scipy import sparse, special

from ...galerkin import reference

L = reference.HALF_LENGTH_M
K = reference.electrical_length(299792458)
FACTOR = 1j * reference.ETA / (4 * np.pi * K)


def contour(order, cutoff, *, tail):
    """Integrate exp(-j K R)/R in half-length units with separated Gaussians."""

    def panel(start, stop, n):
        x, w = special.roots_legendre(n)
        return (start + stop + (stop - start) * x) / 2, (stop - start) * w / 2

    radius = 0.625
    # Rotate the origin end of the Yukawa integral with the screening parameter.
    t, w = panel(0, radius, 2 * order)
    nodes = [(1j * t, 1j * w)]
    theta, w = panel(np.pi / 2, 0, 2 * order)
    arc = radius * np.exp(1j * theta)
    nodes.append((arc, 1j * arc * w))
    while radius < cutoff:
        nodes.append(panel(radius, 2 * radius, order))
        radius *= 2
    if tail:
        s, w = panel(0, 1 / radius, order)
        nodes.append((1 / s, w / s**2))
    t, w = (np.concatenate(items) for items in zip(*nodes))
    return t, w * np.exp((K / (2 * t)) ** 2) * (2 / np.sqrt(np.pi))


@dataclass(frozen=True)
class Axis:
    """Knots on [0,1]. Unit-integral pulses on the positive half, unit-peak hats.

    Mirrored to [-1,1]. The hat derivative is in the pulse space of opposite
    parity. Hats have no normal flux through the two outer rims.
    """

    positive: np.ndarray
    odd_hat: bool

    def __post_init__(self):
        u = self.positive
        if u[0] != 0 or u[-1] != 1 or np.any(np.diff(u) <= 0):
            raise ValueError("expected increasing knots from 0 to 1")

    @property
    def n(self):
        return len(self.positive) - 1

    @cached_property
    def knots(self):
        return np.r_[-self.positive[:0:-1], self.positive]

    @cached_property
    def derivative(self):
        """Columns of pulse coefficients for hat derivatives."""
        d = np.eye(self.n)
        return (np.eye(self.n, k=1) - d)[:, int(self.odd_hat) :]

    @cached_property
    def jumps(self):
        """First distributional pulse derivatives and second hat derivatives."""
        widths = np.diff(self.positive)
        a = np.eye(self.n) / widths
        p = np.vstack(((1 if self.odd_hat else -1) * a[::-1], a))
        d = np.diff(p, axis=0, prepend=0.0, append=0.0)
        return d, d @ self.derivative

    def potential(self, t, at):
        """One-dimensional Gaussian integrals of all pulses and hats at points."""
        r = self.knots - at[:, None]
        s = t * r
        f1 = (np.sqrt(np.pi) / (2 * t)) * special.erf(s)
        f2 = r * f1 + np.expm1(-s * s) / (2 * t**2)
        a, b = self.jumps
        return -f1 @ a, f2 @ b

    def gram(self, t):
        """Pulse/pulse and hat/hat integrals of a Gaussian over both intervals."""
        r = self.knots[:, None] - self.knots
        s = t * r
        a, b = self.jumps
        f = (np.sqrt(np.pi) / 2) * s * special.erf(s)
        g = np.expm1(-s * s)
        f2 = (f + g / 2) / t**2
        f4 = ((s * s + 1.5) * f + 0.5 * (s * s + 1) * g - s * s) / (6 * t**4)
        return -a.T @ f2 @ a, b.T @ f4 @ b


@dataclass(frozen=True)
class Plate:
    """The basis order is longitudinal (z) followed by transverse (y)."""

    y: Axis
    z: Axis

    @cached_property
    def divergence(self):
        dz = sparse.kron(sparse.eye(self.y.n), self.z.derivative)
        dy = sparse.kron(self.y.derivative, sparse.eye(self.z.n))
        return sparse.hstack((dz, dy), format="csr")

    def matrix(self, order):
        """Compute the sheet self equation, including coincident supports."""
        smallest = min(np.diff(axis.positive).min() for axis in (self.y, self.z))
        t, w = contour(order, 6 / smallest, tail=True)
        y, z = [list(zip(*(a.gram(ti) for ti in t))) for a in (self.y, self.z)]

        def gram(i, j):
            first = np.asarray(y[i]).reshape(len(t), -1)
            second = np.asarray(z[j]).reshape(len(t), -1)
            m, n = self.y.n - i, self.z.n
            whole = first.T @ (w[:, None] * second)
            return whole.reshape(m, m, n, n).transpose(0, 2, 1, 3).reshape(m * n, m * n)

        d = self.divergence
        block = -d.T @ gram(0, 0) @ d
        n = self.y.n * self.z.n
        block[:n, :n] += K**2 * gram(0, 1)
        block[n:, n:] += K**2 * gram(1, 0)
        return FACTOR * (block + block.T) / 2
