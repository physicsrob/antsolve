"""Conforming core and jacket with the open exterior eliminated analytically."""

from dataclasses import dataclass
from math import pi, sqrt

import numpy as np
from numpy.polynomial.legendre import legder, legvander
from scipy.linalg import solve
from scipy.special import hyp2f1, roots_jacobi, roots_legendre

# All lengths in units of sheet radius. u = 2 pi eps0 times V / line charge.
A, B = 1.0, 2.0


def log_slopes(x, m, count):
    """d/deta log P_(n-1/2)^(-m)(cosh eta) through n=count, x=cosh eta."""
    # Common factors cancel in the initial P_(1/2)/P_(-1/2).
    t = (1 - x) / 2
    ratio = hyp2f1(-0.5, 1.5, 1 + m, t) / hyp2f1(0.5, 0.5, 1 + m, t)
    out = np.empty(count + 1)
    out[0] = -0.5 * x + (m + 0.5) * ratio  # P_(-3/2)=P_(1/2)
    for n in range(1, count + 1):
        v = n - 0.5
        out[n] = v * x - (v - m) / ratio
        ratio = ((2 * v + 1) * x - (v - m) / ratio) / (v + m + 1)
    return out / sqrt(x * x - 1)


def exterior(radius, m, degree, modes):
    """Exterior energy and derivative pointing from air into the jacket."""
    x = radius / B
    s = sqrt(x * x - 1)
    focal = B * s
    count = 4 * (modes + 1)
    xi = (np.arange(count) + 0.5) * pi / count
    d = x - np.cos(xi)
    theta = np.arctan2(s * np.sin(xi), x * np.cos(xi) - 1)
    trace = np.cos(np.outer(theta, np.arange(degree + 1)))
    projected = trace / np.sqrt(d[:, None])

    # Normalized toroidal cosine transform of u/sqrt(d).
    waves = np.cos(np.outer(xi, np.arange(modes + 1)))
    waves[:, 1:] *= sqrt(2)
    coef = waves.T @ projected / count
    derivative = log_slopes(x, m, modes)[:, None] * coef
    energy = (
        s
        * s
        / x
        * (coef.T @ derivative + 0.5 * s / count * (projected.T @ (projected / d[:, None])))
    )
    normal = (0.5 * s * trace + d[:, None] ** 1.5 * (waves @ derivative)) / focal
    return energy, trace, normal


def _radial(nodes, p):
    """Degree p nodal basis on one unit interval, also sampled at both ends."""
    vander = legvander(nodes, p)
    coeff = np.linalg.inv(vander)
    t, w = roots_legendre(p + 8)
    shape = legvander(t, p) @ coeff
    gradient = legvander(np.r_[t, -1.0, 1.0], p - 1) @ legder(coeff, axis=0) * 2
    return (1 + t) / 2, w / 2, shape, gradient[:-2], gradient[-2:]


def element(start, radius, m, p, degree):
    """Energy divided by the uniform medium permittivity and charge scale."""
    nodes = np.r_[-1.0, roots_jacobi(p - 1, 1, 1)[0], 1.0]
    t, w, u, du, sides = _radial(nodes, p)
    rho = t + start
    angle = (np.arange(4 * degree + 32) + 0.5) * pi / (4 * degree + 32)
    n = np.arange(degree + 1)
    c = np.cos(np.outer(angle, n))
    dc = -n * np.sin(np.outer(angle, n))
    r = radius + np.outer(rho, np.cos(angle))

    def form(basis, weight):
        return basis.T @ (weight[:, :, None] * basis[None]) / len(angle)

    def product(values, entries):
        block = np.einsum("qi,qj,qab->iajb", values, values, entries)
        size = (p + 1) * len(n)
        return block.reshape(size, size)

    jac = (w * rho / radius)[:, None] * r
    radial = product(du, form(c, jac))
    other = form(dc, jac / rho[:, None] ** 2) + form(c, m * m * jac / r**2)
    return radial + product(u, other), sides


def _density(radius, reaction):
    """Infer physical sheet density from the work of virtual potential traces."""
    n = len(reaction)
    theta = (np.arange(2 * n) + 0.5) * pi / (2 * n)
    c = np.cos(np.outer(theta, np.arange(n)))
    weight = 1 + A / radius * np.cos(theta)
    mass = c.T @ (weight[:, None] * c) / len(theta)
    return solve(mass, reaction, assume_a="pos")


@dataclass
class Meridian:
    """Separate stiffnesses keep the derivative and energy comparisons explicit."""

    radius: float
    order: int
    degree: int
    core: np.ndarray
    coat: np.ndarray
    outside: np.ndarray
    basis: np.ndarray
    normal: np.ndarray
    sides: np.ndarray

    @classmethod
    def build(cls, radius, m=1, order=12, degree=12, modes=64):
        if radius <= B or m < 0 or order < 2 or degree < 1 or modes < degree:
            raise ValueError("invalid circular geometry or approximation")
        core, sides = element(0, radius, m, order, degree)
        coat, _ = element(A, radius, m, order, degree)
        outside, basis, normal = exterior(radius, m, degree, modes)
        return cls(radius, order, degree, core, coat, outside, basis, normal, sides)

    def solve(self, eps, *, relaxed=False):
        if not eps > 0:
            raise ValueError("energy check requires positive real permittivity")
        p = self.order
        n = self.degree + 1
        size = (2 * p + 1) * n
        block = (p + 1) * n
        matrix = np.zeros((size, size))
        matrix[:block, :block] += self.core
        matrix[-block:, -block:] += eps * self.coat
        matrix[-n:, -n:] += self.outside
        source = np.zeros(size)
        source[p * n : p * n + 2] = [1.0, A / (2 * self.radius)]
        # At the section origin only the mean mode has a free value.
        free = np.r_[0, n:size]
        if relaxed:
            # Force a constant section potential, leaving its mean free.
            free = free[(free <= p * n) | (free >= (p + 1) * n)]
        x = np.zeros_like(source)
        x[free] = solve(matrix[np.ix_(free, free)], source[free], assume_a="pos")
        u = x.reshape(-1, n)
        g = source @ x
        core = x[:block] @ self.core @ x[:block]
        shell = x[-block:] @ self.coat @ x[-block:]
        exterior = u[-1] @ self.outside @ u[-1]
        d_core = self.sides[1] @ u[: p + 1]
        d_start, d_end = self.sides @ u[p:]
        flux = A * (d_core - eps * d_start)
        extra = {}
        if relaxed:
            reaction = matrix[p * n : (p + 1) * n] @ x
            density = _density(self.radius, reaction)
            at_a = self.basis @ (flux - density)
            extra = dict(
                density=density,
                conservation=abs(density[0] + A / (2 * self.radius) * density[1] - 1),
            )
        else:
            at_a = self.basis @ flux - 1
        at_b = self.basis @ (eps * d_end) + self.normal @ u[-1]
        return dict(
            g=g,
            h=u[p, 1],
            h2=u[p, 2] if n > 2 else 0.0,
            bound_h=A * (eps - 1) * d_start[1],
            core=core,
            jacket=eps * shell,
            outside=exterior,
            derivative=-shell,
            residual=np.linalg.norm((matrix @ x - source)[free]),
            jump_a=np.max(np.abs(at_a)),
            jump_b=np.max(np.abs(at_b)) * A,
            **extra,
        )
