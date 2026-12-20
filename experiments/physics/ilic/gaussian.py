"""Weak VIE kernel on rectangular elements with two reflection symmetries."""

from dataclasses import dataclass
from functools import cached_property

import numpy as np
from scipy.special import roots_laguerre, roots_legendre


def rule(k, shortest, order):
    """Contour-integral Gaussians for exp(-j k r)/(4 pi r), 0 < r <= sqrt(3)."""
    pivot = np.sqrt(k / (2 * np.sqrt(3)))
    a = np.pi / 4
    left = pivot * np.exp(-a)
    right = pivot * np.exp(a)
    # Imaginary axis from 0 to j*left. Use u = -k²/(4t²) - (k/(2*left))².
    u, w = roots_laguerre(order)
    shift = (k / (2 * left)) ** 2
    t = 0.5j * k / np.sqrt(u + shift)
    yield t, w * t / (2 * (u + shift)) * np.exp(-shift)
    # Logarithmic spiral from j*left to right.
    s, w = roots_legendre(3 * order)
    t = pivot * np.exp(a * (1j + (1 - 1j) * s))
    yield t, w * t * a * (1 - 1j) * np.exp((k / (2 * t)) ** 2)
    # Positive real axis in log panels, then inverse t near infinity.
    s, w = roots_legendre(order)
    length = np.log(7 / (shortest * right))
    panels = int(np.ceil(length / 1.5))
    h = length / (2 * panels)
    t = right * np.exp((s + 1 + 2 * np.arange(panels)[:, None]) * h)
    yield t.ravel(), (w * h * t * np.exp((k / (2 * t)) ** 2)).ravel()
    u, v = roots_legendre(4)
    t = 14 / (shortest * (u + 1))
    yield t, v * t / (u + 1) * np.exp((k / (2 * t)) ** 2)


def _integrals(t, edges, linear=True, mirror=False, order=26):
    """Project a Gaussian and its first two x derivatives onto local Legendre bases.

    Hold r = x-y fixed. Integrate the product of basis functions on the overlap
    in x analytically, then do 1D quadrature in r between the overlap knots.
    """
    n = len(edges) - 1
    degree = 2 if linear else 1
    target = edges
    source = -edges if mirror else edges
    a = target[:-1][None, :, None, None]
    b = target[1:][None, :, None, None]
    c = source[1:] if mirror else source[:-1]
    d = source[:-1] if mirror else source[1:]
    c, d = c[None, None, :, None], d[None, None, :, None]
    width, height = b - a, d - c
    knots = a - d, np.minimum(a - c, b - d), np.maximum(a - c, b - d), b - c
    t = t[:, None, None, None]
    # The spiral stays inside this cutoff for the tested frequencies.
    bound = np.where(np.abs(t.imag) == 0, 7 / np.abs(t), np.inf)
    q, w = roots_legendre(order)
    out = np.zeros((3, len(t), n, degree, n, degree), dtype=t.dtype)
    for low, high in zip(knots, knots[1:]):
        lo = np.clip(low, -bound, bound)
        hi = np.clip(high, -bound, bound)
        h = (hi - lo) / 2
        r = lo + h * (q + 1)
        left, right = np.maximum(a, r + c), np.minimum(b, r + d)
        area = np.maximum(0, right - left)
        g = np.exp(-((t * r) ** 2)) * (w * h * area / np.sqrt(width * height))
        polynomials = [(0, 0, None)]
        if linear:
            x = np.sqrt(3) * (left + right - a - b) / width
            y = np.sqrt(3) * (left + right - 2 * r - c - d) / height
            polynomials += [(1, 0, x), (0, 1, y), (1, 1, x * y + area**2 / (width * height))]
        factor = -2 * t * t * r
        for i, val in enumerate((g, g * factor, g * (factor**2 - 2 * t * t))):
            for p, q1, product in polynomials:
                term = val.sum(-1) if product is None else np.einsum("...i,...i->...", val, product)
                out[i, :, :, p, :, q1] += -term if mirror and q1 else term
    return out.reshape(3, len(t), n * degree, n * degree)


@dataclass(frozen=True)
class Grid:
    """Use only y,z > 0. Wire axis is at x=y=0, the near face is at x=0.01 m."""

    x: np.ndarray
    y: np.ndarray
    z: np.ndarray
    linear: bool = True

    @property
    def shape(self):
        return tuple((1 + int(self.linear)) * (len(x) - 1) for x in (self.x, self.y, self.z))

    @property
    def shortest(self):
        return min(np.diff(u).min() for u in (self.x, self.y, self.z))


def _blocks(k, grid, t, weights):
    xa, xb, xc = _integrals(t, grid.x, grid.linear)
    y = _integrals(t, grid.y, grid.linear)
    ym = _integrals(t, grid.y, grid.linear, True)
    z = _integrals(t, grid.z, grid.linear)
    zm = _integrals(t, grid.z, grid.linear, True)
    ya, yb, _ = y + ym
    ye, yd, yc = y - ym
    za, zb, _ = z - zm
    ze, zd, zc = z + zm
    scale = weights[:, None, None] / (2 * np.pi**1.5)
    xc += k**2 * xa
    yc += k**2 * ye
    zc += k**2 * ze
    return xa, xb, xc, ya, yb, yd, yc, za * scale, zb * scale, zd * scale, zc * scale


@dataclass(frozen=True)
class Kernel:
    grid: Grid
    k: float
    order: int = 8

    @cached_property
    def blocks(self):
        return tuple(
            tuple(np.ascontiguousarray(x) for x in _blocks(self.k, self.grid, t, w))
            for t, w in rule(self.k, self.grid.shortest, self.order)
        )

    def apply(self, e):
        """Apply the electric-volume operator to one vector of field coefficients."""
        nx, ny, nz = self.grid.shape
        result = np.zeros((3, nz, ny, nx), complex)
        e0 = np.ascontiguousarray(e, dtype=complex)
        for batch in self.blocks:
            # For real Gaussians multiply the real and imaginary parts together.
            # Carry this extra index between x and z so each successive matrix
            # product can read a transposed view without copying the tensor.
            dtype = batch[0].dtype
            width = 2 if dtype.kind == "f" else 1
            u = e0.view(dtype).reshape(3, nx, ny, nz, width)
            ex, ey, ez = u.transpose(0, 1, 4, 3, 2).copy().reshape(3, nx, -1)
            out = np.zeros((3, nz, ny * nx * width), dtype=dtype)

            def along_y(f):
                return f.reshape(-1, nx * width * nz, ny).swapaxes(1, 2)

            def along_z(f):
                return f.reshape(-1, ny * nx * width, nz).swapaxes(1, 2)

            for start in range(0, len(batch[0]), 8):
                xa, xb, xc, ya, yb, yd, yc, za, zb, zd, zc = (v[start : start + 8] for v in batch)
                ax = along_y(xb @ ex)
                ay = along_y(xa @ ey)
                az = along_y(xa @ ez)
                mixed = along_y(xb @ ez)
                fx = along_z(ya @ along_y(xc @ ex) + yd @ along_y(xb @ ey))
                fy = along_z(yb @ ax + yc @ ay)
                fz = along_z(ya @ ax + yd @ ay)
                out[0] += (za @ fx + zd @ along_z(ya @ mixed)).sum(0)
                out[1] += (za @ fy + zd @ along_z(yb @ az)).sum(0)
                out[2] += (zb @ fz + zc @ along_z(ya @ az)).sum(0)
            result += out.view(complex).reshape(result.shape)
        return result.transpose(0, 3, 2, 1).reshape(e.shape)
