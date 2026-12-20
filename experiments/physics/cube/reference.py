"""Bare dipole slopes at zero dielectric contrast, using spectral cylinder currents."""

from dataclasses import dataclass
from functools import lru_cache
from math import pi

import numpy as np
from scipy import special

from experiments.galerkin import reference as tube

CENTER_M = (-0.075, 0.025, 0.155)
SIDE_M = 0.08


@dataclass(frozen=True)
class Dipole:
    half_length_m: float = 0.25
    radius_m: float = 0.001
    drive_width_m: float = 0.5 / 21
    frequency_hz: float = 299_792_458

    @property
    def k(self):
        return 6.283185308 * self.frequency_hz / 299.8e6

    @property
    def factor(self):
        """-j omega epsilon, using the same constants as the wire calculation."""
        return -1j * self.k / tube.ETA


def _interval(a, b, n):
    u, w = special.roots_legendre(n)
    return (a + b) / 2 + (b - a) * u / 2, w * ((b - a) / 2)


def _polar(x0, x1, y0, y1, order):
    """Radii and area weights over a rectangle in the transverse plane.

    Reflect x if needed. The accepted rectangle straddles y=0 and lies wholly
    on one side of x=0. For each radius integrate the available angle exactly.
    """
    a, b = sorted((abs(x0), abs(x1)))
    if x0 * x1 <= 0 or not y0 <= 0 <= y1:
        raise ValueError("box must lie to one side in x and straddle y=0")
    upper = np.asarray([-y0, y1])
    cuts = np.unique([a, b, *np.hypot(a, upper), *np.hypot(b, upper)])
    t, w = _interval(0, pi / 2, order)
    # The angle has square-root edges at the break points.
    radius = cuts[:-1, None] + np.diff(cuts)[:, None] * np.sin(t) ** 2
    dr = np.diff(cuts)[:, None] * (np.sin(2 * t) * w)
    lo = np.arccos(np.minimum(1.0, b / radius))
    hi = np.arccos(a / radius)
    arc = sum(
        np.maximum(0.0, np.minimum(hi, np.arcsin(np.minimum(1.0, h / radius))) - lo) for h in upper
    )
    return radius.ravel(), (radius * dr * arc).ravel()


def _vertical_face(x, y0, y1, order):
    """Radii and line weights for one face perpendicular to x."""
    u, w = _interval(np.arcsinh(y0 / abs(x)), np.arcsinh(y1 / abs(x)), order)
    r = abs(x) * np.cosh(u)
    return r, w * r


def _axial(lo, hi, order, dipole, clearance):
    """Grade when the cube crosses or closely approaches the drive or a rim."""
    h, g = dipole.half_length_m, dipole.drive_width_m / 2
    cuts = [lo, hi]
    for seam in (-h, -g, g, h):
        if lo - clearance <= seam <= hi + clearance:
            distances = [0.0]
            d = 2 * clearance
            while d < hi - lo:
                distances.extend((-d, d))
                d *= 3
            cuts.extend(seam + s for s in distances if lo < seam + s < hi)
    cuts = np.unique(cuts)
    return np.hstack([_interval(a, b, order) for a, b in zip(cuts, cuts[1:])])


def slopes(antenna, center_m=CENTER_M, side_m=SIDE_M, order=12, **grid_options):
    """Return (S, Tx, Tz) in ohms, ohms per metre, ohms per metre."""
    x, y, z = center_m
    h = side_m / 2
    gap = abs(x) - h - antenna.dipole.radius_m
    if gap <= 0 or h <= 0:
        raise ValueError("cube must clear the cylinder in x and have positive side")
    r, wr = _polar(x - h, x + h, y - h, y + h, order)
    lower, wl = _vertical_face(x - h, y - h, y + h, 2 * order)
    upper, wu = _vertical_face(x + h, y - h, y + h, 2 * order)
    s, ws = _axial(z - h, z + h, order, antenna.dipole, gap)
    er, ez = antenna.grid(np.r_[r, lower, upper], np.r_[s, z - h, z + h], **grid_options)
    g = antenna.dipole.factor * (er * er + ez * ez)
    axial = g[:, :-2] @ ws
    result = (
        wr @ axial[: len(r)],
        np.r_[-wl, wu] @ axial[len(r) :],
        wr @ (g[: len(r), -1] - g[: len(r), -2]),
    )
    return tuple(map(complex, result))


@lru_cache(maxsize=2)
def _operator(kappa, rho, modes, cutoff):
    high = tube.high_integral(kappa, modes, cutoff, tube.PANEL_ORDER, rho=rho)
    return tube.operator(kappa, high, tube.BRANCH_ORDER, rho=rho)


def _spectral_rule(kappa, cutoff, order):
    """Resolve the branch point at kappa on two sides, then uniform panels."""
    t, w = _interval(0, 1, tube.BRANCH_ORDER)
    u, du = t**4, w * 4 * t**3
    q0, q1 = kappa * (1 - u), kappa + (8 - kappa) * u
    x, w = _interval(-4, 4, order)
    centers = np.arange(12, cutoff, 8)
    q = np.r_[q0[::-1], q1, (centers[:, None] + x).ravel()]
    weights = np.r_[kappa * du[::-1], (8 - kappa) * du, np.tile(w, len(centers))]
    return q, weights


def _ring(kappa, source, radial, q):
    """G and radial derivative outside a radius-source ring in Fourier space."""
    t = np.sqrt(abs(kappa**2 - q**2))
    split = q.searchsorted(kappa)
    wave, evan = t[:split], t[split:]
    u = radial[:, None] * wave
    v = radial[:, None] * evan
    a = -0.25j * special.j0(source * wave)
    # Only the difference enters the exponential at large evanescent wavenumber.
    b = special.i0e(source * evan) * np.exp(source * evan - v) / (2 * pi)
    green = np.column_stack((a * special.hankel2(0, u), b * special.k0e(v)))
    deriv = np.column_stack((-wave * a * special.hankel2(1, u), -evan * b * special.k1e(v)))
    return green, deriv


class Cylinder:
    """Electric field per complex feed ampere on a bare circular tube."""

    def __init__(self, modes=256, dipole=Dipole(), *, cutoff=16384, matrix_modes=None):
        self.dipole = dipole
        self.kappa = dipole.k * dipole.half_length_m
        self.rho = dipole.radius_m / dipole.half_length_m
        if not (0 < self.kappa < 8 and 0 < self.rho < 1):
            raise ValueError("outside the spectral reference regime")
        fraction = dipole.drive_width_m / (2 * dipole.half_length_m)
        if not 0 < fraction < 1:
            raise ValueError("drive must be inside the open cylinder")
        # Reuse the same quadrature for strict restrictions of the current basis.
        size = max(modes, matrix_modes or 0)
        matrix = _operator(self.kappa, self.rho, size, cutoff)[:modes, :modes]
        rhs = tube.excitation(modes, fraction=fraction)
        c = np.linalg.solve(matrix, rhs)
        self.impedance = complex(1 / (rhs @ c))
        self.c = c * self.impedance
        self._spectra = {}

    def _spectrum(self, cutoff, spectral_order):
        key = (cutoff, spectral_order)
        if key not in self._spectra:
            q, weights = _spectral_rule(self.kappa, cutoff, spectral_order)
            b = tube.orders(len(self.c)) * self.c
            transform = np.empty_like(q, dtype=complex)
            for start in range(0, len(q), 4096):
                sl = slice(start, start + 4096)
                basis = tube.odd_bessels(len(self.c), q[sl])
                transform[sl] = b.real @ basis + 1j * (b.imag @ basis)
            scale = -1j * tube.ETA / (self.kappa * self.dipole.half_length_m)
            # The pi in the forward current transform cancels the cosine inverse.
            self._spectra[key] = q, scale * transform * weights / q
        return self._spectra[key]

    def grid(self, radius_m, z_m, *, axial=False, tail=36.0, spectral_order=16):
        """Cylindrical (Er, Ez) on the product grid. axial collapses only the emitter."""
        kappa, half = self.kappa, self.dipole.half_length_m
        radial, height = np.asarray(radius_m) / half, np.asarray(z_m) / half
        distance = radial.min() - self.rho
        if distance <= 0:
            raise ValueError("field needs positive radial clearance")
        cutoff = 8 * int(np.ceil((kappa + tail / distance) / 8))
        q, weight = self._spectrum(cutoff, spectral_order)
        axial_map = (weight * (kappa**2 - q**2))[:, None] * np.cos(np.outer(q, height))
        radial_map = (-weight * q)[:, None] * np.sin(np.outer(q, height))
        er = np.empty((len(radial), len(height)), complex)
        ez = np.empty_like(er)
        block = max(1, 500_000 // len(q))
        for index in range(0, len(radial), block):
            rows = slice(index, index + block)
            green, deriv = _ring(kappa, 0.0 if axial else self.rho, radial[rows], q)
            ez[rows], er[rows] = green @ axial_map, deriv @ radial_map
        return er, ez

    def field(self, points_m):
        """Return shape (N,3) Cartesian E in V/m for 1 A at the port."""
        points = np.asarray(points_m, dtype=float)
        if points.ndim != 2 or points.shape[1] != 3:
            raise ValueError("expected field points with shape (N,3)")
        if len(points) == 0:
            return np.empty((0, 3), dtype=complex)
        x, y, z = points.T
        radius = np.hypot(x, y)
        r, i = np.unique(radius, return_inverse=True)
        height, j = np.unique(z, return_inverse=True)
        # Keep arbitrary point clouds from allocating a large tensor product.
        if len(r) * len(height) > max(32_768, 4 * len(points)):
            return np.vstack([self.field(block) for block in np.array_split(points, 2)])
        er, ez = self.grid(r, height)
        scale = er[i, j] / radius
        return np.column_stack((scale * x, scale * y, ez[i, j]))

    slopes = slopes
