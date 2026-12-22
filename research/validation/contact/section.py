"""Electrostatic charge operator for one straight coated tube above a half-space.

x is the product of axial wavenumber and metal radius. Dimensions in this
file use that radius as unit. Potentials use 2 pi epsilon_0 times voltage
per line charge. A passive dielectric has nonpositive imaginary part.
"""

from dataclasses import dataclass

import numpy as np
from scipy import special


@dataclass(frozen=True)
class Section:
    ratio: float
    height: float
    jacket: complex
    soil: complex

    def __post_init__(self):
        if not np.isfinite([self.ratio, self.height, self.jacket, self.soil]).all():
            raise ValueError("need finite geometry and media")
        if not 1 < self.ratio <= self.height:
            raise ValueError("need a jacket outside the metal, entirely in air or tangent")
        if any(e.real < 1 or e.imag > 0 for e in (self.jacket, self.soil)):
            raise ValueError("need passive dielectric media with real part >= 1")

    @property
    def gamma(self):
        return (self.soil - 1) / (self.soil + 1)


@dataclass(frozen=True)
class Modes:
    charge_potential: np.ndarray
    outgoing: np.ndarray
    jacket_energy: np.ndarray
    residual: float


def _bessel(x, count, *, k_only=False):
    """Log scaled K_n and log derivatives of I_n, K_n, even for n >> x."""
    x = x[:, None]
    n = np.arange(count)
    ratio = x[:, 0] * special.k1e(x[:, 0]) / special.k0e(x[:, 0])
    down = np.empty((len(x), count))
    down[:, 0] = ratio
    for j in range(1, count):
        down[:, j] = x[:, 0] ** 2 / (2 * (j - 1) + down[:, j - 1])
    log_k = np.log(x / down).cumsum(axis=1)
    log_k += np.log(special.k0e(x)) - log_k[:, :1]
    if k_only:
        return log_k
    # Backward recurrence for x I_(n+1) / I_n.
    top = count + int(np.ceil(12 * np.sqrt(1 + x.max())))
    up = np.empty_like(down)
    r = 0
    for j in range(top, 0, -1):
        r = x[:, 0] ** 2 / (2 * j + r)
        if j <= count:
            up[:, j - 1] = r
    return log_k, n + up, -n - down


def solve(section, x, order=32):
    """Match potential and radial displacement, letting metal charge vary in angle."""
    x = np.atleast_1d(np.asarray(x, float))
    if x.ndim != 1 or not np.isfinite(x).all() or min(x) <= 0 or max(x) > 100:
        raise ValueError("use positive axial wavenumbers up to 100 metal inverse radii")
    y = section.ratio * x
    z = 2 * section.height * x
    e = section.jacket
    n = np.arange(order + 1)
    ka, ia_d, ka_d = _bessel(x, len(n))
    kb, ib_d, kb_d = _bessel(y, len(n))
    # The Wronskian gives log(I_n exp(-x)) without underflow.
    ia = -ka - np.log(ia_d - ka_d)
    ib = -kb - np.log(ib_d - kb_d)
    f = np.exp(ia - ib + (x - y)[:, None])
    g = np.exp(kb - ka + (x - y)[:, None])

    # Jacket field u K(r)/K(a) + v I(r)/I(b). At the metal u = u0 + u1*v.
    # Higher harmonics of potential vanish. The mean has unit charge jump
    # and allows field inside the tube.
    u0 = np.zeros_like(f, complex)
    u0[:, 0] = 1 / (ia_d[:, 0] - e * ka_d[:, 0])
    u1 = -f.astype(complex)
    u1[:, 0] *= (1 - e) * ia_d[:, 0] * u0[:, 0]
    admittance = e * (ib_d + g * kb_d * u1) / (1 + g * u1)
    reflection = (ib_d - admittance) / (admittance - kb_d)
    source = g * u0 * (admittance - e * kb_d) / (admittance - kb_d)

    # Each angle points towards the opposite cylinder. Translate from the
    # mirrored harmonics to incident fields at b via the addition theorem.
    kd = _bessel(z, 2 * order + 1, k_only=True)
    indices = n[:, None] + n
    log_t = np.logaddexp(kd[:, indices], kd[:, abs(n[:, None] - n)])
    log_t += ib[:, :, None] - kb[:, None, :] + (2 * y - z)[:, None, None]
    mirror = -section.gamma * np.exp(log_t)
    mirror[:, 0, :] /= 2
    system = np.eye(len(n)) - reflection[:, :, None] * mirror
    c = np.linalg.solve(system, source[..., None])[..., 0]
    incoming = np.einsum("ijk,ik->ij", mirror, c)
    error = np.max(abs(c - reflection * incoming - source)) / np.max(abs(source))

    v = (c + incoming - g * u0) / (1 + g * u1)
    u = u0 + u1 * v
    potential = u + f * v
    # Average the annular field energy by Green's identity at the two radii.
    inner = potential.conj() * (ka_d * u + ia_d * f * v)
    outer = (g * u + v).conj() * (kb_d * g * u + ib_d * v)
    energy = (outer - inner).real @ np.where(n == 0, 1.0, 0.5)
    if not np.isfinite(error) or error > 1e-10 or not np.isfinite(potential).all():
        raise ArithmeticError("unresolved angular equations")
    return Modes(potential[:, 0], c, energy, error)


def soil_energy(section, x, modes, order=18):
    """Integrate the squared transmitted field independently on a vertical half-plane."""
    x = np.atleast_1d(np.asarray(x, float))
    y = x * section.ratio
    n = np.arange(modes.outgoing.shape[1])
    kb = _bessel(y, len(n))[0]
    # Transverse Fourier variable is p sinh(t), downward decay p cosh(t).
    # Bound the largest spectral lobe using the highest retained harmonic.
    limit = np.arccosh(1 + (70 + 3 * n[-1]) / (x * section.height))
    t, w = special.roots_legendre(order)
    out = []
    for j, stop in enumerate(limit):
        edges = np.linspace(0, stop, int(np.ceil(2 * stop)) + 1)
        step = edges[1] / 2
        nodes = (edges[:-1, None] + (1 + t) * step).ravel()
        log_cosh = np.logaddexp(nodes[:, None] * n, -nodes[:, None] * n) - np.log(2)
        log_cosh += y[j] - x[j] * section.height * np.cosh(nodes[:, None]) - kb[j]
        amplitude = np.exp(log_cosh) @ modes.outgoing[j]
        out.append(step * (np.abs(amplitude.reshape(-1, order)) ** 2 @ w).sum())
    return 0.5 * abs(1 - section.gamma) ** 2 * np.array(out)


def _difference(section, x, order):
    """Replace the static bare self ring and axial charge image only once."""
    potential = solve(section, x, order).charge_potential
    free = special.i0e(x) * special.k0e(x)
    image = section.gamma * special.k0(2 * section.height * x)
    return potential - free + image


def correction(section, edges, radius, *, order=32, rule=10):
    """Piecewise constant charge correction, including the two axial integrals.

    Exact transforms of polynomial interpolants handle oscillations over
    the entire wire without sampling all the wire-length Bessel cycles.
    """
    # Above x=64 the mirror cannot see the core at the ratios studied.
    # Continue the material tail with the infinite homogeneous annulus.
    from experiments.physics.jacket.annulus import bare, sheet

    edges = np.asarray(edges)
    if radius <= 0 or min(np.diff(edges)) <= 0:
        raise ValueError("need increasing cell edges and a positive core radius")
    delta = _difference(section, np.array([1e-8]), order)[0]
    t, w = special.roots_legendre(rule)
    cuts = 2.0 ** np.arange(-20, 15)
    depth = np.diff(cuts) / 2
    center = cuts[:-1] + depth
    x = (center[:, None] + t * depth[:, None]).ravel()
    stop = x.searchsorted(64)
    low = _difference(section, x[:stop], order)
    high = sheet(x[stop:], section.ratio, section.jacket) - bare(x[stop:])
    regular = (np.r_[low, high] - delta / (1 + x**2)) / x**2
    n = np.arange(rule)
    v = np.polynomial.legendre.legvander(t, rule - 1)
    coeff = (regular.reshape(-1, rule) * w) @ v
    coeff *= 2 * n + 1
    coeff *= depth[:, None]
    # Edge positions come from subdividing common panels. Share equal distances.
    distances = abs(edges[:, None] - edges) / radius
    s, ids = np.unique(distances.round(10), return_inverse=True)
    value = np.empty(len(s), complex)
    for start in range(0, len(s), 1024):
        rows = slice(start, start + 1024)
        k = s[rows, None]
        waves = np.exp(1j * k * center)
        moments = special.spherical_jn(n, (k * depth)[..., None])
        phase = (waves[..., None] * (1j**n)).real
        value[rows] = np.einsum("ijk,ijk,jk->i", phase, moments, coeff)
    value -= (np.pi / 2) * delta * np.exp(-s)
    diff = np.diff(np.diff(value[ids].reshape(distances.shape), axis=0), axis=1)
    return 2 * delta * np.diag(np.diff(edges)) + 2 * radius / np.pi * diff
