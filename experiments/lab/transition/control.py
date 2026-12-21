"""Independent cylindrical kernels for uniform media and air calibration."""

import numpy as np
from scipy import special


def air(knots, order=48):
    """Bare energy of every triangular current, using the ring potential.

    Average the ring potential over each pair of uniformly charged
    intervals. Their relative axial coordinate has a trapezoidal density.
    Integrating after a sixth-power change resolves the singularity when
    the intervals coincide or touch.
    """
    t, w = special.roots_legendre(order)
    u = (1 + t) / 2
    s = u**6
    weight = 3 * u**5 * w

    def kernel(d):
        r2 = 4 + d**2
        return special.ellipkm1(d**2 / r2) / (np.pi * np.sqrt(r2))

    knots = np.asarray(knots)
    widths = np.diff(knots)
    pairs = np.zeros((len(widths),) * 2)
    np.fill_diagonal(pairs, kernel(widths[:, None] * s) @ (2 * (1 - s) * weight))
    i, j = np.triu_indices(len(widths), 1)
    a = np.minimum(widths[i], widths[j])[:, None]
    b = np.maximum(widths[i], widths[j])[:, None]
    d = (knots[j] - knots[i + 1])[:, None]
    left = kernel(d + a * s) * s
    middle = kernel(d + a + (b - a) * s)
    right = kernel(d + b + a * s) * (1 - s)
    pairs[i, j] = pairs[j, i] = ((a * (left + right) + (b - a) * middle) / b) @ weight
    return np.diff(np.diff(pairs, axis=0), axis=1)


def _spectrum(mode, x, d, eps):
    """Sheet potential by matching modified Bessel functions across r=d."""

    def derivatives(u):
        i = special.ive(mode, u)
        k = special.kve(mode, u)
        return (
            i,
            k,
            special.ive(mode + 1, u) / i + mode / u,
            special.kve(abs(mode - 1), u) / k + mode / u,
        )

    y = d * x
    ix, kx, alpha, beta = derivatives(x)
    iy, ky, a, b = derivatives(y)
    ratio = (eps - 1) * b / (eps * a + b) * (ix / iy) * (ky / kx) * np.exp(2 * (x - y))
    coated = (1 + ratio) / (x * ((1 + (1 - eps) * ratio) * alpha + eps * beta))
    return ix * kx, coated


def uniform(h, mode, d, eps, cutoff=4096):
    """Bare and coated energies of one triangular current, angular order m."""
    t, weight = special.roots_legendre(16)
    low, w = special.roots_legendre(64)
    u = (1 + low) / 2
    q = np.r_[8 * u**3, (np.arange(12, cutoff, 8)[:, None] + 4 * t).ravel()]
    quadrature = np.r_[12 * w * u**2, np.tile(4 * weight, cutoff // 8 - 1)]
    charge = 4 * np.sin(q / 2) ** 2 * np.sinc(q / (2 * np.pi)) ** 2
    return np.asarray(_spectrum(mode, q / h, d, eps)) @ (quadrature * charge / (np.pi * h))
