"""Check the analytic thin-wire reduction using the full cylindrical distance."""

import numpy as np
from scipy.special import ellipkm1, roots_legendre
from scipy.optimize import brentq

from .estimate import A, C, ETA, LENGTH, NORMALIZING, loading, terms, zero


def cylindrical(order):
    t, w = roots_legendre(order)
    u = ((1 + t) / 2) ** 4
    weights = 2 * w * ((1 + t) / 2) ** 3
    a = A / LENGTH
    q = u * u + 4 * a * a
    static = 2 / np.pi * ellipkm1(u * u / q) / np.sqrt(q)
    radius = np.sqrt(u[:, None] ** 2 + 4 * a * a * np.sin(np.pi * (1 + t) / 4) ** 2)
    current = 0.5 * ((1 - u) * np.cos(np.pi * u) + np.sin(np.pi * u) / np.pi)
    charge = 0.5 * np.pi**2 * ((1 - u) * np.cos(np.pi * u) - np.sin(np.pi * u) / np.pi)

    def impedance(x, tau):
        k = 2 * np.pi * x
        green = static + np.expm1(-1j * k * radius) / radius @ (w / 2)
        reaction = weights @ ((k * current - charge / k) * green)
        return 1j * ETA / (2 * np.pi * NORMALIZING**2) * (reaction + np.pi**2 / (2 * k) * tau)

    return impedance


def main():
    coarse, fine = map(cylindrical, (64, 128))
    for tau in (0.0, loading()):
        x = brentq(lambda u: fine(u, tau).imag, 0.36, 0.5)
        linear = zero(tau)
        diff = abs(x - linear) * C / LENGTH
        miss = max(abs(fine(u, tau) - coarse(u, tau)) for u in (x, 0.4, 0.5))
        r = fine(x, tau).real
        if not (miss < 2e-6 and diff < 4e5 and abs(r - terms(linear, tau)[0]) < 0.1):
            raise ValueError((miss, diff, r))
        print(
            f"tau={tau:.5f}, finite {x * C / LENGTH / 1e6:.4f} MHz, R={r:.4f} Ω, "
            f"change {diff / 1e3:.1f} kHz, quadrature step {miss:.3g} Ω"
        )


if __name__ == "__main__":
    main()
