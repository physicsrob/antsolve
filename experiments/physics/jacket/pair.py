"""Independent two-cylinder electrostatics by angular multipole matching."""

import numpy as np
from scipy import special

from .annulus import local


def potential(spacing, d, eps, order):
    """Differential half voltage with line charges +/-2*pi*epsilon0, spacing D/b."""
    if spacing <= 2:
        raise ValueError("separate jackets require D>2b")
    n = np.arange(1, order + 1)
    x = 1 / spacing
    # Dirichlet boundary at the metal, potential and displacement matching
    # at the jacket. beta maps regular incident harmonics to outgoing ones.
    t = np.tanh(n * np.log(d))
    beta = (t - eps) / (t + eps)
    translate = special.binom(n + n[:, None] - 1, n[:, None]) * x ** (n + n[:, None])
    system = np.eye(order) + beta[:, None] * translate
    c = np.linalg.solve(system, -beta * x**n / n)
    return np.log(spacing) + np.log(d) / eps - c @ x**n


def quasitem(spacing, d, eps, order=64):
    """Compare differential impedance and velocity, same magnetostatic L'."""
    air = np.arccosh(spacing * d / 2)
    jacket = potential(spacing, d, eps, order)
    self_only = air + local(d, eps)
    eta = 376.73
    return dict(
        b_over_a=d,
        eps=eps,
        spacing_over_b=spacing,
        v_over_c=np.sqrt(jacket / air),
        z_ohm=eta / np.pi * np.sqrt(jacket * air),
        self_only_v_over_c=np.sqrt(self_only / air),
        self_only_z_ohm=eta / np.pi * np.sqrt(self_only * air),
        self_error_pct=(np.sqrt(self_only / jacket) - 1) * 100,
    )
