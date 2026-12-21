"""RF impedance of an isolated round conductor and bounded PE examples."""

from math import log, pi, sqrt

import numpy as np
from scipy import special
from scipy.integrate import solve_ivp

A = 0.315e-3
SIGMA = 58e6
MU0 = 4e-7 * pi
# Derive one core conductivity from 21% DC IACS with a 6%-of-radius
# copper cladding. This is a scenario, not a measured steel property.
CORE = SIGMA * (1 - (1 - 0.21) / 0.94**2)
MAGNETIC = 10 - 10j


def debye(f, static=2.3, loss=0.0002):
    """Single passive pole with specified tangent at 1 GHz."""
    jump = 2 * static * loss / (1 + loss)
    return static - jump + jump / (1 + 1j * f / 1e9)


def planar(f):
    return (1 + 1j) * sqrt(pi * f * MU0 / SIGMA)


def _gamma(f, sigma=SIGMA, mu=1.0):
    return np.sqrt(2j * pi * f * MU0 * mu * sigma)


def copper(f, radius=A, sigma=SIGMA, mu=1.0):
    """E_z/H_phi of a filled conductor with no axial variation."""
    k = _gamma(f, sigma, mu)
    return k / sigma * special.ive(0, k * radius) / special.ive(1, k * radius)


def clad(f, fraction=0.06, mu=MAGNETIC):
    """Surface impedance and a relative bound vs Cu for any passive core."""
    c = A * (1 - fraction)
    k = _gamma(f)
    z = copper(f, c, CORE, mu)

    def decaying(r):
        return k / SIGMA * special.kve(0, k * r) / special.kve(1, k * r)

    gc, ga = copper(f, c), copper(f)
    hc, ha = decaying(c), decaying(A)
    decay = (
        special.ive(1, k * c)
        / special.ive(1, k * A)
        * special.kve(1, k * A)
        / special.kve(1, k * c)
        * np.exp((k + k.real) * (c - A))
    )
    ratio = (z - gc) / (z + hc) * decay
    # Re z >= 0. Bound the reflected amplitude without assuming any
    # particular permeability or conductivity inside the Cu jacket.
    bound = (1 + abs(gc + hc) / hc.real) * abs(decay)
    if bound >= 1:
        raise ValueError("copper skin too thin for this bound")
    return (ga + ratio * ha) / (1 - ratio), abs(1 + ha / ga) * bound / (1 - bound)


def numerical(f, fraction, mu):
    """Independent radial integration of H_phi / E_z in each layer."""
    c = A * (1 - fraction)
    start = 0j
    for lo, hi, sigma, permeability in ((0.0, c, CORE, mu), (c, A, SIGMA, 1.0)):
        if hi == lo:
            continue

        def rhs(r, y):
            if r == 0.0:
                return np.array([sigma / 2], dtype=complex)
            return sigma - y / r - 2j * pi * f * MU0 * permeability * y**2

        # Bound the explicit trial step by the radial diffusion scale,
        # particularly on entry into a different conducting material.
        step = min(hi - lo, 1 / abs(_gamma(f, sigma, permeability)))
        result = solve_ivp(
            rhs,
            (lo, hi),
            [start],
            method="DOP853",
            rtol=1e-11,
            atol=1e-14,
            first_step=step / 8,
            max_step=step,
        )
        if not result.success:
            raise ArithmeticError(result.message)
        start = result.y[0, -1]
    return 1 / start


def cable(f, db_per_100ft):
    """Equivalent series loss per metre if all attenuation is assigned to metal."""
    alpha = db_per_100ft * log(10) / (20 * 30.48)
    return 2 * 75 * alpha / (copper(f).real / (2 * pi * A))
