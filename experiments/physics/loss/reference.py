"""Scaled and arbitrary-precision controls for isolated solid conductors."""

from math import sqrt

import mpmath as mp
import numpy as np
import torch
from scipy.special import ive

from .solid import RADIUS, SIGMA, ZINT_SCALE, frequency


def solid_ratio(u):
    """Impedance over solid DC resistance. The exponential scales cancel."""
    z = np.sqrt(1j) * u
    return z * ive(0, z) / (2 * ive(1, z))


def scaled(u):
    """Impedance per metre at fixed ZINT conventions."""
    return 2 * sqrt(60 / ZINT_SCALE) * solid_ratio(u) / (SIGMA * RADIUS**2)


def precise(u):
    """Independent slopes from neighboring Bessel orders, avoiding cancellation."""
    with mp.workdps(60):
        z = mp.sqrt(1j) * float(u)
        b0, b1, b2 = (mp.besseli(n, z) for n in range(3))
        scale = mp.sqrt(60 / mp.mpf(ZINT_SCALE)) / (SIGMA * RADIUS**2)
        value = scale * z * b0 / b1
        dz = scale * (b0 / b1 + z * (1 - b0 * (b0 + b2) / (2 * b1**2)))
        df = z * dz / 2
        return np.array([value, df, 2 * (df - value), df - value], dtype=complex)


def measure(law, u):
    """Z, then the derivatives with respect to log frequency, radius, conductivity."""
    f = torch.tensor(frequency(u), dtype=torch.float64, requires_grad=True)
    a = torch.full_like(f, RADIUS, requires_grad=True)
    sigma = torch.full_like(f, SIGMA, requires_grad=True)
    value = law(f, a, sigma)
    inputs = f, a, sigma
    real = torch.autograd.grad(value.real.sum(), inputs, retain_graph=True)
    imag = torch.autograd.grad(value.imag.sum(), inputs)
    result = [value.detach().numpy()]
    for x, r, i in zip(inputs, real, imag, strict=True):
        result.append(x.detach().numpy() * (r + 1j * i).numpy())
    return np.array(result)


def radial(u, bore):
    """Integrate the diffusion equation for r E'/(z^2 E) from a field-free bore."""
    from scipy.integrate import solve_ivp

    def rhs(r, k):
        return r - 1j * u**2 * k**2 / r

    solution = solve_ivp(rhs, (bore, 1.0), [0j], method="DOP853", rtol=1e-12, atol=1e-15)
    if not solution.success:
        raise ArithmeticError(solution.message)
    return 1 / (2 * solution.y[0, -1])
