"""Quasistatic diffusion in a solid pair or an isolated annulus."""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.special import comb, ive, kve


def annulus(u, bore):
    """Impedance divided by solid DC resistance, with bore = inner/outer radius."""
    z = np.sqrt(1j) * u
    b = bore * z
    # I0(z) K1(b) + K0(z) I1(b), and its radial derivative, divided
    # through by exp(Re z - b). Neither product grows exponentially.
    refl = np.exp(b - z + b.real - z.real) * ive(1, b) / kve(1, b)
    return (z / 2) * (ive(0, z) + refl * kve(0, z)) / (ive(1, z) - refl * kve(1, z))


@dataclass(frozen=True)
class Pair:
    multiplier: float
    dx: float
    flux: float
    electric: np.ndarray


@lru_cache(maxsize=32)
def _geometry(x, order):
    n = np.arange(1, order + 1)
    power = n[:, None] + n
    s = (2.0 * x) ** (-n)
    translation = comb(power - 1, n[:, None]) * s[:, None] * s
    return n, power, s, translation


def pair(u, x, sign, order=96):
    """Resistance over the isolated-wire value, x = D/(2a), sign = I2/I1 = +/-1.

    The result uses the axial voltage gradient. A separate surface integral
    and the axial electric field at the boundary support power checks.
    """
    if u <= 0 or x <= 1 or sign not in (-1, 1):
        raise ValueError("positive u, disjoint wires and unit common or differential drive needed")
    z = np.sqrt(1j) * u
    bessel = ive(np.arange(order + 2), z)
    n, power, s, translation = _geometry(x, order)
    # For each incident rho**n cos(n theta), the scattered coefficient
    # of rho**(-n) cos(n theta) is -I_{n+1}/I_{n-1} times its amplitude.
    reflection = bessel[2:] / bessel[:-2]
    system = np.eye(order) + sign * reflection[:, None] * translation
    scatter = np.linalg.solve(system, sign * reflection * s / n)
    derivative = sign * reflection * ((power * translation) @ scatter - s) / x
    dscatter = np.linalg.solve(system, derivative)
    voltage = bessel[0] / (z * bessel[1])
    isolated = -voltage.imag
    multiplier = 1 + sign * (s @ scatter.imag) / isolated
    dx = sign * (s @ (dscatter - n * scatter / x).imag) / isolated

    # Match the radial derivative too, forming U without cancellation.
    gamma = n + z * bessel[2:] / bessel[1:-1]
    incident = sign * (translation @ scatter - s / n)
    electric = incident * (2 * n) / (gamma + n)
    flux = 1 + gamma.imag @ abs(electric) ** 2 / (2 * isolated)
    return Pair(multiplier, dx, flux, np.r_[voltage, electric])


def volume_loss(u, boundary, nodes):
    """Integrate sigma |E|^2 radially, using cosine orthogonality in angle."""
    z = np.sqrt(1j) * u
    n = np.arange(len(boundary))
    points, weights = np.polynomial.legendre.leggauss(nodes)
    r = (points[:, None] + 1) / 2
    field = boundary * ive(n, z * r) / ive(n, z) * np.exp(z.real * (r - 1))
    w = np.full(len(n), 0.5)
    w[0] = 1
    energy = (weights / 2) @ (r * abs(field) ** 2) @ w
    return u**2 * energy / (-boundary[0].imag)


def differential_estimate(u, x, order=8):
    """Complex effective radius with first-order scattering corrections."""
    z = np.sqrt(1j) * u
    bessel = ive(np.arange(order + 2), z)
    scale = (bessel[0] / (z * bessel[1])).imag
    reflection = bessel[2:] / bessel[:-2]
    r = reflection[0]
    d = np.sqrt(x**2 - r)
    p = 1 / (x + d)
    n = np.arange(1, order + 1)
    correction = p ** (2 * n) * (reflection - r**n)
    value = np.log(x + d) - (correction / n).sum()
    dx = (1 + 2 * correction.sum()) / d
    return 1 + value.imag / scale, dx.imag / scale
