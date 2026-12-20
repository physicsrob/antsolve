"""Checks from Mie theory and free-space dipole radiation in SI units."""

import numpy as np
from scipy.special import spherical_jn, spherical_yn

from .body import ETA


def mie(x, eps, nmax=20):
    """Q_scat, Q_ext and complex forward/back x-polarized amplitude per radius."""
    n = np.arange(1, nmax + 1)
    m = np.sqrt(complex(eps))

    def riccati(z, f):
        return z * f(n, z), f(n, z) + z * f(n, z, derivative=True)

    p, dp = riccati(x, spherical_jn)
    chi, dchi = riccati(x, spherical_yn)
    h, dh = p - 1j * chi, dp - 1j * dchi
    u, du = riccati(x * m, spherical_jn)
    a = (m * u * dp - p * du) / (m * u * dh - h * du)
    b = (u * dp - m * p * du) / (u * dh - m * h * du)
    w = 2 * n + 1
    sca = 2 / x**2 * (w @ (np.abs(a) ** 2 + np.abs(b) ** 2))
    ext = 2 / x**2 * (w @ (a + b)).real
    forward = -0.5j / x * (w @ (a + b))
    back = -0.5j / x * (w @ ((-1) ** (n + 1) * (a - b)))
    return sca, ext, forward, back


def point_source(k, xyz, position, direction):
    """Unit electric current moment. Return E and H, radial distance > 0."""
    d = xyz - position
    r = np.linalg.norm(d, axis=1, keepdims=True)
    khat = d / r
    x = k * r
    dprod = np.sum(khat * direction, axis=1, keepdims=True)
    phase = np.exp(-1j * x) / (4 * np.pi * r)
    trans = direction - dprod * khat
    radial = 3 * dprod * khat - direction
    e = -1j * k * ETA * phase * (trans + radial * (1 + 1j * x) / x**2)
    h = -phase * np.cross(khat, direction) * (1 + 1j * x) / r
    return e, h


def plane(k, xyz):
    """+z plane wave, 1 V/m, x polarization."""
    p = np.exp(-1j * k * xyz[:, 2, None])
    return p * [1, 0, 0], p * [0, 1 / ETA, 0]


def sphere_rule(n):
    mu, w = np.polynomial.legendre.leggauss(n)
    az = np.arange(2 * n) * np.pi / n
    r = np.sqrt(1 - mu * mu)
    d = np.stack(
        np.broadcast_arrays(r[:, None] * np.cos(az), r[:, None] * np.sin(az), mu[:, None]), axis=-1
    )
    return d.reshape(-1, 3), w.repeat(2 * n) * np.pi / n


def source_slope(k, xyz, position, direction):
    """Partial derivative of point_source in z of the source, receiver fixed."""
    d = xyz - position
    r = np.linalg.norm(d, axis=1, keepdims=True)
    u = d / r
    dr = -u[:, 2, None]
    du = (-np.array([0, 0, 1]) - u * dr) / r
    x = k * r
    t = np.sum(u * direction, axis=1, keepdims=True)
    dt = np.sum(du * direction, axis=1, keepdims=True)
    g = np.exp(-1j * x) / (4 * np.pi * r)
    a = -(1 + 1j * x) / r
    p = (1 + 1j * x) / x**2
    dp = -(2 + 1j * x) * (k * dr) / x**3
    e, h = point_source(k, xyz, position, direction)
    de = (3 * p - 1) * (dt * u + t * du) + dp * (3 * t * u - direction)
    dh = (dr / r**2) * np.cross(u, direction) + a * np.cross(du, direction)
    return e * a * dr - 1j * k * ETA * g * de, h * a * dr + g * dh


# Independent dipole-sphere Mie calculation in experiments/physics/mie.
# k=10 rad/m, radius 0.1 m, source at z=0.2 m, peak 1 A m.
# Rows [Z=-E_s, dZ/dd, dZ/deps], columns [radial, tangential].
DIPOLE = {
    1: np.array([[0j, 0j], [0j, 0j], [329.29292510 + 140.29802702j, -137.84412512 + 92.43880768j]]),
    2: np.array(
        [
            [263.872509676330 + 64.402445649529j, -96.842421708765 + 93.254284145004j],
            [-6556.153177657512 - 6863.535334850005j, 1706.495379117642 - 541.467490049497j],
            [207.656443384877 + 11.882216401969j, -60.970387034648 + 90.060487936416j],
        ]
    ),
    4 - 0.2j: np.array(
        [
            [531.113008866490 - 3.994219920498j, -109.425146637500 + 231.110393158558j],
            [-15330.261886746004 - 10613.864935426969j, 2836.890870630883 - 2548.609089872293j],
            [85.755212656102 - 36.415285698159j, 26.185906885926 + 41.697415089843j],
        ]
    ),
}
