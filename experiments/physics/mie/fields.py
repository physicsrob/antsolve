"""Checks by unscaled interface matching, internal fields and far radiation.

Use moderate orders only. This direct SciPy calculation does not use the
scaled scattering coefficients or their derivatives from sphere.py.
"""

from dataclasses import dataclass
from math import pi

import numpy as np
from scipy.special import roots_legendre, spherical_jn, spherical_yn

from .sphere import _harmonics


def angles(order):
    """Product quadrature in cos(theta), phi and local real unit vectors."""
    u, w = roots_legendre(order)
    count = 2 * order + 1
    phi = np.tile(np.arange(count) * (2 * pi / count), len(u))
    u, w = np.repeat(u, count), np.repeat(w, count) * (2 * pi / count)
    s = np.sqrt(1 - u**2)
    r = np.column_stack((s * np.cos(phi), s * np.sin(phi), u))
    theta = np.column_stack((u * np.cos(phi), u * np.sin(phi), -s))
    return w, r, theta, np.cross(r, theta)


def _interface(n, x, m):
    """Solve two independent tangential E,H continuity systems for (R,T)."""
    j = spherical_jn(n, x)
    v = j + x * spherical_jn(n, x, True)
    h = j - 1j * spherical_yn(n, x)
    q = v - 1j * (spherical_yn(n, x) + x * spherical_yn(n, x, True))
    u = spherical_jn(n, m * x)
    w = u + m * x * spherical_jn(n, m * x, True)
    systems = np.array([[[h, -m * u], [q, -w / m]], [[h, -u], [q, -w]]])
    scale = abs(systems).max(axis=1)
    rhs = np.broadcast_to(np.array([-j, -v])[:, None], (2, 2, 1))
    rt = np.linalg.solve(systems / scale[:, None], rhs)[:, :, 0]
    return (rt / scale).T


@dataclass
class Budget:
    radiation: float
    absorption: float
    inward: float
    material: complex
    translation: np.ndarray


def observe(k, radius, epsilon_r, eta, moments, direct_far, radial_nodes=24):
    """Power and fixed-current sensitivity from fields in the loaded state.

    Each pair in moments contains projected TM and TE amplitudes for one
    multipole degree, summed over the prescribed currents. The direct_far
    callback gives Cartesian r*E with outgoing phase removed, in volts,
    referred to the sphere center. All currents use peak phasors.
    """
    x = k * radius
    m = np.sqrt(epsilon_r)
    weight, unit, theta, phi = angles(len(moments) + 3)
    direct = direct_far(unit)
    far = np.stack([(direct * vec).sum(axis=1) for vec in (theta, phi)])
    et, ep, er, ht, hp = np.zeros((5, len(weight)), complex)
    node, w = roots_legendre(radial_nodes)
    arg = m * x * np.r_[1, (1 + node) / 2]
    volume = radius**3 * w * (1 + node)**2 / 8
    energy, bilinear = 0., 0j
    f = x
    harmonics = _harmonics(unit, theta, len(moments))
    for n, (moment, (y, d, v)) in enumerate(zip(moments, harmonics), start=1):
        f *= x**2 / (4 * n**2 - 1)
        scale = -1j * eta * k**2 * np.sqrt((2 * n + 1) / f) / (4 * pi)
        reflection, transmission = _interface(n, x, m)
        reflected = scale * (reflection[:, None] * moment)
        transmitted = scale * (transmission[:, None] * moment)
        ll = np.sqrt(n * (n + 1))
        tangents = np.stack((d, v)) / ll
        transverse = np.stack((v, -d)) / ll
        far += (1j**(n + 1) / k) * (
            -1j * (tangents @ reflected[0]) + transverse @ reflected[1]
        )
        j = spherical_jn(n, arg)
        r = ll * j / arg
        t = j / arg + spherical_jn(n, arg, True)
        er += r[0] * (y @ transmitted[0])
        e = t[0] * (tangents @ transmitted[0]) + j[0] * (transverse @ transmitted[1])
        h = 1j * m / eta * (
            t[0] * (tangents @ transmitted[1]) + j[0] * (transverse @ transmitted[0])
        )
        et += e[0]
        ep += e[1]
        ht += h[0]
        hp += h[1]
        # Exact angular orthogonality. Radial quadrature integrates |E|² and E·E.
        for wave, coeff in ((r, transmitted[0]), (t, transmitted[0]), (j, transmitted[1])):
            field = wave[1:, None] * coeff
            volume_n = volume * (4 * pi / (2 * n + 1))
            energy += volume_n @ (abs(field)**2).sum(axis=1)
            bilinear += volume_n @ (field**2).sum(axis=1)
    area = radius**2 * weight
    stress = et**2 + ep**2 + epsilon_r * er**2
    return Budget(
        radiation=weight @ (abs(far)**2).sum(axis=0) / (2 * eta),
        absorption=-0.5 * k / eta * epsilon_r.imag * energy,
        inward=-0.5 * area @ (et * hp.conj() - ep * ht.conj()).real,
        material=-1j * k / eta * bilinear,
        translation=-1j * k / eta * (epsilon_r - 1) * ((area * stress) @ unit),
    )
