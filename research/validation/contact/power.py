"""Independent power integrals for the four-wire tangent case.

Use the solved currents. Subtract the static charge spectrum before
integrating the evanescent transmission, and restore it with the actual
transverse electric field energy on the soil side.
"""

from dataclasses import dataclass

import numpy as np
from scipy import interpolate, special

from experiments.physics.earth.wire import rays

from .axial import ETA, K
from .controls import _transform
from .section import soil_energy, solve


@dataclass(frozen=True)
class Power:
    accepted: float
    sky: float
    propagating: float
    static: float
    remainder: float

    @property
    def balance(self):
        return (self.sky + self.propagating + self.static + self.remainder) / self.accepted - 1


def _radial(solution, fine):
    """Soil field energy of one straight radial projected by direct Fourier sampling."""
    path = solution.radial
    f = solution.fixture
    x = np.geomspace(1e-14, 18, 360 if fine else 240)
    modes = solve(f.section, x, 64 if fine else 48)
    density = -f.section.soil.imag * soil_energy(f.section, x, modes)
    spectrum = interpolate.make_interp_spline(np.log(x), density, k=5)

    # Axial spectrum in u=p*length. Use Gaussian panels near zero
    # and blend into a regular grid above all the low-frequency features.
    t, w = special.roots_legendre(16)
    y = (1 + t) / 2
    low = np.r_[8 * y**4, (np.arange(12, 81, 8)[:, None] + 4 * t).ravel()]
    weight = np.r_[16 * w * y**3, np.tile(4 * w, 9)]
    step = 1 if fine else 2
    end = (16 if fine else 12) * f.radial_m / f.core_m
    high = np.arange(40 + step / 2, end, step)

    def rise(u):
        return special.betainc(10, 10, np.clip((u - 40) / 40, 0, 1))

    p = np.r_[low, high] / f.radial_m
    measure = np.r_[weight * (1 - rise(low)), step * rise(high)] / f.radial_m
    jump = -np.diff(np.r_[0, path.slope @ solution.current_r, 0])
    # Real and imaginary current samples have separate even powers.
    total = 0.0
    for j in range(0, len(p), 4096):
        idx = slice(j, j + 4096)
        phase = p[idx, None] * path.edges
        power = abs((np.cos(phase) - 1) @ jump) ** 2 + abs(np.sin(phase) @ jump) ** 2
        energy = spectrum(np.log(p[idx] * f.core_m))
        total += measure[idx] @ (energy * power / p[idx] ** 2)
    return 2 / np.pi * total


def _static(solution, fine):
    """Complement the four independent radial self terms by all other image charges."""
    f = solution.fixture
    h = 2 * f.height
    z = solution.vertical.edges
    r = solution.radial.edges[1:]
    dq = solution.vertical.slope @ solution.current_v
    dr = (solution.radial.slope @ solution.current_r)[1:]

    def charge(x, y, primitive):
        return x.conj() @ np.diff(np.diff(primitive, axis=0), axis=1) @ y

    def axial(s, d):
        return s * np.arcsinh(s / d) - np.hypot(s, d)

    def right_angle(a, b, d):
        t = a * np.arcsinh(b / np.hypot(a, d))
        t += b * np.arcsinh(a / np.hypot(b, d))
        return t - d * np.arctan2(a * b, d * np.sqrt(a**2 + b**2 + d**2))

    # Direct angle average, independent of the logarithmic subtraction.
    distance = z[:, None] + z + h
    angles = 128 if fine else 80
    vv = (
        sum(
            axial(distance, 2 * f.tube_m * np.sin(theta))
            for theta in (np.arange(angles) + 0.5) * np.pi / (2 * angles)
        )
        / angles
    )
    vr = (
        sum(
            right_angle(z[:, None] + h, r - f.tube_m * np.cos(t), f.tube_m * np.sin(t))
            for t in (np.arange(angles) + 0.5) * np.pi / angles
        )
        / angles
    )
    near = right_angle(r[:, None], r, h)
    opposite = axial(r[:, None] + r, h)
    total = charge(dq, dq, vv) + 8 * charge(dq, dr, vr)
    total += 4 * charge(dr, dr, 2 * near + opposite)
    static = 4 * _radial(solution, fine) - f.section.gamma.imag * total.real
    return ETA / (8 * np.pi * K) * static


def _remainder(solution, cutoff, order):
    """Transmitted TE/TM Poynting flux with the leading electrostatic field removed."""
    f = solution.fixture
    soil = f.section.soil
    mu, u, w, _, _ = rays(order, soil, cutoff, step=3)
    use = mu.imag < 0
    mu, u, w = mu[use], u[use], w[use].imag
    x = -mu.imag
    v = np.sqrt(soil - u**2)
    te = (v.real / x) * abs(2 * mu / (v + mu)) ** 2
    tm = x * (soil / v).real * abs(2 * v / (soil * mu + v)) ** 2
    vertical = _transform(solution.vertical, solution.current_v, -K * mu)
    path = solution.radial
    jump = -np.diff(np.r_[0, path.slope @ solution.current_r, 0])
    weighted = jump * path.edges

    def pair(q):
        # Opposite radial currents have a sine transform. Evaluate
        # from slope jumps and sum their projections on the given ray.
        sinc = np.sinc(q[..., None] * (path.edges / np.pi))
        return 2j * ((sinc - 1) @ weighted) / q

    powers = []
    for j in range(0, len(x), 32):
        sl = slice(j, j + 32)
        num = order + int(np.ceil(K * u[sl].max() * f.radial_m / 3))
        phi = (np.arange(num) + 0.5) * np.pi / (4 * num)
        c, s = np.cos(phi), np.sin(phi)
        v0 = vertical[sl, None]
        q, a = u[sl, None], x[sl, None]
        xx, yy = pair(K * q * c), pair(K * q * s)
        transverse = -s * xx + c * yy
        longitudinal = 1j * a * (c * xx + s * yy) - q * v0
        static = a * (1j * (c * pair(K * a * c) + s * pair(K * a * s)) - v0)
        density = te[sl, None] * abs(transverse) ** 2 + tm[sl, None] * abs(longitudinal) ** 2
        density += 2 * f.section.gamma.imag * abs(static) ** 2
        powers.append(density.mean(axis=1))
    return ETA * K**2 / (16 * np.pi) * (w * np.exp(-2 * K * x * f.height)) @ np.concatenate(powers)


def evaluate(solution, *, cutoff=128, fine=False):
    f = solution.fixture
    if solution.count != 4 or f.jacket.imag != 0 or f.copper or f.lift_m != 0 or solution.isolated:
        raise ValueError("power check requires four tangent wires with lossless insulation and PEC")
    return Power(
        solution.accepted,
        *solution.propagating(),
        _static(solution, fine),
        _remainder(solution, cutoff, 15 if fine else 11),
    )
