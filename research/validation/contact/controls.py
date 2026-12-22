"""Independent radiation and near-field flux integrals for model checks."""

import numpy as np

from experiments.physics.earth.wire import rays

from .axial import ETA, K


def triangle(length, height, soil, order=16):
    """Air-side reflected axial reaction of a unit triangular horizontal current."""
    # Full spectral line dyad without either image subtraction. The
    # transform on a triangle is the square of a pulse transform.
    span = K * length
    xmax = 19 / (K * height)
    mu, u, w, rs, rp = rays(order, soil, xmax, step=5 / span)
    n = int(np.ceil(order + span * xmax / 2))
    c = np.cos(np.pi / 2 * (np.arange(n) + 0.5) / n)
    shape = length / 2 * np.sinc(span * u[:, None] * c / (4 * np.pi)) ** 2
    te = shape**2 @ (1 - c**2) / n
    tm = shape**2 @ c**2 / n
    dyad = rs * te - mu**2 * rp * tm
    return ETA * K**2 / (4 * np.pi) * (w * np.exp(-2j * K * mu * height)) @ dyad


def _transform(path, current, wavenumber):
    """Exact transform of linear elements, with real or evanescent axial phase."""
    k = np.asarray(wavenumber)[..., None]
    step = np.diff(path.edges)
    v = 1j * k * step
    # Left and right endpoint basis functions. Series also covers k=0.
    small = abs(v) < 1e-4
    safe = np.where(small, 1, v)
    rel = np.expm1(safe) / safe
    left = np.where(small, 0.5 + v / 6 + v**2 / 24, (rel - 1) / safe)
    right = np.where(small, 0.5 + v / 3 + v**2 / 8, (np.exp(safe) - rel) / safe)
    basis = np.exp(1j * k * path.edges[:-1]) * step
    return np.sum(basis * (left * current[:-1] + right * current[1:]), axis=-1)


def evanescent(solution, order=14):
    """Independent power entering soil from evanescent waves of four elevated lines."""
    if solution.count != 4 or solution.fixture.height < 1:
        raise ValueError("this quadrature is intended for the 48 inch case")
    soil = solution.fixture.section.soil
    height = solution.fixture.height
    # Restrict to one octant. Four equal radials give opposite-phase pairs.
    cutoff = 19 / (K * height)
    mu, u, w, _, _ = rays(order, soil, cutoff, step=3)
    x = -mu.imag
    use = x > 0
    mu, u, w, x = mu[use], u[use], w[use].imag, x[use]
    v = np.sqrt(soil - u**2)
    te = (v.real / x) * abs(2 * mu / (v + mu)) ** 2
    tm = x * (soil / v).real * abs(2 * v / (soil * mu + v)) ** 2
    vertical = _transform(solution.vertical, solution.current_v, -K * mu)
    powers = []
    for j in range(0, len(x), 32):
        sl = slice(j, j + 32)
        num = order + int(np.ceil(K * u[sl].max() * solution.fixture.radial_m / 3))
        phi = (np.arange(num) + 0.5) * np.pi / (4 * num)
        c, s = np.cos(phi), np.sin(phi)

        def horizontal(direction):
            q = K * u[sl, None] * direction
            return _transform(solution.radial, solution.current_r, q) - _transform(
                solution.radial, solution.current_r, -q
            )

        xx, yy = horizontal(c), horizontal(s)
        transverse = -s * xx + c * yy
        longitudinal = -mu[sl, None] * (c * xx + s * yy) - (u[sl] * vertical[sl])[:, None]
        density = te[sl, None] * abs(transverse) ** 2 + tm[sl, None] * abs(longitudinal) ** 2
        powers.append(density.mean(axis=1))
    return ETA * K**2 / (16 * np.pi) * (w * np.exp(-2 * K * x * height)) @ np.concatenate(powers)


def layers(section, x, order=60):
    """Independent electrostatic check with unknown equivalent charge on two circles.

    Evaluate the reflected sources directly at surface points. This check
    uses unscaled Bessel functions and is only intended for moderate x.
    """
    from scipy import special

    a = 1.0
    b, h, e = section.ratio, section.height, section.jacket
    n = np.arange(order + 1)
    m = 3 * len(n)
    theta = ((np.arange(m) + 0.5) * np.pi / m)[:, None]
    project = np.cos(n[:, None] * theta.T) * (2 / m)
    project[0] *= 0.5

    def block(receiver, source):
        # Direct single-layer mean potential and radial derivatives, including
        # the two one-sided limits at the layer that carries the charge.
        lo = x * min(receiver, source)
        hi = x * max(receiver, source)
        potential = special.iv(n, lo) * special.kv(n, hi)
        inside = lo * special.ivp(n, lo) * special.kv(n, hi)
        outside = hi * special.iv(n, lo) * special.kvp(n, hi)
        if receiver < source:
            outside = inside
        elif receiver > source:
            inside = outside

        # Mirror potential at points on the test circle and its actual
        # normal derivative. Avoid translating the outgoing modes into
        # the receiver's coordinates by the addition theorem.
        y = receiver * np.sin(theta)
        z = 2 * h - receiver * np.cos(theta)
        rho = np.hypot(y, z)
        angle = n * np.arctan2(y, z)
        weight = -section.gamma * special.iv(n, x * source)
        wave = weight * special.kv(n, x * rho)
        derivative = weight * x * special.kvp(n, x * rho)
        normal = (receiver - 2 * h * np.cos(theta)) / rho
        angular = 2 * h * np.sin(theta) / rho**2
        image = project @ (wave * np.cos(angle))
        slope = project @ (
            receiver * (derivative * normal * np.cos(angle) - n * wave * angular * np.sin(angle))
        )
        if receiver == a:
            result = np.diag(potential) + image
            result[0] = (np.diag(inside - e * outside) + (1 - e) * slope)[0]
            return result, (np.diag(potential) + image)[0]
        return np.diag(e * inside - outside) + (e - 1) * slope

    aa, va = block(a, a)
    ab, vb = block(a, b)
    matrix = np.block([[aa, ab], [block(b, a), block(b, b)]])
    load = np.zeros(len(matrix))
    load[0] = 1
    return np.r_[va, vb] @ np.linalg.solve(matrix, load)
