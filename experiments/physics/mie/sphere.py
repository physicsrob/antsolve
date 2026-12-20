"""Exterior scattered electric field in the exp(+jωt) convention.

The reaction is minus the field tested on the receiving current element.
Lengths are in metres and k in rad/m. The sphere is centered at the origin.
See formulation.md for normalized functions, phase conventions and derivations.
"""

from math import pi

import numpy as np


def _regular(q, count):
    """Normalized j_n for squared argument q. Orders 0 through count inclusive."""
    # Descend in n from two absolutely convergent power series. The initial
    # series terms decrease at least as fast as (1/4)**m / m!.
    q = np.asarray(q)
    start = max(count, int(np.ceil(abs(q).max())))
    j = np.empty((start + 2,) + q.shape, dtype=np.result_type(q, 1.0))
    for n in (start, start + 1):
        term = 1.0
        j[n] = 1.0
        for m in range(1, 16):
            term = term * (-0.5 * q / (m * (2 * n + 2 * m + 1)))
            j[n] += term
    for n in range(start, 0, -1):
        j[n - 1] = j[n] - q / ((2 * n + 1) * (2 * n + 3)) * j[n + 1]
    return j[:count + 1]


def _outgoing(x, order):
    """Scaled h_n^(2), (x h_n^(2))' for n=1 through order and regular j_n.

    Retain the tiny regular part explicitly. Recurring directly in complex
    Hankel functions would lose radiated power at high order near the sphere.
    """
    q = np.asarray(x, dtype=float) ** 2
    j = _regular(q, order + 1)
    y = np.empty_like(j)
    y[0] = np.cos(x)
    y[1] = y[0] + x * np.sin(x)
    factor = np.empty_like(j)
    factor[0] = x
    for n in range(1, order + 1):
        y[n + 1] = y[n] - q / (4 * n * n - 1) * y[n - 1]
        factor[n] = factor[n - 1] * (q / (4 * n * n - 1))
    factor[-1] = factor[-2] * (q / (4 * (order + 1) ** 2 - 1))
    h = y - 1j * factor * j
    n = np.arange(1, order + 1).reshape((-1,) + (1,) * q.ndim)
    return h[1:-1], (n + 1) * h[1:-1] - (2 * n + 1) * h[2:], j


def _coefficients(x, epsilon_r, order):
    """Scaled TM and TE reflection amplitudes, and derivatives wrt εr."""
    if not (np.isfinite(epsilon_r) and epsilon_r.real > 0 and epsilon_r.imag <= 0):
        raise ValueError("expected a passive dielectric with positive real permittivity")
    if not (0 < x <= 20 and abs(x**2 * epsilon_r) <= 1600 and order >= 1):
        raise ValueError("reference range requires 0 < ka ≤ 20, |mka| ≤ 40 and positive order")
    n = np.arange(1, order + 1)
    h, hp, regular = _outgoing(x, order)
    j, j1 = regular[1:-1], regular[2:]
    v = (n + 1) * j - (x**2 / (2 * n + 3)) * j1
    u = _regular(epsilon_r * x**2, order + 2)
    u, u1, u2 = u[1:-2], u[2:-1], u[3:]
    du = -x**2 * u1 / (2 * (2 * n + 3))
    du1 = -x**2 * u2 / (2 * (2 * n + 5))
    factor = x**2 / (2 * n + 3)
    w = (n + 1) * u - epsilon_r * factor * u1
    dw = (n + 1) * du - factor * (u1 + epsilon_r * du1)
    # The TE numerator equals u*v - w*j. Cancel the two O(n) terms
    # analytically before subtracting. TM adds a dielectric contrast term.
    num = factor * (epsilon_r * u1 * j - j1 * u)
    dnum = factor * ((u1 + epsilon_r * du1) * j - j1 * du)
    num = np.stack((num + (epsilon_r - 1) * u * v, num))
    dnum = np.stack((dnum + (u + (epsilon_r - 1) * du) * v, dnum))
    den = w * h - np.stack((epsilon_r * u, u)) * hp
    dden = dw * h - np.stack((u + epsilon_r * du, du)) * hp
    r = num / den
    return r, (dnum - r * dden) / den


def self_loading(k, radius, distance, epsilon_r, *, order=64, eta=376.73):
    """Additional [radial, tangential] reaction for a current moment in Ω/m²."""
    return self_slopes(k, radius, distance, epsilon_r, order=order, eta=eta)[0]


def self_slopes(k, radius, distance, epsilon_r, *, order=64, eta=376.73):
    """Return self loading, its distance slope (Ω/m³) and material slope (Ω/m²).

    Distance moves the source and receiver together along the same radius.
    Material variation is in relative permittivity at fixed k in free space.
    """
    _exterior(k, radius, distance, eta)
    x, y = k * radius, k * distance
    coefficients, dcoefficients = _coefficients(x, epsilon_r, order)
    n = np.arange(1, order + 1)
    ll = n * (n + 1)
    h, hp, _ = _outgoing(y, order)
    # Physical derivatives of h, h/y and (yh)'/y with the SAME scaling
    # as the values. The radial wave equation removes second derivatives.
    dh = (hp - h) / y
    r, dr = h / y, (hp - 2 * h) / y**2
    t, dt = hp / y, ((ll - y**2) * h - hp) / y**2
    scale = 1j * (eta * k**2 / (4 * pi * x)) * (radius / distance)**(2 * n + 2)

    def value(tm, te):
        return np.array((scale @ (tm * ll * r**2), scale @ (tm * t**2 + te * h**2) / 2))

    tm, te = coefficients
    dz = k * np.array((scale @ (2 * tm * ll * r * dr), scale @ (tm * t * dt + te * h * dh)))
    return value(tm, te), dz, value(*dcoefficients)


def _exterior(k, radius, distance, eta):
    if not (k > 0 and eta > 0 and radius > 0 and np.all(distance > radius)):
        raise ValueError("all point moments must lie strictly outside the sphere")
    if not np.all(k * distance <= 40):
        raise ValueError("reference range requires kr ≤ 40")


def _harmonics(unit, direction, order):
    """Real surface harmonics and derivatives, normalized to sum of squares one.

    Differentiate the solid-harmonic recurrence along two tangent directions
    to avoid coordinate singularities at both poles.
    """
    radial = (unit * direction).sum(axis=1)
    vectors = np.stack((unit, direction - unit * radial[:, None], np.cross(unit, direction)))
    xy = vectors[:, :, 0] + 1j * vectors[:, :, 1]
    z = vectors[:, :, 2, None]
    prev = np.zeros((3, len(unit), 1), complex)
    prev[0] = 1
    older = None
    for n in range(1, order + 1):
        this = np.empty((3, len(unit), n + 1), complex)
        m = np.arange(n)
        this[:, :, :n] = z[0] * prev
        this[1:, :, :n] += z[1:] * prev[0]
        this[:, :, :n] *= 2 * n - 1
        if n > 1:
            this[:, :, :n - 1] -= np.sqrt((n - 1)**2 - m[:-1]**2) * older
        this[:, :, :n] /= np.sqrt(n**2 - m**2)
        this[:, :, n] = xy[0] * prev[:, :, -1]
        this[1:, :, n] += xy[1:] * prev[0, :, -1]
        if n > 1:
            this[:, :, n] *= np.sqrt((2 * n - 1) / (2 * n))
        yield np.concatenate((this.real, this.imag[:, :, 1:]), axis=2)
        older, prev = prev, this


def _features(k, radius, points, directions, order, eta):
    """Outgoing spherical-wave amplitudes at the test moments for each n."""
    points, directions = np.asarray(points, float), np.asarray(directions, float)
    if points.ndim != 2 or points.shape[1] != 3 or directions.shape != points.shape:
        raise ValueError("points and directions must each have shape (N, 3)")
    r = np.linalg.norm(points, axis=1)
    _exterior(k, radius, r, eta)
    unit = points / r[:, None]
    dr = (unit * directions).sum(axis=1)
    h, hp, _ = _outgoing(k * r, order)
    for n, (y, d, v) in enumerate(_harmonics(unit, directions, order), start=1):
        ll = np.sqrt(n * (n + 1))
        scale = (radius / r)**(n + 1) / np.sqrt(k * radius)
        tm = (ll * dr * h[n - 1])[:, None] * y + (hp[n - 1] / ll)[:, None] * d
        yield (scale / (k * r))[:, None] * tm, (scale * h[n - 1] / ll)[:, None] * v


def reaction(k, radius, points, directions, epsilon_r, *, order=32, eta=376.73,
             material_derivative=False):
    """Reciprocal scattered-reaction matrix between point moments in Ω/m².

    Points and their real directions are corresponding rows of (N, 3) arrays.
    Set material_derivative to compute ∂Z/∂εr instead of Z. No free-space
    interaction, singular self field or arbitrary wire radius is included.
    """
    coef = _coefficients(k * radius, epsilon_r, order)[int(material_derivative)]
    result = np.zeros((len(points), len(points)), complex)
    for n, pair in enumerate(_features(k, radius, points, directions, order, eta)):
        for amplitude, field in zip(coef[:, n], pair):
            result += amplitude * (field @ field.T)
    return 1j * eta * k**2 / (4 * pi) * result
