"""Independent meridian Maxwell boundary integral for a uniformly driven torus.

Normalize distances by major radius R. The unknown u = R rho E_phi is
constant at the metal. The bore and exterior use vacuum, the annulus
uses its own complex wavenumber. No thin-jacket expansion enters.
"""

from math import pi

import numpy as np
from scipy.special import ellipe, ellipkm1, j1

ETA = 376.73


def kernel(r, s, alpha, delta, k):
    """Return the angular Green integral for u and its target normal derivative.

    The meridian circles have radii r and s. Their polar angles are
    alpha and alpha+delta. d and t are squared distances between opposite
    limits of relative azimuth. Primes here mean derivatives w.r.t. r.
    """
    x = np.cos(alpha)
    rho = 1 + r * x
    source = 1 + s * np.cos(alpha + delta)
    chord = 4 * s * np.sin(delta / 2) ** 2
    d = (r - s) ** 2 + r * chord
    dd = 2 * (r - s) + chord
    t, dt = d + 4 * rho * source, dd + 4 * x * source
    q = d / t
    dq = (dd - q * dt) / t
    # I_n = (1/4) integral distance^(n-1) dphi, 0 <= phi <= 2 pi.
    # Start the even and odd recurrences with complete elliptic integrals.
    first, second = ellipkm1(q), ellipe(1 - q)
    df = (first - second / q) * dq / (2 * (1 - q))
    ds = (first - second) * dq / (2 * (1 - q))
    h = np.sqrt(t)
    i0, i2 = first / h, second * h
    di0, di2 = df / h - 0.5 * i0 * dt / t, ds * h + 0.5 * i2 * dt / t
    v, dv = t + d, dt + dd
    w, dw = t * d, dt * d + t * dd
    # rho rho' cos(phi) = (t+d-2 distance^2)/4. The leading
    # logarithmic singularity is contained entirely in the n=0 term.
    green = (v * i0 - 2 * i2).astype(complex)
    slope = (dv * i0 + v * di0 - 2 * di2).astype(complex)
    prev, deriv = [i0, 0.0], [di0, 0.0]
    now, tangent = [i2, pi / 2], [di2, 0.0]
    factor = 1.0
    if abs(k) * np.sqrt(np.max(t)) > 4:
        raise ValueError("toroidal control requires |k| times diameter <= 4")
    for n in range(1, 37):
        j = n % 2
        a, b = prev[j], now[j]
        da, db = deriv[j], tangent[j]
        # Integration by parts of sin(phi) * distance^(n-1).
        c = (n * v * b - (n - 1) * w * a) / (n + 1)
        dc = (n * (dv * b + v * db) - (n - 1) * (dw * a + w * da)) / (n + 1)
        factor *= -1j * k / n
        green += factor * (v * b - 2 * c)
        slope += factor * (dv * b + v * db - 2 * dc)
        prev[j], now[j] = b, c
        deriv[j], tangent[j] = db, dc
    return green / (4 * pi), slope / (4 * pi)


def reference(major, metal, outer, k, epsilon, *, modes=12, order=28, volume=False):
    """One volt around every latitude of the metal. Return Z, heat and radiation."""
    a, b, k = metal / major, outer / major, k * major
    material = k * np.sqrt(epsilon)
    # Reflection in z makes every sine coefficient vanish.
    count = 4 * (modes + 1)
    angle = np.arange(count) * (2 * pi / count)
    harmonics = np.arange(modes + 1)
    basis = np.cos(angle[:, None] * harmonics)
    project = basis.T / count
    project[1:] *= 2
    x, weight = np.polynomial.legendre.leggauss(order)
    x = (x + 1) / 2
    # Grade the first interval only. This resolves both the logarithmic
    # singularity at zero and the fastest cosine on the last interval.
    join = pi / 8
    half = np.r_[join * x**6, join + (pi - join) * x]
    delta = np.r_[1, -1][:, None] * half
    weights = np.tile(np.r_[6 * join * x**5 * weight, (pi - join) * weight] / 2, 2)
    delta = delta.reshape(1, -1)
    source = np.cos((angle[:, None] + delta)[..., None] * harmonics)

    def operators(r, s, wave):
        g, h = kernel(r, s, angle[:, None], delta, wave)

        def integral(values):
            joined = np.einsum("ij,ijk->ik", values * (s * weights), source)
            return project @ joined

        jump = 0
        if r == s:
            jump = (project * (1 + r * np.cos(angle))) @ basis / 2
        normal = integral(h)
        # Limits of the derivative in the direction of increasing r.
        return integral(g), normal + jump, normal - jump

    bore, inner, _ = operators(a, a, k)
    air, _, outside = operators(b, b, k)
    shell, _, start = operators(a, a, material)
    ab, across, _ = operators(a, b, material)
    ba, back, _ = operators(b, a, material)
    wall, end, _ = operators(b, b, material)
    drive = np.zeros(modes + 1)
    drive[0] = -1 / (2 * pi)
    core = np.linalg.solve(bore, drive)
    # Match u at a and both u and its normal derivative at b (equal mu).
    matrix = np.block([[shell, ab, np.zeros_like(air)], [ba, wall, -air], [back, end, -outside]])
    rhs = np.r_[drive, 0 * drive, 0 * drive]
    p, q, ext = np.split(np.linalg.solve(matrix, rhs), 3)

    def magnetic(r, du):
        return (basis @ du) / ((1j * ETA * k) * (1 + r * np.cos(angle)))

    current = 2 * pi * a * magnetic(a, start @ p + across @ q - inner @ core).mean()
    work = (basis @ (air @ ext)) * magnetic(b, outside @ ext).conj()
    radiation = -2 * pi**2 * b * work.real.mean()
    heat = 0.5 * current.real - radiation
    # Independent outgoing work from the Fourier transform of the
    # exterior layer. Its azimuthal harmonic gives 2 pi i J_1.
    mu, wg = np.polynomial.legendre.leggauss(16)
    rho, z = 1 + b * np.cos(angle), b * np.sin(angle)
    shape = j1(k * rho * np.sqrt(1 - mu[:, None] ** 2))
    phase = np.exp(1j * k * z * mu[:, None])
    far = 1j * pi * b * (phase * shape * rho * (basis @ ext)).mean(axis=1)
    watts = (pi / ETA) * (wg @ abs(far) ** 2)
    np.testing.assert_allclose(watts, radiation, rtol=1e-6, atol=1e-16)
    if volume:
        # Independent heat from |E_phi|^2 in the material. Integrate in
        # log radius, with both single layers evaluated inside the wall.
        energy = 0.0
        log = np.log(b / a)
        for r, w in zip(a * np.exp(log * (1 + mu) / 2), wg, strict=True):
            field = 0.0
            for s, density in ((a, p), (b, q)):
                g, _ = kernel(r, s, angle[:, None], delta, material)
                field += (g * (source @ density)) @ (s * weights)
            value = abs(field) ** 2 / (1 + r * np.cos(angle))
            energy += w * r**2 * value.mean()
        absorbed = -(pi**2) * k * epsilon.imag / ETA * log * energy
        np.testing.assert_allclose(heat, absorbed, rtol=2e-6, atol=1e-16)
    return 1 / current, heat, radiation
