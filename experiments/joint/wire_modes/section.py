"""Static diagnostic for differential excitation, varying polygon geometry separately."""

import csv
import sys

import numpy as np


def segments(sides, cuts):
    """Piecewise straight contour, with optional clustering at the polygon corners."""
    p = np.exp(2j * np.pi * np.arange(sides) / sides)
    u = np.sin(np.arange(cuts) * np.pi / (2 * cuts)) ** 2
    return (p[:, None] + u * (np.roll(p, -1) - p)[:, None]).ravel()


def interaction(p, x=None):
    """Average log separation of each pair of panels and its spacing derivative."""
    q = p if x is None else 2 * x - p
    a = (np.roll(p, -1) - p)[:, None]
    b = np.roll(q, -1) - q
    d = p[:, None] - q
    center = d + (a - b) / 2
    # Each noncoincident pair sweeps a convex difference region avoiding
    # the origin in its interior. Rotate its center onto the positive real
    # axis, keeping the logarithm's branch cut outside. Hold this rotation
    # fixed when evaluating the spacing derivative.
    rotation = np.exp(-1j * np.angle(center))
    factor = 1 / (a * b * rotation**2)

    def F(z):
        u = z * rotation
        log = np.log(np.where(u == 0, 1, u))
        return u * u * (log - 1.5) / 2, u * (log - 1)

    aa, ab, ac, ad = (F(z) for z in (d, d + a, d - b, d + a - b))
    matrix, first = (factor * (v + w - u - y) for u, v, w, y in zip(aa, ab, ac, ad, strict=True))
    if x is None:
        np.fill_diagonal(matrix, np.log(abs(a[:, 0])) - 1.5)
        return matrix.real
    return matrix.real, (-2 * rotation * first).real


def capacitance(sides, cuts, x):
    """C / (pi epsilon_0) and its derivative per unit spacing in diameters."""
    p = segments(sides, cuts)
    other, derivative = interaction(p, x)
    kernel = other - interaction(p)
    q = np.linalg.solve((kernel + kernel.T) / 2, np.ones(len(p)))
    return q.sum(), -q @ derivative @ q


def circle(x):
    c = 1 / np.arccosh(x)
    return c, -c * c / np.sqrt(x * x - 1)


def check():
    # Directly sample two separated panels. Also vary the center spacing
    # of the entire polygon pair and differentiate after solving afresh.
    p = segments(8, 1)
    x = 1.1
    k, dx = interaction(p, x)
    t, w = np.polynomial.legendre.leggauss(24)
    q = p[0] + (p[1] - p[0]) * (t + 1) / 2
    d = q[:, None] + q[None, :] - 2 * x
    np.testing.assert_allclose(k[0, 0], w @ np.log(abs(d)) @ w / 4, rtol=1e-11)
    np.testing.assert_allclose(dx[0, 0], w @ (-2 / d).real @ w / 4, rtol=1e-11)
    h = 1e-5
    slope = (capacitance(8, 4, x + h)[0] - capacitance(8, 4, x - h)[0]) / (2 * h)
    np.testing.assert_allclose(capacitance(8, 4, x)[1], slope, rtol=1e-7)


if __name__ == "__main__":
    check()
    x = 1.1
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["sides", "cuts", "capacitance", "slope", "C_ratio", "slope_ratio"])
    c0, s0 = circle(x)
    for sides in (8, 12, 32, 64, 128, 256):
        for cuts in (1, 4, 8, 16, 24) if sides in (8, 12) else (1,):
            c, s = capacitance(sides, cuts, x)
            writer.writerow([sides, cuts, c, s, c / c0, s / s0])
