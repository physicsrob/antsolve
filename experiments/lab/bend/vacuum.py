"""Independent Coulomb integration of the prescribed charge in homogeneous air."""

from math import pi

import numpy as np
from scipy.special import ellipe, ellipkm1, roots_legendre


def potential(radius, m, order):
    """Coefficients g and h at unit sheet radius, using no field expansion."""
    if m not in (0, 1):
        raise ValueError("Coulomb control uses m=0 or 1")
    theta = np.arange(2 * order) * (pi / order)
    r = radius + np.cos(theta)
    # At angular separation d the distance squared is
    # 4 sin²(d/2) + 4 r r' sin²(phi/2). Resolve its logarithmic ring integral.
    z, w = roots_legendre(order)
    u = (z + 1) / 2
    d = np.pi * u**6
    jac = 3 * pi * w * u**5
    d = np.r_[-d, d]
    jac = np.tile(jac, 2)
    source = radius + np.cos(theta[:, None] + d)
    chord = 4 * np.sin(d / 2) ** 2
    length2 = chord + 4 * r[:, None] * source
    q = chord / length2
    kernel = ellipkm1(q)
    if m == 1:
        kernel = ((1 + q) * kernel - 2 * ellipe(1 - q)) / (1 - q)
    trace = (kernel / np.sqrt(length2) * source) @ jac / pi
    return np.mean(trace * r) / radius, 2 * np.mean(trace * np.cos(theta))


def equipotential(radius, modes, order):
    """Bare torus, m=0. Normalize a unit Dirichlet solution by its monopole at infinity."""
    # Use toroidal coordinates adapted to the unit sheet itself. Evaluate
    # the P functions by Laplace's integral instead of logarithmic derivatives.
    x = radius
    focal = np.sqrt(x * x - 1)
    t, w = roots_legendre(order)
    angle = (1 + t) * pi / 2
    n = np.arange(modes + 1)
    p = w @ (x + focal * np.cos(angle[:, None])) ** (n - 0.5) / 2
    trace = 1 / np.sqrt(x - np.cos(angle))
    coef = (w * trace) @ np.cos(np.outer(angle, n))
    coef[0] /= 2
    return pi * radius / (np.sqrt(2) * focal * np.sum(coef / p))


if __name__ == "__main__":
    import csv
    from pathlib import Path

    with Path(__file__).with_name("monopole.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["R", "modes", "order", "g"])
        for R in (4, 8, 16, 32):
            for n, k in ((8, 96), (16, 192)):
                writer.writerow([R, n, k, equipotential(R, n, k)])
