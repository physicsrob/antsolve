"""Independent checks for a circular pair and a sampled multiwire section."""

from dataclasses import dataclass
from math import acosh, pi, sqrt

import numpy as np

from .section import ETA


@dataclass
class Values:
    z: float
    loss: float
    dz: float
    dloss: float


def exact(x: float) -> Values:
    """Bipolar-coordinate TEM solution at D = 2 a x. Slopes are per unit x."""
    y = sqrt((x - 1) * (x + 1))
    return Values(ETA / pi * acosh(x), x / y, ETA / (pi * y), -1 / y**3)


def sampled(centers, radii, currents, count, warp=0.0):
    """Equipotentials and charge constraints imposed in physical space.

    Odd trigonometric interpolation treats the singular log on a circle
    analytically. All remaining interactions are direct point to point.
    Optional node grading via a circular automorphism clusters samples on
    the facing sides of wires 0 and 1. No expansion of the mutual kernel.
    """
    if count % 2 != 1 or count < 3:
        raise ValueError("use an odd sample count of at least three")
    centers, radii, currents = map(np.asarray, (centers, radii, currents))
    num = len(centers)
    phi = np.arange(count) * (2 * pi / count)
    u = np.exp(1j * phi)
    w = np.zeros((num, 1))
    w[0], w[1] = warp, -warp
    nodes = centers[:, None] + radii[:, None] * (u + w) / (1 + w * u)
    jac = (1 - w**2) / abs(1 + w * u) ** 2
    m = np.arange(1, (count + 1) // 2)
    singular = np.sum(np.cos(phi[:, None] * m) / m, axis=1)
    indices = np.arange(count)
    self_log = singular[indices[:, None] - indices]
    rows = []
    for i in range(num):
        row = []
        for j in range(num):
            if i == j:
                change = 0.5 * np.log(jac[i])
                row.append(self_log - np.log(radii[i]) - change - change[:, None])
            else:
                row.append(-np.log(np.abs(nodes[i, :, None] - nodes[j])))
        rows.append(np.hstack(row))
    membership = np.repeat(np.eye(num), count, axis=0)
    matrix = np.block(
        [
            [np.vstack(rows) / count, -membership],
            [membership.T / count, np.zeros((num, num))],
        ]
    )
    rhs = np.concatenate((np.zeros(count * num), currents))
    x = np.linalg.solve(matrix, rhs)
    f, potential = x[:-num].reshape(num, count) / jac, x[-num:]
    z = ETA / (2 * pi) * (currents @ potential)
    loss = np.sum(np.mean(jac * f**2, axis=1) / radii) / np.sum(currents**2 / radii)
    return z, loss, f


def differenced(make_section, x: float, count: int, step: float, warp=0.0):
    z, loss, f = sampled(*make_section(x), count, warp)
    plus = sampled(*make_section(x + step), count, warp)[:2]
    minus = sampled(*make_section(x - step), count, warp)[:2]
    dz, dloss = np.subtract(plus, minus) / (2 * step)
    return Values(z, loss, dz, dloss), f


def common_moments(x, order):
    """Common pair behind a remote return. Absolute voltage is undefined.

    Repeated Kelvin images at r_k = sinh(k xi)/sinh((k+1) xi), xi = acosh(x).
    This computes the convergent differences without large hyperbolic terms.
    """
    xi = acosh(x)
    k = np.arange(int(np.ceil(19 / xi)) + 1)
    r = np.exp(-xi) * np.expm1(-2 * k * xi) / np.expm1(-2 * (k + 1) * xi)
    powers = r[:, None] ** np.arange(1, order + 1)
    sign = 1 - 2 * (k[:-1] % 2)
    return sign @ (powers[:-1] - powers[1:])
