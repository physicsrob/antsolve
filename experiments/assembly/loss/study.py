"""Test a projected round-tube impedance against cross-sectional diffusion."""

from functools import lru_cache
from math import pi, sqrt
from pathlib import Path
import csv
import sys

import numpy as np
from scipy.special import binom, ive

from antsolve.solvers.joint import loss
from antsolve.solvers.joint.round import Path as TubePath
from antsolve.solvers.joint.types import K_PER_HZ
from experiments.physics.loss import section

MU = 4e-7 * pi
A = 0.001
SIGMA = 58e6
F110 = 110**2 / (2 * pi * MU * SIGMA * A**2)
CASES = (
    (1.75e6, 1.1),
    (7.1e6, 1.1),
    (7.1e6, 25.0),
    (F110, 2.0),
    (F110, 1.1),
    (1.8e9, 1.1),
    (F110, 1.01),
    (1.8e9, 1.01),
)
M = 9


def depth(f):
    return 1 / sqrt(pi * f * MU * SIGMA)


@lru_cache
def projection(f):
    """Per-metre impedance of the unit mean and each cosine.

    Use a shared trapezoidal axial envelope, with zero hoop flow even on
    the ramps. Divide by the integral of the squared envelope. Every
    moment of a straight uniform material then has its per-length value.
    """
    t = TubePath((0, 0, 0), (0, 0, 1), (1, 0, 0)).line(3, 3).tube(A, m=M)
    k = K_PER_HZ * f
    p = 2 * M + 1
    cols = np.arange(M + 1)
    modes = 2 * cols[1:] - 1
    y = np.zeros((t.n, M + 1))
    y[np.r_[0, modes], cols] = y[p + np.r_[0, modes], cols] = 1
    y[2 * p + modes, cols[1:]] = 1 / k
    y[4 * p + modes, cols[1:]] = -1 / k
    z = y.T @ loss.matrix(t, k, SIGMA) @ y / (1 + 2 / 3)
    np.testing.assert_allclose(z, np.diag(z.diagonal()), atol=1e-15)
    return z.diagonal()


def wire(f):
    """Test all projected harmonics against scaled modified Bessel functions."""
    z = (1 + 1j) * A / depth(f)
    b = ive(np.arange(M + 2), z)
    exact = z * b[:-1] / b[1:] / (2 * pi * A * A * SIGMA)
    calculated = projection(f) * np.r_[1, np.full(M, 2)]
    planar = (1 + 1j) / (2 * pi * A * SIGMA * depth(f))

    # One V/m in the azimuthal direction on r=a. The jump in axial H
    # determines the circulating sheet current, including the air term.
    # Integrating Joule heat uses only the regular field in the metal.
    current = (z * b[0] / b[1] - 2) / (1j * 2 * pi * f * MU * A)
    ring = TubePath((0, 0, 0), (0, 0, 1)).line(1, 1).tube(A, m=1)
    resistance = loss.matrix(ring, f * K_PER_HZ, SIGMA)[0, 0].real
    weight = 0.5 * abs(2 * pi * A * current) ** 2
    nodes, weights = np.polynomial.legendre.leggauss(192)
    rho = (nodes + 1) / 2
    field = ive(1, z * rho) / b[1] * np.exp(z.real * (rho - 1))
    heat = pi * A**2 * SIGMA * ((weights / 2) @ (rho * abs(field) ** 2))
    return dict(
        hz=f,
        radius_over_depth=z.real,
        R_ohm_m=calculated[0].real,
        X_ohm_m=calculated[0].imag,
        axial_max_error=max(abs(calculated / exact - 1)),
        planar_R_error=planar.real / exact[0].real - 1,
        planar_X_error=planar.imag / exact[0].imag - 1,
        hoop_volume_error=weight * resistance / heat - 1,
        scalar_hoop_error=weight * calculated[0].real / heat - 1,
    )


def solve(f, x, sign, z):
    """Longitudinally constant currents, one peak ampere on each wire.

    Return the total heat per metre of BOTH conductors and its derivative
    per change in x = D/(2a), keeping f, a, conductivity and current fixed.
    The positive harmonics use the facing cosine convention on both wires.
    """
    n = np.arange(1, len(z))
    p = n[:, None] + n
    translation = sign * binom(p, n) * (0.5 / x) ** p / p
    operator = translation + np.diag(1 / n + 4 * z[1:] / (1j * f * MU))
    rhs = -2 * sign * (0.5 / x) ** n / n
    modes = np.linalg.solve(operator, rhs)
    tangent = np.linalg.solve(operator, ((p * translation) @ modes - n * rhs) / x)
    c, dc = np.r_[1, modes], np.r_[0, tangent]
    watts = z.real * c
    return np.array([np.vdot(c, watts).real, 2 * np.vdot(dc, watts).real])


def pair(f, x, sign):
    """Controls from voltage, Poynting flux and volume integration in the metal."""
    u = sqrt(2) * A / depth(f)
    z = np.sqrt(1j) * u
    r0 = (z * ive(0, z) / ive(1, z)).real / (2 * pi * A * A * SIGMA)

    def ref(m):
        pair = section.pair(u, x, sign, order=m)
        return r0 * np.array([pair.multiplier, pair.dx]), pair

    reference, state = ref(96)
    prior = ref(72)[0]
    volume = r0 * section.volume_loss(u, state.electric, 192)
    impedance = projection(f)
    current = solve(f, x, sign, impedance)
    row = dict(
        hz=f,
        x=x,
        drive="opposite" if sign == -1 else "equal",
        gap_over_depth=2 * A * (x - 1) / depth(f),
        watts_m=reference[0],
        slope=reference[1],
        reference_change=max(abs(prior / reference - 1)),
        flux_error=abs(r0 * state.flux / reference[0] - 1),
        volume_error=abs(volume / reference[0] - 1),
    )
    for step in (1e-4, 5e-5):
        h = step * (x - 1)
        plus = solve(f, x + h, sign, impedance)
        minus = solve(f, x - h, sign, impedance)
        row[f"fd_{step}"] = abs((plus[0] - minus[0]) / (2 * h * current[1]) - 1)
    for m in (1, 5, 7, 8, 9):
        result = solve(f, x, sign, impedance[: m + 1])
        row[f"heat_{m}"], row[f"slope_{m}"] = result / reference - 1
    scalar = impedance[0] * np.r_[1, np.full(M, 0.5)]
    row["scalar_heat"], row["scalar_slope"] = solve(f, x, sign, scalar) / reference - 1
    return row


def save(path, rows):
    records = list(rows)
    with path.open("w", newline="") as stream:
        csvout = csv.DictWriter(stream, records[0].keys(), lineterminator="\n")
        csvout.writeheader()
        csvout.writerows(records)


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    folder.mkdir(parents=True, exist_ok=True)
    save(folder / "wire.csv", (wire(f) for f in sorted({f for f, _ in CASES})))
    save(folder / "pair.csv", (pair(f, x, s) for f, x in CASES for s in (-1, 1)))
