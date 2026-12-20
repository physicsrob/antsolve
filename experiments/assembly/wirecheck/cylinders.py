"""Open circular pair. Global Fourier–Bessel testing, including both voltage symmetries."""

import argparse
from pathlib import Path

import numpy as np
from scipy import special

from experiments.galerkin.reference import orders
from experiments.physics.coupled import pair

from .tables import ETA, columns, save

LENGTH = 0.040
RADIUS = 0.001
SPAN = 0.004
HZ = 1.8e9
CONTROL = 0.00220
RESERVED = 0.00234
MIX = (1, -0.4 + 0.7j)
N = np.array([2, -1, 2]) / 3
P = np.array([-4, 2, 5]) / (3 * np.sqrt(5))
Q = np.array([1, 2, 0]) / np.sqrt(5)
FINE = pair.Rule(branch=40, panel=20, split=5, smooth=120, rotated=32)


def geometry(d):
    return pair.Pair(spacing=d / (2 * RADIUS), length=LENGTH, radius=RADIUS, hz=HZ)


def far(sol, rays):
    """Evaluate r exp(jkr) E analytically in z, periodically around each circle."""
    rays = np.asarray(rays)
    nm, count = sol.axial.shape
    n = orders(count)
    m = np.arange(nm)
    k, rho = sol.case.kappa, sol.case.rho
    q = k * rays[:, 2:3]
    # Integral over t=z/L of cos(n asin(t)) is pi n J_n(q)/q.
    # Use the adjacent-order sum also at q=0. The primitive of the hoop
    # current vanishes at both ends, giving the factor -j q by parts.
    axial = (np.pi / 2) * (special.jv(n - 1, q) + special.jv(n + 1, q))
    z = axial @ sol.axial.T
    hoop = -1j * q * rho * (axial @ (sol.primitive - sol.axial).T) / np.maximum(m, 1)
    phi = np.arange(2 * nm + 24) * (np.pi / (nm + 12))
    z = z @ np.cos(np.outer(m, phi))
    hoop = hoop @ np.sin(np.outer(m, phi))
    cs, sn = np.cos(phi), np.sin(phi)
    phase = k * rho * (rays[:, 0:1] * cs + rays[:, 1:2] * sn)
    field = np.zeros_like(rays, dtype=complex)
    for sign, voltage, offset in ((1, 1, 0), (-1, sol.sign, 2 * sol.case.spacing)):
        wave = voltage * np.exp(1j * (sign * phase + k * rho * offset * rays[:, 0:1]))
        field[:, 0] -= np.mean(sign * wave * hoop * sn, axis=1)
        field[:, 1] += np.mean(sign * wave * hoop * cs, axis=1)
        field[:, 2] += np.mean(wave * z, axis=1)
    transverse = field - rays * np.sum(field * rays, axis=1, keepdims=True)
    return (-1j * k * ETA / (4 * np.pi)) * transverse


def rays(order):
    z, w = special.roots_legendre(order)
    phi = np.arange(2 * order) * np.pi / order
    s = np.sqrt(1 - z**2)
    directions = np.column_stack(
        (np.outer(s, np.cos(phi)).ravel(), np.outer(s, np.sin(phi)).ravel(), np.repeat(z, len(phi)))
    )
    return np.vstack((N, directions)), np.repeat(w * np.pi / order, len(phi))


def observations(solutions, mixed=False, order=10):
    """Combine complex fields before squaring, including for the asymmetric drive."""
    directions, weight = rays(order)
    modes = np.array([[1, 1], [1, -1]])
    f = np.stack([far(sol, directions) for sol in solutions])
    y = np.array([sol.y for sol in solutions])
    dy = np.array([sol.derivative for sol in solutions]) / (2 * RADIUS)
    drives = {"equal": (1, 1), "opposite": (1, -1)}
    if mixed:
        drives["mixed"] = MIX
    for drive, v in drives.items():
        a = modes @ v / 2
        i, di = modes @ (a * y), modes @ (a * dy)
        field = np.einsum("j,jni->ni", a, f)
        work = 0.5 * np.vdot(v, i).real
        radiated = weight @ (abs(field[1:]) ** 2).sum(axis=1) / (2 * ETA)
        yield dict(
            drive=drive,
            **columns(I1=i[0], I2=i[1], dI1=di[0], dI2=di[1], Fp=P @ field[0], Fq=Q @ field[0]),
            accepted_w=work,
            radiated_w=radiated,
        )


def solve(case, sign, axial, angular, rule=pair.Rule()):
    a = pair.moments(case, axial, angular, sign, rule=rule)
    dx = pair.moments(case, axial, angular, sign, derivative=True, rule=rule)
    return pair.solve(a, [SPAN], derivative=dx)[0]


def predict(d, *, axial=64, angular=14):
    """Reuse one set of fine moments for independent axial and angular cuts."""
    case = geometry(d)
    grids = {
        "fine": (axial, angular),
        "axial": (40, angular),
        "angular": (axial, 10),
    }
    result = {key: [] for key in grids}
    result["quadrature"] = []
    for sign in (1, -1):
        a = pair.moments(case, axial, angular, sign, rule=FINE)
        dx = pair.moments(case, axial, angular, sign, derivative=True, rule=FINE)
        for key, (n, m) in grids.items():
            solution = pair.solve(a, [SPAN], axial=n, angular=m, derivative=dx)[0]
            result[key].append(solution)
        del a, dx
        result["quadrature"].append(solve(case, sign, axial, angular))
    for grid, solutions in result.items():
        n, m = grids.get(grid, (axial, angular))
        for obs in observations(
            solutions, mixed=d == RESERVED, order=8 if grid == "quadrature" else 12
        ):
            yield dict(spacing_m=d, grid=grid, axial=n, angular=m, **obs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--reserved", action="store_true")
    args = parser.parse_args()
    d = RESERVED if args.reserved else CONTROL
    name = "pair-reserved.csv" if args.reserved else "pair-control.csv"
    save(args.directory / name, list(predict(d)))


if __name__ == "__main__":
    main()
