"""Identify the spherical partial wave contributing most of the backscatter error."""

import argparse
import csv
import sys

import numpy as np
from scipy.optimize import brentq

from ..volume.vie import Cube
from ..volume.wave import far, sphere_rule
from .cartesian import solve
from .radial import EPS, K, RADII, coefficients, sphere
from .study import row


def project(cube, moments, order=12, count=7):
    """Fit the m=1 plane-wave components using vector harmonic orthogonality."""
    u, w = sphere_rule(order)
    mu = u[:, 2]
    x, y = u[:, :2].T
    sin_theta = np.hypot(x, y)
    s, c = y / sin_theta, x / sin_theta
    theta = np.column_stack((mu * c, mu * s, -sin_theta))
    phi = np.column_stack((-s, c, np.zeros(len(s))))
    f = far(cube, moments, u)
    w = w * (1j * cube.k / np.pi)
    v1 = -w * s * (f * phi).sum(axis=1)
    v2 = w * c * (f * theta).sum(axis=1)
    n = np.arange(1, count + 1)
    p = np.array([np.polynomial.legendre.Legendre.basis(degree).deriv()(mu) for degree in n])
    prev = np.concatenate((np.zeros((1, len(mu))), p[:-1]))
    tau = (n[:, None] * mu) * p - (n + 1)[:, None] * prev
    return np.array([p @ v1 + tau @ v2, tau @ v1 + p @ v2]) / (2 * n * (n + 1))


def exact(k, n):
    return np.array([coefficients(k, RADII, EPS, n, 1, electric)[0] for electric in (True, False)])


def quadrupole_peak():
    return brentq(lambda mhz: exact(K * mhz / 900, np.array([2]))[1, 0].imag, 840, 880)


def inspect(n, mhz=900, *, order=12):
    k = K * mhz / 900
    cube = Cube(n, 2 * RADII[-1], k)
    value, m = solve(cube)
    observed = project(cube, m, order)
    degrees = np.arange(1, observed.shape[1] + 1)
    target = exact(k, degrees)
    ref = sphere(k=k)
    weights = (1j / (2 * k)) * (-1) ** degrees * (2 * degrees + 1)
    fit = weights @ (observed[0] - observed[1])
    miss = observed - target
    part = -weights[1] * miss[1, 1]
    error = value.far - ref.far
    b2 = observed[1, 1]
    detail = row("tensor", n, "clear", mhz, value, ref)
    detail.update(
        b2_re=b2.real,
        b2_im=b2.imag,
        wave_b2_re=target[1, 1].real,
        wave_b2_im=target[1, 1].imag,
        far_err_m=abs(error),
        quadrupole_err_m=abs(part),
        rest_err_m=abs(error - part),
        fit_rel=abs(fit / value.far - 1),
        quadrupole_mhz=quadrupole_peak(),
    )
    return detail


def displace(n, step=1e-5):
    """Split the shape derivative into quadrupole and remainder by moving R."""
    cube = Cube(n, 2 * RADII[-1], K)
    d = []
    for delta in (step, -step):
        radii = (RADII[0], RADII[1] + delta, RADII[2])
        value, m = solve(cube, radii=radii)
        b2 = project(cube, m, count=2)[1, 1]
        d.append(np.array([value.far, b2]))
    df, db2 = (d[0] - d[1]) / (2 * step)
    target = sphere().slope
    _, dref = coefficients(K, RADII, EPS, np.array([2]), 1, False)
    weight = -5j / (2 * K)
    error = df - target
    part = weight * (db2 - dref[0])
    return dict(
        n=n,
        step_m=step,
        df_re=df.real,
        df_im=df.imag,
        db_re=(weight * db2).real,
        db_im=(weight * db2).imag,
        wave_db_re=(weight * dref[0]).real,
        wave_db_im=(weight * dref[0]).imag,
        slope_error=abs(error),
        quadrupole_error=abs(part),
        rest_error=abs(error - part),
    )


BRACKETS = ((12, (906, 916)), (16, (886, 902)), (24, (870, 886)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    flags = parser.add_mutually_exclusive_group()
    flags.add_argument("--crossings", action="store_true")
    flags.add_argument("--displace", action="store_true")
    parser.add_argument("grids", nargs="*", type=int, default=[12, 24, 32, 40])
    args = parser.parse_args()
    steps = BRACKETS if args.crossings else [(n, (900,)) for n in args.grids]
    out = None
    for n, frequencies in steps:
        for mhz in frequencies:
            values = displace(n) if args.displace else inspect(n, mhz)
            if out is None:
                out = csv.DictWriter(sys.stdout, values.keys(), lineterminator="\n")
                out.writeheader()
            out.writerow(values)
            sys.stdout.flush()
