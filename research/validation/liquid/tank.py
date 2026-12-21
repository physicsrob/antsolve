"""Independent global-mode dipole outside a planar tank. No NEC imports.

Use the dimensionless open-tube operator in experiments.galerkin.reference.
Add a reflected operator for a dielectric film backed by a lossy liquid.
"""

import argparse
import csv
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
import sys

import numpy as np
from scipy import linalg, special

from experiments.galerkin import earth_reference as plane
from experiments.galerkin import reference as tube

PI = np.pi
WALL = 3.7


def film(mu, eps, kd):
    """Reflection at the outer wall. exp(+i omega t), downward wave exp(-i b kd)."""
    if kd == 0:
        return plane.fresnel(mu, eps)
    b = np.sqrt(WALL - 1 + mu**2)
    b = np.where(b.imag > 0, -b, b)
    c = np.sqrt(eps - 1 + mu**2)

    def coefficient(middle, load):
        r = (mu - middle) / (mu + middle)
        back = (middle - load) / (middle + load) * np.exp(-2j * kd * b)
        result = (r + back) / (1 + r * back)
        # Cross-check by transmitting the termination through the film.
        t = 1j * np.tan(kd * b)
        front = middle * (load + middle * t) / (middle + load * t)
        np.testing.assert_allclose(
            result, (mu - front) / (mu + front), atol=2e-12, rtol=2e-12
        )
        return result

    return coefficient(b, c), coefficient(b / WALL, c / eps)


@dataclass(frozen=True)
class Dipole:
    mhz: int
    length: float
    height: float
    level: int

    @property
    def k(self):
        return PI * self.length * self.mhz / 299800

    @property
    def a(self):
        return 3.6 / self.length


@lru_cache(maxsize=1)
def geometry(p):
    """Build both sets of basis transforms once per physical antenna and level."""
    k, a, order = p.k, p.a, p.level
    base = tube.high_integral(k, 256 * order, 4096 * order, 16, rho=a)
    free = tube.operator(k, base, 48, rho=a)
    # Minimum clearance over all wall and height controls. Include the shell
    # branch and split the interval around the lossy liquid transition.
    h = (p.height - 2.2) * 2 / p.length
    stop = (36 if order == 1 else 48) / (2 * k * (h - a))
    u, du = plane.rule(20 * order, np.array([0, 0.125, 0.5, 1]))
    cuts = np.unique(np.r_[np.arange(0, stop, 2), np.sqrt(WALL - 1), 5, 7, stop])
    s, ds = plane.rule(12 * order, cuts)
    width = 32 * order
    phi = (np.arange(width) + 0.5) * PI / (2 * width)
    prop = len(u) * width
    mu = np.repeat(np.r_[u, -1j * s], width)
    weight = (2 * PI / width) * np.repeat(np.r_[du, ds], width)
    cos = np.tile(np.cos(phi), len(u) + len(s))
    q = k * np.sqrt((1 - mu**2).real) * cos
    m = 40 if order == 1 else 64
    index = np.argsort(q)
    b = tube.odd_bessels(m, q[index])
    ring = special.j0(a * np.sqrt(np.maximum(k**2 - q**2, 0)))
    outside = q > k
    ring[outside] = special.i0(a * np.sqrt(q[outside] ** 2 - k**2))
    transform = np.empty((len(q), m))
    transform[index] = b.T * tube.orders(m) * (PI * ring[index] / q[index])[:, None]
    scale = tube.ETA * k**2 / (32 * PI**2)
    return free, transform, mu, prop, cos**2, weight * scale


def solve(p, eps, *, wall=2, shift=0, widths=(2,)):
    free, b, mu, n, c, weight = geometry(p)
    h = (p.height + shift - wall) * 2 / p.length
    te, tm = film(mu, eps, p.k * 2 * wall / p.length)
    phase = np.exp(-2j * p.k * h * mu)
    a = 1 - c
    integrand = 4 * weight * phase * (a * te - c * mu**2 * tm)
    integrand[n:] *= 1j
    z = free.copy()
    m = b.shape[1]
    z[:m, :m] += b.T @ (integrand[:, None] * b)
    drive = np.column_stack(
        [tube.excitation(len(z), fraction=d / p.length) for d in widths]
    )
    solution = linalg.solve(z, drive, assume_a="sym")
    current = (drive * solution).sum(axis=0)
    # Integrate flux into air and through the outer face separately.
    up = np.exp(1j * p.k * h * mu[:n])
    pol = c * abs(mu) ** 2
    sky = a[:n] * abs(up + te[:n] / up) ** 2 + pol[:n] * abs(up - tm[:n] / up) ** 2
    down = a[:n] * (1 - abs(te[:n]) ** 2) + pol[:n] * (1 - abs(tm[:n]) ** 2)
    near = -2 * phase[n:].real * (a[n:] * te[n:].imag + pol[n:] * tm[n:].imag)
    power = weight[:, None] * abs(b @ solution[:m]) ** 2
    flux = np.stack((sky @ power[:n], down @ power[:n], near @ power[n:]))
    defect = flux.sum(axis=0) / (current.real / 2) - 1
    if (
        not np.all(np.isfinite(defect))
        or (flux < 0).any()
        or np.max(abs(defect)) > 1e-6
    ):
        raise ArithmeticError(f"check flux {flux} and defect {defect}")
    return zip(widths, 1 / current, defect, strict=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        "MHz liquid level wall_mm shift_mm drive_mm R_ohm X_ohm balance".split()
    )
    with Path(__file__).with_name("measurements.csv").open() as src:
        rows = list(csv.DictReader(src))
    for mhz in sorted({int(row["MHz"]) for row in rows}):
        for level in (1, 2):
            for row in rows:
                if int(row["MHz"]) != mhz:
                    continue
                p = Dipole(
                    mhz, float(row["length_mm"]), float(row["axis_to_liquid_mm"]), level
                )
                eps = float(row["permittivity"]) - 1j * 59.96 * (299.8 / mhz) * float(
                    row["conductivity_S_m"]
                )
                configs = [(0, 0), (2, 0), (2, -0.2), (2, 0.2)]
                for wall, shift in configs:
                    widths = (2, 1, 3) if (wall, shift) == (2, 0) else (2,)
                    for width, z, balance in solve(
                        p, eps, wall=wall, shift=shift, widths=widths
                    ):
                        writer.writerow(
                            [
                                mhz,
                                row["liquid"],
                                level,
                                wall,
                                shift,
                                width,
                                z.real,
                                z.imag,
                                balance,
                            ]
                        )
                        sys.stdout.flush()
                        if args.smoke and wall == 2:
                            return


if __name__ == "__main__":
    main()
