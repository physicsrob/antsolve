"""Independent adaptive integral checks and a fixed-cost regularization experiment."""

import csv
from math import cos, sin

import numpy as np
from scipy.integrate import quad

from ..reference.models import RESULTS
from .quadrature import K, fixed, legacy, moment, rule


def independent(z, rho, h):
    # Substitute x = rho*sinh(t); dx/R cancels exactly.
    lo = np.arcsinh((-h - z) / rho)
    hi = np.arcsinh((h - z) / rho)

    def integral(fn):
        return quad(
            lambda t: fn(K * rho * np.cosh(t)), lo, hi, epsabs=2e-13, epsrel=2e-13, limit=500
        )[0]

    return integral(cos) - 1j * integral(sin)


def cases():
    # From vanishingly thin wires to thick, near, and far interactions.
    for length in [0.002, 0.02, 0.08, 0.15]:
        for ratio in [0.0001, 0.002, 0.01, 0.1, 0.5]:
            for offset in [0, 0.01, 0.49, 0.5, 0.51, 1.0, 2.0, 5.0]:
                z, rho, h = [np.asarray([value * length]) for value in (offset, ratio, 0.5)]
                truth = independent(z.item(), rho.item(), h.item())
                for n in [2, 4, 6, 8, 12]:
                    t, w = rule(n)
                    r = np.hypot(t * h - z, rho)
                    gauss = h * np.sum(w * np.exp(-1j * K * r) / r)
                    for method, result in [
                        ("raw", gauss),
                        ("split", fixed(np, z, rho, h, n)),
                        ("moment", moment(np, z, rho, h, n)),
                    ]:
                        yield dict(
                            length=length,
                            ratio=ratio,
                            offset=offset,
                            method=method,
                            order=n,
                            relative=abs(result.item() / truth - 1),
                        )
                try:
                    result = legacy(np, z, rho, h, z == 0)
                    err = abs(result.item() / truth - 1)
                except ArithmeticError:
                    err = ""
                yield dict(
                    length=length,
                    ratio=ratio,
                    offset=offset,
                    method="legacy",
                    order=0,
                    relative=err,
                )


if __name__ == "__main__":
    with open(RESULTS / "integrals.csv", "w") as f:
        for i, row in enumerate(cases()):
            if i == 0:
                w = csv.DictWriter(f, row.keys())
                w.writeheader()
            w.writerow(row)
