"""TM0 wave on a round wire. Complex permittivities, exp(jωt - jβz).

Independent of Antsolve. Requires NumPy and SciPy. The optional check integrates the
two radial field equations numerically instead of expanding the annular field.
"""

from argparse import ArgumentParser
from cmath import exp, log, sqrt
import csv
from math import pi
from pathlib import Path
import sys

import numpy as np
from scipy import constants, integrate, optimize, special

HERE = Path(__file__).resolve().parent
CORE = 0.25e-3
SLEEVE = 0.54e-3
SIGMA = 58e6
PVC = 3 * (1 - 0.01j)


def index(ghz, *, coating=PVC, sigma=SIGMA, check=False):
    omega = 2 * pi * ghz * 1e9
    k = omega / constants.c
    a = k * CORE
    b = a if coating is None else k * SLEEVE
    metal = 1 - 1j * sigma / (constants.epsilon_0 * omega)

    # Dimensionless radius r = k0 rho, fields E and P = eps/(eps - n²) dE/dr.
    # P is proportional to H_phi with the same factor in every medium.
    def mismatch(v, *, use_ode=False):
        q2 = exp(complex(*v))
        n2 = 1 + q2
        p = sqrt(n2 - metal)
        # The ratio of exponentially scaled I functions avoids overflow in copper.
        e = -p * special.ive(0, p * a) / (metal * special.ive(1, p * a))
        h = 1.0
        if coating is not None:
            g2 = coating - n2
            if use_ode:

                def rhs(r, y):
                    return [g2 * y[1] / coating, -coating * y[0] - y[1] / r]

                sol = integrate.solve_ivp(
                    rhs, (a, b), [e, 1 + 0j], method="DOP853", rtol=1e-11, atol=1e-13
                )
                if not sol.success:
                    raise ArithmeticError(sol.message)
                e, h = sol.y[:, -1]
            else:
                g = sqrt(g2)

                def fields(r):
                    return np.array(
                        [
                            [special.jv(0, g * r), special.yv(0, g * r)],
                            [
                                -coating / g * special.jv(1, g * r),
                                -coating / g * special.yv(1, g * r),
                            ],
                        ]
                    )

                e, h = fields(b) @ np.linalg.solve(fields(a), [e, h])
        q = sqrt(q2)
        outside = q * special.kv(0, q * b) / special.kv(1, q * b)
        delta = (e / h - outside) / outside
        return np.array([delta.real, delta.imag])

    guess = log(0.12 - 0.001j if coating is not None else 0.0005 - 0.0005j)
    r = optimize.root(mismatch, [guess.real, guess.imag], tol=1e-11)
    n = sqrt(1 + exp(complex(*r.x)))
    if not (
        r.success
        and np.linalg.norm(mismatch(r.x)) < 1e-9
        and 1 < n.real < 1.5
        and n.imag < 0
    ):
        raise ArithmeticError(f"no passive bound root at {ghz} GHz")
    if check and np.linalg.norm(mismatch(r.x, use_ode=True)) > 1e-9:
        raise ArithmeticError("annulus transfer differs from radial integration")
    return n


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("wire", "GHz", "n_real", "n_imag", "n_real_low_eps"))
    with (HERE / "bars.csv").open() as src:
        for row in csv.DictReader(src):
            f = float(row["GHz"])
            bare = row["wire"] == "bare"
            n = index(f, coating=None if bare else PVC, check=args.check)
            other = (
                ""
                if bare
                else f"{index(f, coating=2.54 * (1 - 0.01j), check=args.check).real:.9f}"
            )
            writer.writerow(
                [row["wire"], row["GHz"], f"{n.real:.9f}", f"{n.imag:.9f}", other]
            )


if __name__ == "__main__":
    main()
