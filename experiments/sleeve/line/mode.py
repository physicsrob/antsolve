"""Check the propagation constant and reaction impedance on an infinite covered pair."""

from argparse import ArgumentParser
import csv
from math import tau
from pathlib import Path
from unittest.mock import patch

import numpy as np

from experiments.lab.guided.modes import Pair, branch
from experiments.lab.guided_ref import collocation, power
from antsolve.solvers._conventions import ETA, K_PER_HZ

from .study import CORE, DISTANCE, EPS, FREQ, RADIUS, reference


def slope(pair, p, step):
    """Differentiate the axial PEC field required to carry fixed opposite currents."""
    difference = np.array([1, -1])

    def drive(index):
        matrix, rhs = pair.system(index)
        return difference @ np.linalg.solve(matrix, rhs @ difference)[-2:]

    return ETA * (drive(p + step) - drive(p - step)) / (4 * tau * step)


def reaction(pair, mode, order):
    """Unconjugated cross product over both half-planes, normalized by I squared."""
    radius = 20 / (collocation.K * np.sqrt(mode.p**2 - 1)).real
    integral = 0j
    for side in (0, 1):
        for j, (xy, theta, weight) in enumerate(power.cells(order, radius, side)):
            sources = pair.coats[side] if j == 0 else pair.air
            fields = collocation.Samples(sources, xy, theta).fields(mode.p, EPS if j == 0 else 1)
            f = fields.apply(mode.coefficients[side + 1 if j == 0 else 0])
            integral += weight @ (f.er * f.ht - f.et * f.hr)
    return ETA * integral / tau**2


def compare():
    k = K_PER_HZ * FREQ
    a, b = CORE / DISTANCE, RADIUS / DISTANCE
    geometry = Pair((EPS,) * 2, k * DISTANCE, (a,) * 2, (b,) * 2)
    for order, count, quad in ((6, 14, 24), (12, 20, 40)):
        p, ratio, residual = branch(geometry, 1.03 - 0.0001j, order)
        if abs(ratio + 1) > 1e-8:
            raise ArithmeticError("lost differential mode")
        gamma = 1j * k * p
        # Adapt only the geometry and k0 D of the existing reference fixture.
        params = dict(A=a, B=b, K=k * DISTANCE)
        with patch.multiple(collocation, **params), patch.multiple(power, **params):
            pair = collocation.Pair(count, 0.5, geometry.materials)
            mode = pair.mode(p)
            checks = pair.diagnostics(mode)
            coarse = slope(pair, p, 1e-4)
            fine = slope(pair, p, 1e-5)
            zc = reaction(pair, mode, quad)
        yield dict(
            angular=order,
            points=count,
            quadrature=quad,
            alpha_np_m=gamma.real,
            beta_rad_m=gamma.imag,
            Z_re=zc.real,
            Z_im=zc.imag,
            slope_re=fine.real,
            slope_im=fine.imag,
            slope_step=abs(coarse / fine - 1),
            singular_ratio=residual,
            boundary=max(checks[q] for q in ("axial", "transverse", "normal")),
            condition=checks["condition"],
        )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--output", type=Path, help="save mode and resolution data as CSV")
    args = cli.parse_args()
    rows = list(compare())
    if args.output:
        with args.output.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)

    g, z = reference(True)
    for row in rows:
        gamma = complex(row["alpha_np_m"], row["beta_rad_m"])
        zc = complex(row["Z_re"], row["Z_im"])
        derivative = complex(row["slope_re"], row["slope_im"])
        print(f"Order {row['angular']}   γ = {gamma:.12g} /m   Z = {zc:.12g} Ω")
        print(f"Relative difference between impedance calculations {abs(zc / derivative - 1):.3g}")
        if not max(row["boundary"], row["slope_step"], abs(zc / derivative - 1)) < 1e-7:
            raise ArithmeticError("unresolved mode")
        print(
            f"Relative differences from transverse phase {gamma.imag / g.imag - 1:.4g}, "
            f"attenuation {gamma.real / g.real - 1:.4g}, impedance {abs(zc / z - 1):.4g}"
        )
