"""Original and corrected TEM-illuminated wall at fixed mesh and quadrature."""

from argparse import ArgumentParser
import json
from pathlib import Path

import numpy as np
from numpy.linalg import norm
from scipy.linalg import lu_factor, lu_solve

from antsolve.solvers.joint import solid
from antsolve.solvers.joint.integrals import self_matrix
from ..wall import control, study
from .projection import correction, corrected

RESULT = Path(__file__).with_name("results.json")
FREQUENCIES = (7.1e6, 710e3, 71e3)
COUNTS = (4, 1, 8)
EPS = control.EPS


def pair(z):
    return [z.real, z.imag]


def responses(a, slope, material, b):
    n = len(a) // 2
    sign = np.repeat([1.0, -1.0], n)
    lu = lu_factor(a)
    u = lu_solve(lu, b)
    q, qy = u.T
    rhs, by = b.T
    derivative = slope @ q
    du = 1j * lu_solve(lu, derivative)
    density = 0.5 * np.real(np.vdot(du, rhs) - 0.5 * np.vdot(du, a @ q) - 0.5 * np.vdot(q, a @ du))
    # Reciprocity uses transpose, whereas work uses conjugate transpose.
    result = dict(
        residual=norm(a @ u - b) / norm(b),
        air=pair(-rhs @ (sign * q)),
        air_y=pair(-2 * by @ (sign * q)),
        material=pair(q @ (sign * derivative)),
        mixed=pair(2 * qy @ (sign * derivative)),
        heat_slope_W=density,
    )
    if material is not None:
        z = np.linalg.solve(material, rhs)
        result.update(
            loaded=pair(-rhs @ (sign * z)),
            heat_W=0.5 * np.vdot(z, rhs - 0.5 * a @ z).real,
        )
    return result


def work(a, modified):
    hermitian = (a + a.conj().T) * 0.5
    test = (modified + modified.conj().T) * 0.5
    eigen = np.linalg.eigvalsh(hermitian)
    return dict(
        difference=norm(hermitian - test),
        smallest=eigen[0],
        largest=eigen[-1],
    )


def sweep(order, counts=COUNTS, frequencies=FREQUENCIES):
    body = study.wall(counts, "uniform")
    n = body.n
    waves = [(hz * control.K_PER_HZ, eps) for hz in frequencies for eps in (1, EPS)]
    v, delta, weak = correction(body, waves, order)
    result = []
    for i, hz in enumerate(frequencies):
        k = hz * control.K_PER_HZ
        b = study.incident(body, k, 14)
        a = solid.matrix(body, k, 1, order=order)
        slope = solid.matrix(body, k, 1, order=order, derivative=True)
        lossy = 0.5 * a + self_matrix(body, k, epsilon=EPS, dielectric=True, order=order)
        ac = corrected(a, delta)
        lc = corrected(lossy, delta)
        raw = v.T @ a[:n, n:] @ v
        clean = v.T @ ac[:n, n:] @ v
        material = v.T @ lc[:n, n:] @ v
        target = 2 * weak[2 * i]
        medium = weak[2 * i] + weak[2 * i + 1]
        row = dict(
            hz=hz,
            order=order,
            counts=counts,
            defect=norm(delta),
            raw=norm(raw),
            clean=norm(clean),
            weak=norm(target),
            relative_air=norm(clean - target) / norm(target),
            relative_lossy=norm(material - medium) / norm(medium),
            air_work=work(a, ac),
            lossy_work=work(lossy, lc),
            original=responses(a, slope, lossy, b),
            corrected=responses(ac, slope, lc, b),
        )
        result.append(row)
        print(
            hz,
            order,
            row["raw"],
            row["clean"],
            row["relative_air"],
            row["relative_lossy"],
            row["original"]["air"][1],
            row["corrected"]["air"][1],
            flush=True,
        )
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--orders", nargs="+", type=int, default=[8, 12, 16])
    parser.add_argument("--write", action="store_true", help="checkpoint missing orders")
    parser.add_argument(
        "--refresh", action="store_true", help="recompute and replace selected orders"
    )
    args = parser.parse_args()
    write = args.write or args.refresh
    data = json.loads(RESULT.read_text()) if RESULT.exists() and write else {}
    for order in args.orders:
        if str(order) in data and not args.refresh:
            continue
        data[str(order)] = sweep(order)
        if write:
            RESULT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
