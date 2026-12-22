"""Compare complete self matrices with singular Cartesian integration.

Run with NumPy, SciPy and the package's normal dependencies from a checkout.
The small cases keep the physical basis fixed while changing the numerical
integration on each side independently.
"""

import csv
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np

from experiments.bends.test_pairs import _coincident
from antsolve.solvers.joint import curved, round
from antsolve.solvers.joint.types import ETA
from tests.joint.test_singular import straight_charge

K = 350.0
A = 0.001
L = 0.002


def geometries():
    def path():
        return round.Path((0, 0, 0), (0, 0, 1), (3, 4, 0))

    yield "arc", path().arc(L, (1, 0, 0), 2).tube(A, m=2)
    yield "straight-turn", path().line(L, 1).arc(L, (1, 0, 0), 1).tube(A, m=2)
    yield "twisted", path().arc(L, (1, 0, 0), 1).arc(L, (0, 1, 0), 1).tube(A, m=2)


def cartesian(tube, order):
    """Apply the same V and D lifts to the independent direct panel moments."""
    v, d = (x.reshape(tube.panels, -1, tube.n) for x in round.maps(tube, K))
    out = np.zeros((tube.n, tube.n), dtype=complex)
    ref = SimpleNamespace(**vars(tube), k=K)
    for i, j in ((0, 0), (0, 1), (1, 1)):
        a, b = _coincident(ref, i, j, m=tube.m, order=order, nphi=2 * order)
        z = v[i].T @ a @ v[j] - d[i].T @ b @ d[j]
        out += z
        if i != j:
            out += z.T
    return 1j * ETA * K * out


def record(writer, name, reference, lower, calculated):
    # Use an equilibrated maximum norm so small vector-only rows contribute.
    scale = np.sqrt(np.max(abs(reference), axis=1))
    weights = np.outer(scale, scale)

    def discrepancy(a):
        return np.max(abs(a - reference) / weights)

    witness = reference[-1, -1]
    for order, z in calculated:
        writer.writerow(
            (
                name,
                order,
                len(z),
                witness.real,
                witness.imag,
                np.max(abs(reference)),
                discrepancy(lower),
                discrepancy(z),
                np.max(abs(z - z.T) / weights),
            )
        )
        print(name, order, discrepancy(lower), discrepancy(z), flush=True)


def run(path):
    with path.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            (
                "geometry",
                "order",
                "unknowns",
                "witness_re",
                "witness_im",
                "scale",
                "ref_step",
                "error",
                "reciprocity",
            )
        )
        for name, tube in geometries():
            lower, reference = (cartesian(tube, q) for q in (10, 16))
            record(
                writer,
                name,
                reference,
                lower,
                ((q, curved.matrix(tube, K, order=q)) for q in (8, 12, 16)),
            )
        tube = round.Path((0, 0, 0), (0, 0, 1)).line(L, 1).tube(A, m=9)
        lower, reference = (
            np.diag([straight_charge(A, L, K, m, order=q) for m in range(1, 10)]) for q in (32, 48)
        )
        record(
            writer,
            "coaxial",
            reference,
            lower,
            ((q, curved.matrix(tube, K, order=q)[1:-1:2, 1:-1:2]) for q in (8, 12, 16)),
        )


if __name__ == "__main__":
    run(Path(sys.argv[1]))
