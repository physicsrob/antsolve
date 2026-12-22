"""Independent readouts for every equal-cost intervention in protocol.md.

Run only after the orderings are recorded. This module never reads a prediction.
"""

import csv
from dataclasses import dataclass
from functools import cache
from itertools import combinations
from math import pi
import sys

import numpy as np

from antsolve.kernels import Plan

from .fixtures import NAMES, groups
from .subdivision import refined


@cache
def sphere(order):
    u, weights = np.polynomial.legendre.leggauss(order)
    width = 2 * order
    return (
        np.repeat(np.arccos(u), width),
        np.tile(np.arange(width) * pi / order, order),
        np.repeat(weights, width) * pi / order,
    )


def far(plan, g, abc, order):
    theta, phi, weights = sphere(order)
    field = np.empty((len(theta), 2), dtype=complex)
    for start in range(0, len(theta), 128):
        take = slice(start, start + 128)
        et, ep = plan.field(g, abc, theta[take], phi[take])
        field[take] = np.column_stack((et.numpy(), ep.numpy()))
    watts = weights @ np.sum(abs(field) ** 2, axis=1) / (2 * plan.profile.eta)
    return field, watts


@dataclass(frozen=True)
class Measurement:
    n: int
    z: complex
    accepted: float
    watts: float
    low_order_watts: float
    relative_residual: float
    field: np.ndarray

    def distance(self, other):
        """Distances in ohms and relative RMS complex field at the same 1 V."""
        weights = sphere(24)[2]

        def squared(f):
            return weights @ np.sum(abs(f) ** 2, axis=1)

        return abs(self.z - other.z), np.sqrt(
            squared(self.field - other.field) / squared(other.field)
        )

    def row(self, reference):
        return [
            self.z.real,
            self.z.imag,
            self.accepted,
            self.watts,
            100 * (self.watts / self.accepted - 1),
            100 * (self.low_order_watts / self.accepted - 1),
            self.relative_residual,
            *self.distance(reference[3]),
            *self.distance(reference[4]),
        ]


def solve(model):
    plan = Plan(model)
    g = plan.geometry()
    matrix, rhs, x, abc = plan.solve(g)
    residual = ((matrix @ x - rhs).norm() / rhs.norm()).item()
    (src,) = plan.feeds
    voltage = plan.voltage[src].item()
    current = (abc[0] + abc[2])[src].item()
    accepted = 0.5 * (voltage * current.conjugate()).real
    _, low = far(plan, g, abc, 12)
    field, watts = far(plan, g, abc, 24)
    if not (voltage == 1 and accepted > 0 and np.isfinite([accepted, residual, watts, low]).all()):
        raise ValueError(f"unexpected passive control at {model.n} segments")
    return Measurement(model.n, voltage / current, accepted, watts, low, residual, field)


def interventions(name):
    eligible = range(1, len(groups(name)) + 1)
    for size in (1, 2):
        yield from combinations(eligible, size)


def main():
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        (
            "case treatment g1 g2 segments R_ohm X_ohm accepted_W far_W defect_pp "
            "defect12_pp solve_residual dZ3_ohm dE3_relative dZ4_ohm dE4_relative"
        ).split()
    )
    for name in NAMES:
        reference = {k: solve(refined(name, k)) for k in (1, 2, 3, 4)}

        def emit(label, ids, measurement):
            values = measurement.row(reference)
            if not np.isfinite(values).all():
                raise ValueError((name, label, ids))
            out.writerow(
                [
                    name,
                    label,
                    *ids,
                    *([""] * (2 - len(ids))),
                    measurement.n,
                    *(f"{v:.12g}" for v in values),
                ]
            )

        for k, measurement in reference.items():
            emit("original" if k == 1 else f"all-{k}", (), measurement)
        for ids in interventions(name):
            emit("split", ids, solve(refined(name, selected=ids)))
        print(f"Finished {name}", file=sys.stderr)


if __name__ == "__main__":
    main()
