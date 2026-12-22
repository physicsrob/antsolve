"""Full 1 V Antsolve transmit and receive solves on the fixed 10 mm elbow."""

import csv
from math import pi, sqrt
import sys

import numpy as np

from antsolve import DefaultSolver
from antsolve.solvers.joint import round as circular
from antsolve.solvers.joint.types import ETA

from . import assess, geometry


def _cut(body):
    """At the midpoint of the turn, inspect the ring integral and two local values."""
    tube = body.surface
    turn = np.flatnonzero(np.any(tube.curvature, axis=1))
    i = turn[len(turn) // 2]
    u = 0.5 if len(turn) % 2 else 0.0
    mean = circular.current(body, i, u).item()
    # At this turn phi=0 faces the center of curvature. Its axial Fourier
    # components are linear between joints except for the integrated mean.
    p = 2 * tube.m + 1
    endpoints = body.j[: (tube.panels - 1) * p].numpy().reshape(-1, p)
    cosine = (1 - u) * endpoints[i - 1, 1::2] + u * endpoints[i, 1::2]
    return mean, mean + cosine.sum(), mean + cosine @ (-1) ** np.arange(1, tube.m + 1)


def _parts(name, unit, z):
    return {f"{name}_real_{unit}": z.real, f"{name}_imag_{unit}": z.imag}


def run(level, m):
    port = geometry.bend(level, m=m)
    system = DefaultSolver().prepare_surfaces(port, frequency_hz=299_792_458, order=12)
    tx = system.solve()
    z = tx.impedance.item()
    row = dict(
        level=level,
        m=m,
        unknowns=system.unknowns,
        residual=tx.relative_residual,
        r_ohm=z.real,
        x_ohm=z.imag,
        accepted_w=tx.accepted_power.item(),
        radiated_w=tx.radiated_power(order=12).item(),
    )
    c = sqrt(0.5)
    broadside, diagonal = tx.far_field([[0, 1, 0], [c, 0, c]]).numpy()
    far = (-broadside[2], -broadside[0], c * (diagonal[0] - diagonal[2]), diagonal[1])
    for name, value in zip(assess.FIELDS, far, strict=True):
        row.update(_parts(name, "v", value))
    for name, value in zip(assess.CURRENTS, _cut(tx.currents[0]), strict=True):
        row.update(_parts(name, "a", value))
    # Illuminate in the reverse direction with E = e_theta + 0.6j e_phi.
    rx = system.solve(voltage=0.0, incident=([0, 1, 0], [-0.6j, 0, -1]))
    row.update(_parts("receive", "v", -1j * tx.k * ETA / (4 * pi) * rx.current.item()))
    return row


def main():
    writer = None
    for case in assess.CASES:
        row = run(*case)
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
        sys.stdout.flush()
        print(next(assess.compare([row])), file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
