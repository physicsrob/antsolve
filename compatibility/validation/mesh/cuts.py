"""Move the dipole box cuts and account for the added conductor surface."""

import csv
from dataclasses import replace
import sys

import numpy as np

from antsolve.kernels import NEC2, Plan

from ..local_power import gaussian
from .evaluate import far
from .fixtures import cases
from .regions import outward, samples
from .subdivision import refined

INNER, OUTER = 0.030, 0.040  # cube half sides in metres


def strips(order):
    """Area vectors point from metal into air on both cylindrical strips."""
    (wire,) = cases()["half"].wires
    # Both arms have one segment boundary between the cuts on all three meshes.
    boundary = 1.5 * (wire.b[2] - wire.a[2]) / wire.n
    z, weights = np.hstack([gaussian(order, INNER, boundary), gaussian(order, boundary, OUTER)])
    points = np.zeros((2 * len(z), 3))
    points[:, 0] = wire.radius
    points[:, 2] = np.concatenate((z, -z))
    # The isolated axial filament is rotationally symmetric. Integrate each
    # ring exactly in angle using the value on its +x meridian.
    area = np.zeros_like(points)
    area[:, 0] = 2 * np.pi * wire.radius * np.tile(weights, 2)
    return points, area


def measurements(group):
    plan = Plan(refined("half", selected=() if group == 0 else (group,)))
    g = plan.geometry()
    abc = plan.solve(g)[-1]
    (i,) = plan.feeds
    accepted = 0.5 * (abc[0][i] + abc[2][i]).real.item()  # real 1 V peak
    _, radiated = far(plan, g, abc, 24)
    # Only re-evaluate the fields. Keep currents, feed work and far power fixed.
    tight = Plan(plan.m, profile=replace(NEC2, romberg_tolerance=1e-8))
    for operator in (plan, tight):
        for order in (8, 16):
            inner, outer = (
                outward(operator, g, abc, samples("half", False, order, half_side=w))
                for w in (INNER, OUTER)
            )
            strip = outward(operator, g, abc, strips(order))
            yield (
                group,
                operator.profile.romberg_tolerance,
                order,
                accepted,
                radiated,
                inner - accepted,
                outer - accepted,
                strip,
                outer - inner - strip,
            )


def main():
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        "group romberg_tolerance order accepted_W far_W residual30_W residual40_W "
        "strip_W closure_W".split()
    )
    for group in (0, 9, 10):
        for row in measurements(group):
            if not np.isfinite(row).all():
                raise ValueError((group, row))
            writer.writerow([f"{v:.12g}" for v in row])


if __name__ == "__main__":
    main()
