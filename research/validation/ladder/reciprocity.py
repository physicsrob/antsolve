"""Swap an ideal feed with a distributed test field spanning two guide panels."""

import csv

import numpy as np

from antsolve.solvers.joint import Port
from antsolve.solvers.joint.feeder import pair_currents

# Each of the two central panels covers 1.26 m on each leg, meeting at z=8 m.
HALF = 1.26
MIDDLE = 8.0
TESTS = ("short_equal", "mirror_offset")


def monitor(tube):
    """Half the voltage on each leg, pointed up in world coordinates."""
    centers = tube.origin[:, 2] + 0.5 * tube.length * tube.tangent[:, 2]
    active = abs(centers - MIDDLE) < HALF
    seams = np.sort(np.abs(centers[active] - MIDDLE))
    if (
        active.sum() != 4
        or not np.allclose(seams, HALF / 2)
        or not np.allclose(tube.length[active], HALF)
    ):
        raise ValueError("this monitor needs the two central panels on both guide legs")
    return Port(tube, active * tube.tangent[:, 2] / (4 * HALF))


def record(out, case, state, tx, rx):
    """Compare two exact panel integrals with the transposed transfer admittance."""
    h = HALF / np.sqrt(3)
    cuts = MIDDLE + 0.5 * np.array([-HALF - h, -HALF + h, HALF - h, HALF + h])
    value = pair_currents(tx, (0, 18), (0, 8), cuts, direction=(0, 0, 1))
    row = dict(
        case=case,
        state=state,
        average_A=value.common.mean().item(),
        forward_A=tx.current[1].item(),
        reverse_A=rx.current[0].item(),
    )
    with (out / f"transfer_{case}_{state}.csv").open("x", newline="") as file:
        writer = csv.DictWriter(file, list(row), lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)
