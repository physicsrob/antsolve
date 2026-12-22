"""Solve the original tilted-wire challenge with unrestricted currents on both bodies."""

import csv
from math import sqrt
import sys

import torch
from torch.autograd import forward_ad

from antsolve import DefaultSolver
from antsolve.solvers.joint import dipole, sheet, surface

from ...physics.offset_line.mesh import ALONG, CENTER, GAP, Grid

SIGHT = torch.tensor([[2, -1, 2]], dtype=torch.float64) / 3
POL = torch.tensor([[-4, 2, 5], [1, 2, 0]], dtype=torch.complex128)
POL = POL / torch.tensor([[3 * sqrt(5)], [sqrt(5)]], dtype=torch.float64)
FREQUENCY = 299_792_458
KEYS = ("Z", "P", "Q", "dZ", "dP", "dQ")


def antenna(level, around):
    return dipole(
        CENTER - ALONG / 4, CENTER + ALONG / 4, 0.001, 0.5 / 21, level=level, around=around
    )


def reflector(grid):
    data = grid.mesh()
    return surface(data.points, data.triangles)


def prepare(port, plate, *, order=12, mutual_order=6, modes=None):
    return DefaultSolver().prepare_surfaces(
        port,
        frequency_hz=FREQUENCY,
        sheets=[plate],
        order=order,
        mutual_order=mutual_order,
        modes=modes,
        limit_bytes=5 * 2**30,
    )


def evaluate(system, displacement):
    answer = system.solve(shifts=((0, 0, 0), (-displacement, 0, 0)))
    far = answer.far_field(SIGHT)[0]
    p, q = POL @ far
    return answer, torch.stack((answer.impedance, p, q))


def prediction(system):
    # Keep the dipole fixed at the original offset. Translate only the plate.
    # The field derivative includes the change in its radiation phase.
    with forward_ad.dual_level():
        d = torch.tensor(0.0, dtype=torch.float64)
        answer, observables = evaluate(system, forward_ad.make_dual(d, torch.ones_like(d)))
        primal, slope = forward_ad.unpack_dual(observables)
        if slope is None:
            raise AssertionError("missing displacement derivative")
    feed = answer.accepted_power.item()
    outgoing = answer.radiated_power(order=12).item()
    if abs(outgoing / feed - 1) > 0.001:
        raise AssertionError(f"check radiation {outgoing} and feed {feed}")
    return primal, slope, feed, outgoing


def centered(system, h):
    return (evaluate(system, h)[1] - evaluate(system, -h)[1]) / (2 * h)


def record(tag, values, slope, feed, outgoing, last):
    row = dict(case=tag)
    for key, value in zip(KEYS, torch.cat((values, slope)).tolist(), strict=True):
        row[key + "_re"] = value.real
        row[key + "_im"] = value.imag
    row.update(feed_W=feed, radiated_W=outgoing, last=int(last))
    return row


def smoke():
    system = prepare(antenna(1, 3), sheet((-GAP, 0, 0), 0.5, 3), order=8, mutual_order=5)
    values, slope, feed, outgoing = prediction(system)
    errs = []
    for step in (0.0002, 0.0001):
        err = abs(centered(system, step) / slope - 1)
        errs.append(err.max().item())
    print("small forward-mode check", values, slope, errs, feed, outgoing)
    if not errs[1] < 0.001:
        raise AssertionError("compare finite displacement steps")


def cases():
    common = Grid()
    return {
        "prediction": (3, 12, common),
        "axial": (2, 12, common),
        "polygon": (3, 8, common),
        "across": (3, 12, Grid(across=3)),
        "rim": (3, 12, Grid(rim=False)),
    }


def rows(name, verify_steps=False):
    level, around, grid = cases()[name]
    system = prepare(antenna(level, around), reflector(grid), order=10, mutual_order=5)
    print(name, system.unknowns, "edge currents", file=sys.stderr, flush=True)
    values, slope, feed, outgoing = prediction(system)
    yield record(name, values, slope, feed, outgoing, name != "prediction")
    if verify_steps:
        for um in (200, 100):
            fd = centered(system, 1e-6 * um)
            yield record(f"fd_{um}um", values, fd, feed, outgoing, um == 100)


def main():
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--case", choices=cases(), action="append", dest="names")
    p.add_argument("--no-steps", action="store_true")
    p.add_argument("--smoke", action="store_true")
    args = p.parse_args()
    if args.smoke:
        smoke()
        return
    output = None
    for name in args.names or cases():
        for row in rows(name, name == "prediction" and not args.no_steps):
            if output is None:
                output = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator="\n")
                output.writeheader()
            output.writerow(row)
            sys.stdout.flush()


if __name__ == "__main__":
    main()
