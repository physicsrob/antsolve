"""Move the entire problem together and look for changes in the answer."""

import argparse
import csv
from pathlib import Path
import sys

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.solvers.joint import Port, dipole, sheet, sphere, surface
from antsolve.solvers.joint import solid
from antsolve.solvers.joint.types import K_PER_HZ

HZ = 300_000_000
EPS = 2.2 - 0.3j
AXIS = np.array([1.0, 2.0, -2.0]) / 3
ROTATE = 2 * np.outer(AXIS, AXIS) - np.eye(3)
SHIFT = np.array([0.11, -0.07, 0.15])
RAYS = np.array([[2.0, -1.0, 2.0], [-2.0, 2.0, 1.0]]) / 3
POSITIONS = np.array([[0.2, 0.2, 0.21], [-0.16, -0.12, 0.017]])


def move(mesh, rot, shift, *, closed=False):
    return surface(mesh.points @ rot.T + shift, mesh.triangles, closed=closed)


def observe(ball, rot, shift, swap=False):
    """Transform the mesh, voltage drive, displacement, directions and test points together."""
    driven = dipole((0, 0, -0.25), (0, 0, 0.25), 0.002, 0.03, around=4)
    port = Port(move(driven.surface, rot, shift), driven.drive @ rot.T)
    a = sheet((-0.27, 0.0, 0.03), 0.35, 3)
    b = sheet((0.19, 0.03, 0.0), 0.23, 2)
    plates = tuple(move(s, rot, shift) for s in ((b, a) if swap else (a, b)))
    dx = torch.tensor(0.002, dtype=torch.float64, requires_grad=True)
    motion = dx * torch.tensor(rot[:, 0], dtype=torch.float64)
    solution = DefaultSolver().solve_surfaces(
        port,
        frequency_hz=HZ,
        sheets=plates,
        solid=move(ball, rot, shift, closed=True),
        shifts=[(0, 0, 0)] * 3 + [motion],
        epsilon_r=EPS,
    )
    # Express the field in the original frame, undoing its outgoing phase shift.
    basis = torch.tensor(rot, dtype=torch.complex128)
    phase = torch.tensor(np.exp(-1j * solution.k * ((RAYS @ rot.T) @ shift)))
    far = (solution.far_field(RAYS @ rot.T) @ basis) * phase[:, None]
    z = solution.impedance
    heat = solution.absorbed_power(order=12)
    # A scalar probe with contributions from three differentiable paths.
    probe = z.imag + 30 * far[0, 1].real + 1e6 * heat
    (slope,) = torch.autograd.grad(probe, dx)
    with torch.no_grad():
        electric, magnetic = solution.near_field(POSITIONS @ rot.T + shift)
        radiation = solution.radiated_power(order=12)
    return dict(
        impedance=z.detach(),
        far=far.detach(),
        heat=heat.detach(),
        radiation=radiation,
        slope=slope,
        electric=electric @ basis,
        magnetic=magnetic @ basis,
    )


def records():
    ball = sphere((0.068, 0.011, 0.103), 0.036, 1, match_volume=True)
    moved = move(ball, ROTATE, SHIFT, closed=True)
    k = HZ * K_PER_HZ
    reference = solid.matrix(ball, k, EPS, order=36)
    for order in (4, 6, 8, 12, 24):
        first = solid.matrix(ball, k, EPS, order=order)
        second = solid.matrix(moved, k, EPS, order=order)
        yield "matrix", order, abs(second - first).max() / abs(first).max()
        yield "refinement", order, abs(first - reference).max() / abs(reference).max()

    origin = observe(ball, np.eye(3), np.zeros(3))
    for name, other in (
        ("reorder", observe(ball, np.eye(3), np.zeros(3), True)),
        ("rigid", observe(ball, ROTATE, SHIFT)),
    ):
        for key, value in origin.items():
            yield name, key, ((other[key] - value).norm() / value.norm()).item()


def write(stream, rows):
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(("test", "quantity_or_order", "relative"))
    writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    torch.set_num_threads(1)
    rows = list(records())
    if args.out:
        with args.out.open("w", newline="") as file:
            write(file, rows)
    else:
        write(sys.stdout, rows)
    if any(not 0 <= err < 1e-7 for name, _, err in rows if name != "refinement"):
        raise SystemExit("rigid motion or sheet order changed the solution")
