"""Check inward energy and quantify the apparent heat of a lossless block."""

from csv import DictWriter
from math import sqrt
import sys

import torch

from antsolve.solvers.joint import coupling, mesh, power, solid
from antsolve.solvers.joint.types import Currents

CENTER = (0.5, 0.5, 0.0)
HALF = 0.9
K = 1.0


def sheet():
    square = mesh.surface(
        [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)],
        [(0, 1, 2), (0, 2, 3)],
    )
    offset = torch.tensor([0.0, 0.0, -1.8], dtype=torch.float64)
    return Currents(square, offset, torch.tensor([1 + 2j], dtype=torch.complex128))


def measurements():
    antenna = sheet()
    # Change only the mutual integration in the last two controls.
    for n, order in ((1, 6), (2, 6), (3, 6), (3, 8), (3, 10)):
        cube = solid.cube(CENTER, 0.7, n)
        block = coupling.mutual(
            cube, antenna.surface, K, -antenna.shift.numpy(), dielectric=True, order=order
        )
        incident = -torch.from_numpy(block) @ antenna.j
        for loss in (0.0, 0.2):
            operator = solid.matrix(cube, K, 2 - 1j * loss)
            u = torch.linalg.solve(torch.from_numpy(operator), incident)
            j, m = u.chunk(2)
            body = Currents(cube, torch.zeros(3, dtype=torch.float64), j, m)
            sources = antenna, body
            estimate = power.absorbed(sources, K, incident=incident)
            leakage = None
            if loss == 0:
                s = sqrt(2)
                equivalent = Currents(cube, body.shift, j, s * m)
                leakage = float(power.radiated((equivalent,), K * s)) / s
            yield dict(
                divisions=n,
                triangles=len(cube.triangles),
                mutual_order=order,
                loss=loss,
                extinction_W=float(torch.vdot(u, incident).real / 2),
                scattered_W=float(power.radiated((body,), K)),
                residual_W=float(estimate),
                leakage_W=leakage,
                inward14_W=float(power.flux(sources, K, CENTER, HALF, order=14)),
                inward18_W=float(power.flux(sources, K, CENTER, HALF, order=18)),
                omitted_source_W=float(power.flux((body,), K, CENTER, HALF, order=14)),
            )


if __name__ == "__main__":
    rows = list(measurements())
    out = DictWriter(sys.stdout, list(rows[0]), lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
