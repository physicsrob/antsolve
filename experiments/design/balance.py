"""Free-space power checks at the two frozen geometries on each design mesh."""

import csv
from dataclasses import replace
import math
import sys

import torch

from .diagnostics import power_balance
from .problems import PROBLEMS
from .rebuild import MESHES, VARIABLES, training


@torch.no_grad()
def measurements():
    tasks = {p.name: p for p in PROBLEMS}
    for name, path in training():
        p = tasks[name]
        if p.variables != VARIABLES[name]:
            raise ValueError("coordinate order changed")
        if name == "doublet":
            # Keep the geometry chosen over GN 0. Solve anew in free space.
            p = replace(p, name="doublet_free_space", ground=None)
        (winner,) = (t for t in path if t.selected)
        for k, parts in MESHES:
            mesh = p.mesh(k, parts)
            for t in (path[0], winner):
                score, s = p.evaluate(t.values, mesh)
                b = power_balance(s, orders=(24, 48))
                metric = score
                if name == "doublet":
                    az, el = p.direction
                    metric = s.gain(azimuth_deg=az, elevation_deg=el)
                columns = (
                    s.frequency_hz / 1e6,
                    metric,
                    b.accepted_w,
                    b.coarse_far_w,
                    b.far_w,
                    b.residual_w,
                    b.residual_w / b.accepted_w,
                    b.quadrature_change_w,
                )
                for values in zip(*(x.flatten().tolist() for x in columns), strict=True):
                    if not all(map(math.isfinite, values)):
                        raise ArithmeticError("nonfinite power check")
                    yield p.name, t.step, k, parts, score.item(), *values


def main():
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        (
            "problem step factor drive_parts score MHz metric accepted_W far24_W far48_W "
            "residual_W residual_fraction quadrature_change_W"
        ).split()
    )
    for row in measurements():
        out.writerow(f"{v:.13g}" if isinstance(v, float) else v for v in row)


if __name__ == "__main__":
    main()
