"""The contacting PTFE/HiK specimen of Tulyathan's Figures 3-5(a,b)."""

import argparse
import csv
import sys

from ..roundloops.model import BLOCK, C, INCH, SOLVER_C, SETTINGS, Mesh, square
from ..roundloops.run import crossing
from ..roundloops.samples import dots, probe

LAYERS = (2.1, 10.0)
SIZE = tuple(d * INCH for d in (2.36, 1.02, 2.60))
MESHES = {k: SETTINGS[k].mesh for k in ("main", "fine", "axial", "angular", "order")}
MESHES.update(coarse=Mesh(level=2), reversed=Mesh())


def solve(variant, role, x):
    from antsolve import DefaultSolver
    from antsolve.solvers.joint import LayeredBox

    mesh = MESHES[variant]
    d = mesh.level
    block = LayeredBox((0, 0, 0), SIZE, (2 * d, d, 2 * d), axis=0, interfaces=(0.0,))
    answer = DefaultSolver().solve_surfaces(
        square(BLOCK, mesh),
        frequency_hz=SOLVER_C * x / BLOCK.perimeter,
        solid=block,
        epsilon_r=LAYERS[::-1] if variant == "reversed" else LAYERS,
        order=mesh.order,
        mutual_order=mesh.mutual,
    )
    y = 1000 * answer.current.item()
    return dict(
        variant=variant,
        role=role,
        x=x,
        MHz=C * x / BLOCK.perimeter / 1e6,
        G_mS=y.real,
        B_mS=y.imag,
        accepted_mW=1000 * answer.accepted_power.item(),
        radiated8_mW=1000 * answer.radiated_power(order=8).item(),
        radiated_mW=1000 * answer.radiated_power(order=12).item(),
        residual=answer.relative_residual,
    )


def calculate(variant, task):
    if task == "probe":
        yield solve(variant, "G", probe("split"))
    elif task == "points":
        for role, x, _ in dots("split"):
            yield solve(variant, role, x)
    elif task == "zero":
        yield from crossing(lambda role, x: solve(variant, role, x), (1.0, 1.045))
    else:
        raise ValueError(f"no calculation for {task}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("runs", nargs="+", help="variant/task (main/zero or fine/probe)")
    out = None
    for run in p.parse_args().runs:
        for row in calculate(*run.split("/")):
            if out is None:
                out = csv.DictWriter(sys.stdout, list(row), lineterminator="\n")
                out.writeheader()
            out.writerow(row)
            sys.stdout.flush()


if __name__ == "__main__":
    main()
