"""Retest the two cylinders used in development at six mesh resolutions."""

from argparse import ArgumentParser

import torch

from experiments.galerkin import compare, meshes
from experiments.solvers.validation.controls import collect, write
from antsolve import DefaultSolver, NEC2
from .band import driven, errors, model, observables


def cases():
    reference = compare.references()
    for pair in (False, True):
        ref = dict(reference["pair" if pair else "single", meshes.F0])
        if pair:
            for angle, component in ((90, "phi"), (45, "theta")):
                for col in ("real", "imag"):
                    ref[f"e{angle}_{col}_v"] = ref[f"e{angle}_{component}_{col}_v"]
        for n, p in ((10, 1), (20, 2), (40, 4), (64, 6), (96, 9), (128, 12)):
            yield 10 if pair else 0, n, p, ref


@torch.no_grad()
def measure(case):
    gap, n, p, ref = case
    m = model(meshes.F0, gap, n, p)
    rows = []
    for solver in (NEC2(), DefaultSolver()):
        read = observables(driven(solver, m), bool(gap))
        rows.append(
            dict(
                hz=meshes.F0,
                gap_mm=gap,
                arm=n,
                drive=p,
                solver=solver.name,
                **read,
                **errors(read, ref),
            )
        )
    return rows


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    write(collect(measure, cases(), parser.parse_args().jobs))
