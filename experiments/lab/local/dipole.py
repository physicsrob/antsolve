"""Axisymmetric control across different panel length to radius ratios."""

from argparse import ArgumentParser
from dataclasses import asdict
from pathlib import Path

import numpy as np

from experiments.assembly.records import save
from experiments.field.local.integrate import measure
from experiments.field.local.trace import Trace
from antsolve import DefaultSolver
from antsolve.solvers.joint import round_dipole


def controls():
    for width in (2.5, 10, 50, 250, 1260):
        port = round_dipole(
            (0, 0, -0.5), (0, 0, 0.5), 0.12 / width, 0.04, m=0, arm=4, parts=1, grading=1
        )
        state = DefaultSolver().solve_surfaces(port, frequency_hz=145e6, order=6)
        trace = Trace(state.currents, state.k, 0)
        direct = {}
        for n in (48, 76):
            # A cubic change of variable on each half-panel, no peak model.
            a, h, _, _ = measure(trace, np.array([1]), n=n, angles=1, subtract=False)
            direct[f"direct{n}_v_m"] = np.sqrt(a[0] + h[0])
        for rings in (2, 4):
            result = state.pec_residual(1, rings=rings, angles=2)
            yield dict(width=width, rings=rings, **direct, **asdict(result))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    save(parser.parse_args().output, list(controls()))
