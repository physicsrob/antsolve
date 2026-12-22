"""Repeat eligible Ohio State readings with the general assembly jacket model."""

from argparse import ArgumentParser
from math import pi, sqrt

from ..paired.native import emit, rows
from .engines import C, LAB
from .rods import OSU, SLEEVE, WIRE

GRIDS = ("standard", "fine", "edge")
EPS = 2.3
# Freeze the original 29-point selection. The extension above this
# limit is checked separately in experiments/sleeve/periodic.
MAX_MHZ = 0.05 * C / (2 * pi * SLEEVE * sqrt(EPS))


def samples(grid):
    import torch
    from antsolve import DefaultSolver
    from antsolve.solvers.joint import Jacket
    from experiments.sleeve.axial.routed import MESHES, make_port

    torch.set_num_threads(1)
    panels, drive, order = MESHES[grid]
    port = make_port(OSU, 0.002, WIRE, panels, drive)
    solver = DefaultSolver()

    def admittance(f):
        with torch.no_grad():
            answer = solver.solve_surfaces(
                port, frequency_hz=f * 1e6, order=order, jacket=Jacket(SLEEVE, EPS)
            )
        return 1000 / answer.impedance.item()

    def record(f, symbol, value):
        return dict(
            mesh=grid,
            MHz=f,
            component=symbol,
            G_mS=value.real if value is not None else "",
            B_mS=value.imag if value is not None else "",
        )

    for dot in rows(LAB / "eight/ordinates.csv"):
        f = C * float(dot["x"]) / OSU
        yield record(f, dot["component"], admittance(f) if f <= MAX_MHZ else None)

    # Secant steps on the first descending B zero. Save the final direct residual.
    f0, f1 = 620.0, 625.0
    b0, b1 = admittance(f0).imag, admittance(f1).imag
    if not b0 > 0 > b1:
        raise ValueError((grid, b0, b1))
    for _ in range(5):
        f = f1 - b1 * (f1 - f0) / (b1 - b0)
        if not 620 < f < 625:
            raise ValueError((grid, f))
        y = admittance(f)
        if abs(y.imag) < 1e-6:
            yield record(f, "zero", y)
            return
        f0, b0, f1, b1 = f1, b1, f, y.imag
    raise ValueError("susceptance residual too large")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mesh", choices=GRIDS)
    emit(samples(parser.parse_args().mesh))
