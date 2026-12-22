"""Repeat the straight-tube controls using the routed surface system."""

import csv
from argparse import ArgumentParser
from pathlib import Path

import torch

import antsolve
from antsolve import DefaultSolver
from antsolve.solvers.joint import Jacket, TubePath, round_dipole

from .study import CASES, EPS, HERE

# Panels per half of each arm, span panels, integration order.
# The standard grid instead uses round_dipole's 24 panels per entire arm.
MESHES = {
    "standard": (None, 3, 10),
    "coarse": (12, 4, 10),
    "fine": (24, 8, 10),
    "order": (24, 8, 14),
    "edge": (40, 24, 10),
    "close": (64, 40, 12),
}


def make_port(length, span, radius, panels, parts):
    start, end = (0, 0, -length / 2), (0, 0, length / 2)
    if panels is None:
        return round_dipole(start, end, radius, span, arm=24, parts=parts, m=0)
    # At both rims the current vanishes. At both feed edges the
    # impressed field jumps. Grade toward all four stations.
    run = (length - span) / 4
    path = TubePath(start, (0, 0, 1))
    path.line(run, panels, grading=3).line(run, panels, grading=-3)
    path.line(span, parts, drive=True)
    path.line(run, panels, grading=3).line(run, panels, grading=-3)
    return path.port(radius, m=0)


def evaluate(name, grid):
    length, span, hz, radius, outer = CASES[name]
    panels, parts, order = MESHES[grid]
    port = make_port(length, span, radius, panels, parts)
    system = DefaultSolver().prepare_surfaces(port, frequency_hz=hz, order=order)
    for case, eps in EPS.items():
        jacket, slope = None, 0j
        if eps is not None:
            real = torch.tensor(eps.real, dtype=torch.float64, requires_grad=True)
            jacket = Jacket(outer, real + 1j * eps.imag)
        state = system.solve(jacket=jacket)
        if jacket is not None:
            (dr,) = torch.autograd.grad(state.impedance.real, real, retain_graph=True)
            (dx,) = torch.autograd.grad(state.impedance.imag, real)
            slope = complex(dr.item(), dx.item())
        z = state.impedance.item()
        heat = state.jacket_losses[0].item()
        accepted = state.accepted_power.item()
        radiation = state.radiated_power(order=10).item()
        far = state.far_field([[1, 0, 0]])[0, 2].item()
        print(
            name,
            grid,
            case,
            f"Z {z:.7f} Ω, heat {heat * 1e6:.7f} µW, "
            f"balance {(radiation + heat) / accepted - 1:.2g}",
            flush=True,
        )
        yield dict(
            grid=grid,
            case=case,
            panels=port.surface.panels,
            parts=parts,
            order=order,
            smallest_m=min(port.surface.length),
            residual=state.relative_residual,
            R=z.real,
            X=z.imag,
            accepted_W=accepted,
            heat_W=heat,
            radiated_W=radiation,
            Fz_re=far.real,
            Fz_im=far.imag,
            slope_re=slope.real,
            slope_im=slope.imag,
        )


def generate(name, path):
    path.mkdir(exist_ok=True, parents=True)
    with (path / f"routed_{name}.csv").open("w", newline="") as stream:
        out = None
        for grid in MESHES:
            if grid == "close" and name != "wide":
                continue
            for row in evaluate(name, grid):
                if out is None:
                    out = csv.DictWriter(stream, fieldnames=row.keys(), lineterminator="\n")
                    out.writeheader()
                out.writerow(row)
                stream.flush()


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("name", choices=CASES, nargs="+")
    parser.add_argument("--out", type=Path, default=HERE)
    args = parser.parse_args()
    print("Using", antsolve.__file__, flush=True)
    torch.set_num_threads(1)
    for name in args.name:
        generate(name, args.out)
