"""Predict the wall response with Antsolve before opening the volume comparison."""

from argparse import ArgumentParser
from dataclasses import dataclass, replace
from math import pi
from pathlib import Path
from time import monotonic

import torch
from torch.autograd import forward_ad as ad

from examples.feeder_clearance import doublet
from examples.feeder_wall import EPS, panel
from antsolve import DefaultSolver
from antsolve.solvers.joint.types import ETA
from ..assembly.records import N, P, Q, ZERO, cache, complex_columns, far, save


@dataclass(frozen=True)
class Grid:
    nx: int
    ny: int
    nz: int
    level: int = 1
    m: int = 1
    order: int = 8
    mutual: int = 6
    centered: bool = False

    def wall(self):
        return panel((self.nx, self.ny, self.nz), centered=self.centered)

    def system(self, *, ground=None, ground_order=10):
        return DefaultSolver().prepare_surfaces(
            doublet(self.level, m=self.m),
            frequency_hz=7.1e6,
            solid=self.wall(),
            ground=ground,
            ground_order=ground_order,
            order=self.order,
            mutual_order=self.mutual,
            limit_bytes=8 * 2**30,
        )


FIRST = Grid(4, 1, 8)
GRIDS = {
    "first": FIRST,
    "medium": Grid(6, 1, 12),
    "long": Grid(8, 1, 16),
    "thick": Grid(6, 2, 12),
    "dense": Grid(8, 2, 16),
    "wire": replace(FIRST, level=2, m=2),
    "order": replace(FIRST, order=12, mutual=9),
    "fine": Grid(8, 1, 16, 2, 2, 10, 7),
    "center": Grid(6, 1, 12, centered=True),
    "center8": Grid(8, 1, 16, centered=True),
    "center10": Grid(10, 1, 16, centered=True),
    "center_y": Grid(8, 2, 16, centered=True),
    "center_z": Grid(8, 1, 20, centered=True),
    "center_q": Grid(8, 1, 16, order=12, mutual=9, centered=True),
    "center_level": Grid(8, 1, 16, level=2, centered=True),
    "center_m": Grid(8, 1, 16, m=2, centered=True),
    "refine": Grid(10, 1, 20, 2, 1, 10, 7, True),
    "center_wire": Grid(8, 1, 16, 2, 2, 10, 7, True),
}


def derivative(model, eps, *, translate):
    """Propagate one displacement or material differential through all currents."""
    with ad.dual_level():
        x = ad.make_dual(torch.zeros((), dtype=torch.float64), torch.ones((), dtype=torch.float64))
        if translate:
            result = model.solve(epsilon_r=eps, shifts=(ZERO, (0, x, 0)))
        else:
            result = model.solve(epsilon_r=eps + x)
        dz = ad.unpack_dual(result.impedance).tangent
        if dz is None:
            raise ArithmeticError("missing wall derivative")
        return result, dz.item()


def columns(label, model):
    start = monotonic()
    print(label, model.unknowns, "unknowns", flush=True)
    bare = model.without_solid().solve()
    print(f"  bare {bare.impedance.item():.7f} Ω in {monotonic() - start:.1f} s", flush=True)
    loaded, slope = derivative(model, EPS, translate=True)
    delta = loaded.impedance - bare.impedance
    heat, radiation = loaded.absorbed_power(), loaded.radiated_power()
    accepted = loaded.accepted_power
    balance = (radiation + heat - accepted) / accepted
    print(
        f"  loaded ΔZ {delta.item():.8f} Ω, dZ/dy {slope:.7f} Ω/m, "
        f"heat {heat.item() * 1e6:.5g} µW, balance {balance.item():.3g} in {monotonic() - start:.1f} s",
        flush=True,
    )
    transparent, born = derivative(model, 1, translate=False)
    residual = transparent.impedance - bare.impedance
    print(
        f"  air ΔZ {residual.item():.7f} Ω, Born {born:.7f} Ω in {monotonic() - start:.1f} s",
        flush=True,
    )
    return record(label, model, bare, loaded, transparent, slope, born, radiation, heat)


def record(label, model, bare, loaded, transparent, slope, born, radiation, heat):
    baseline = far(bare)
    delta = loaded.impedance - bare.impedance
    change = far(loaded) - baseline
    accepted = loaded.accepted_power
    balance = (radiation + heat - accepted) / accepted
    residual = transparent.impedance - bare.impedance
    defect = far(transparent) - baseline
    return dict(
        refinement=label,
        unknowns=model.unknowns,
        **complex_columns("air_Z", bare.impedance),
        **complex_columns("air_P", baseline[0]),
        **complex_columns("air_Q", baseline[1]),
        **complex_columns("dZ", delta),
        **complex_columns("dP", change[0]),
        **complex_columns("dQ", change[1]),
        **complex_columns("dy_Z", slope),
        **complex_columns("vacuum_Z", residual),
        **complex_columns("vacuum_P", defect[0]),
        **complex_columns("vacuum_Q", defect[1]),
        **complex_columns("born_Z", born),
        feed_W=accepted.item(),
        radiated_W=radiation.item(),
        heat_W=heat.item(),
        vacuum_heat_W=transparent.absorbed_power().item(),
        imbalance=balance.item(),
        residual=loaded.relative_residual,
    )


def controls(model, row):
    n = {
        key: complex(row[key + "_re"], row[key + "_im"])
        for key in ("air_Z", "air_P", "air_Q", "dZ", "dP", "dQ", "dy_Z", "born_Z")
    }
    step = 1e-4
    plus, minus = [
        model.solve(epsilon_r=EPS, shifts=(ZERO, (0, sign * step, 0))).impedance.item()
        for sign in (1, -1)
    ]
    slope = (plus - minus) / (2 * step)
    plus, minus = [model.solve(epsilon_r=1 + sign * step).impedance.item() for sign in (1, -1)]
    born = (plus - minus) / (2 * step)
    errors = dict(
        **complex_columns("dy_Z", slope),
        **complex_columns("born_Z", born),
        slope_error=abs(slope / n["dy_Z"] - 1),
        born_error=abs(born / n["born_Z"] - 1),
    )
    for name, pol in (("P", P), ("Q", Q)):
        rx = model.solve(epsilon_r=EPS, voltage=0, incident=(N, pol))
        value = (-1j * rx.k * ETA / (4 * pi)) * rx.current.item()
        errors.update(complex_columns("receive_" + name, value))
        errors["reciprocity_" + name] = abs(value - n["air_" + name] - n["d" + name])
    print("controls", errors, flush=True)
    return errors


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("labels", choices=GRIDS, nargs="+")
    cli.add_argument("--cache", type=Path)
    cli.add_argument("--out", type=Path, default=Path(__file__).with_name("panel"))
    cli.add_argument("--controls", action="store_true")
    args = cli.parse_args()
    torch.set_num_threads(1)
    with cache(args.cache):
        for label in args.labels:
            model = GRIDS[label].system()
            row = columns(label, model)
            save(args.out / (label + ".csv"), [row])
            if args.controls:
                save(args.out / (label + "_controls.csv"), [controls(model, row)])
            del model


if __name__ == "__main__":
    main()
