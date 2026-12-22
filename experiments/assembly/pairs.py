"""Resolve the angular current around a close pair and test every terminal drive."""

from argparse import ArgumentParser
from dataclasses import dataclass, replace
import json
from pathlib import Path
from time import monotonic

import torch
from torch.autograd import forward_ad as ad

from antsolve import DefaultSolver
from antsolve.solvers.joint import round_dipole

from .ports import pair
from .records import ZERO, cache, complex_columns, far, save

COPPER = 58e6
SPACING = {"control": 0.0022, "reserved": 0.00234, "copper": 0.0022}
DRIVES = {"equal": (1, 1), "opposite": (1, -1), "mixed": (1, -0.4 + 0.7j)}


@dataclass(frozen=True)
class Grid:
    arm: int = 16
    drive_panels: int = 4
    angular: int = 9
    order: int = 12
    mutual: int = 7


GRIDS = {
    "smoke": Grid(5, 2, 3, 8, 5),
    "fine": Grid(),
    "angular": replace(Grid(), angular=8),
    "axial": replace(Grid(), arm=12, drive_panels=3),
    "quadrature": replace(Grid(), order=10, mutual=6),
}


def prepare(d, g, copper=False):
    feeds = tuple(
        round_dipole(
            (x, 0, -0.02), (x, 0, 0.02), 0.001, 0.004, m=g.angular, arm=g.arm, parts=g.drive_panels
        )
        for x in (0, d)
    )
    return DefaultSolver().prepare_surfaces(
        feeds,
        frequency_hz=1.8e9,
        conductivity=(COPPER, COPPER) if copper else None,
        order=g.order,
        mutual_order=g.mutual,
    )


def measure(case, grid, path):
    t = monotonic()
    copper = case == "copper"
    d = SPACING[case]
    g = GRIDS[grid]
    system = prepare(d, g, copper)
    print(case, grid, system.unknowns, "coefficients", flush=True)
    voltages = ((1, 0), (0, 1), *DRIVES.values())
    with ad.dual_level():
        x = ad.make_dual(
            torch.tensor(0.0, dtype=torch.float64), torch.tensor(1.0, dtype=torch.float64)
        )
        states = system.solve_drives(voltages, shifts=(ZERO, (x, 0, 0)))
        currents = [ad.unpack_dual(s.current).tangent for s in states]
        heat = [ad.unpack_dual(s.conductor_losses).tangent for s in states]
        if any(t is None for t in currents) or (copper and any(t is None for t in heat)):
            raise ArithmeticError("lost a spacing derivative")
    print("solve and slope", round(monotonic() - t, 2), "s", flush=True)
    rows = []
    for name, state, di, dh in zip(DRIVES, states[2:], currents[2:], heat[2:], strict=True):
        fp, fq = far(state)
        rad = state.radiated_power(order=10).item()
        work = state.accepted_power.item()
        loss = state.conductor_losses.tolist()
        row = dict(
            case=case, grid=grid, drive=name, spacing_m=d, **vars(g), unknowns=system.unknowns
        )
        for j in range(2):
            row.update(complex_columns(f"I{j + 1}", state.current[j]))
            row.update(complex_columns(f"dI{j + 1}", di[j]))
            row[f"heat{j + 1}_w"] = loss[j]
            row[f"dheat{j + 1}_wm"] = dh[j].item() if copper else 0.0
        row.update(complex_columns("Fp", fp))
        row.update(complex_columns("Fq", fq))
        row.update(
            accepted_w=work,
            radiated_w=rad,
            imbalance=(rad + sum(loss) - work) / work,
            residual=state.relative_residual,
        )
        rows.append(row)
    save(path, rows)
    if grid in ("fine", "smoke"):
        report = pair.audit(states[:2], (COPPER, COPPER) if copper else None)
        weak = [complex(*p) for p in report["weak_voltage"]]
        # Rebuild the excitation after the unit solves, using normal scalar-drive calls.
        for name, v in (("weak", weak), ("mixture", DRIVES["mixed"])):
            report[name] = pair.check_mixture(report, system.solve(voltage=v))
        path.with_suffix(".json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
        print(
            "all drive, weak, mixture",
            report["pass"],
            report["weak"]["pass"],
            report["mixture"]["pass"],
        )
    print("total", round(monotonic() - t, 2), "s", flush=True)


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("case", choices=SPACING)
    p.add_argument("grid", choices=GRIDS)
    p.add_argument("path", type=Path)
    p.add_argument("--cache", type=Path)
    args = p.parse_args()
    with cache(args.cache):
        measure(args.case, args.grid, args.path)


if __name__ == "__main__":
    main()
