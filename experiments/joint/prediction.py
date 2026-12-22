"""Record the Antsolve surface predictions without loading the independent answers.

Use --mesh smoke for a small two-body/three-body check. Each other mesh
writes its own table. A final design check takes a displacement in mm on
the command line. The placement search itself lives in examples/place_block.py.
"""

from argparse import ArgumentParser
import csv
from dataclasses import dataclass
from math import pi, sqrt
from pathlib import Path
import runpy
import time

import torch
from torch.autograd import forward_ad as ad

from antsolve import DefaultSolver
from antsolve.solvers.joint import cube, dipole, sheet
from antsolve.solvers.joint.types import ETA

HERE = Path(__file__).resolve().parent
HZ = 299_792_458
DIRECTION = torch.tensor([2.0, -1.0, 2.0], dtype=torch.float64) / 3
P = torch.tensor([-4.0, 2.0, 5.0], dtype=torch.float64) / (3 * sqrt(5))
Q = torch.tensor([1.0, 2.0, 0.0], dtype=torch.float64) / sqrt(5)
CENTERS = {"nominal": (-0.075, 0.025, 0.155), "reserved": (-0.070, -0.045, -0.170)}
ZERO = (0.0, 0.0, 0.0)


@dataclass(frozen=True)
class Grid:
    level: int
    sides: int
    plate: int
    solid: int
    order: int = 12
    mutual: int = 6


GRIDS = {
    "smoke": Grid(1, 4, 4, 2, 8, 5),
    "metal": Grid(2, 8, 12, 6),
    "solid": Grid(2, 12, 16, 4),
    "fine": Grid(2, 12, 16, 6),
    "axial": Grid(3, 12, 16, 6),
}


def prepare(grid, center):
    port = dipole((0, 0, -0.25), (0, 0, 0.25), 0.001, 0.5 / 21, around=grid.sides, level=grid.level)
    plate = sheet((-0.15, 0.0, 0.0), 0.5, grid.plate)
    block = cube(center, 0.08, grid.solid)
    return DefaultSolver().prepare_surfaces(
        port,
        sheets=(plate,),
        solid=block,
        frequency_hz=HZ,
        order=grid.order,
        mutual_order=grid.mutual,
    )


def observe(solution):
    far = solution.far_field(DIRECTION[None])[0]
    return torch.stack((solution.impedance, (far * P).sum(), (far * Q).sum()))


def translated(center, dx):
    return (ZERO, ZERO, (center[0] + dx, center[1], center[2]))


def slopes(system, offset, eps, *, position):
    # Seed one real input. The entire complex output vector is available
    # from a single tangent solve. The phase of the moving surface is live.
    with ad.dual_level():
        d = ad.make_dual(
            torch.tensor(0.0, dtype=torch.float64), torch.tensor(1.0, dtype=torch.float64)
        )
        shifts = translated(offset, d if position else 0.0)
        sol = system.solve(shifts=shifts, epsilon_r=eps if position else eps + d)
        value, derivative = ad.unpack_dual(observe(sol))
        if derivative is None or not derivative.isfinite().all():
            raise ArithmeticError("lost a surface derivative")
        return value, derivative, sol


def write_complex(prefix, values):
    row = {}
    for key, v in zip(("Z", "P", "Q"), values, strict=True):
        row[prefix + key + "_re"] = v.item().real
        row[prefix + key + "_im"] = v.item().imag
    return row


def receive(system, offset, eps, tx):
    columns = {}
    for index, (key, pol) in enumerate((("p", P), ("q", Q)), 1):
        rx = system.solve(
            shifts=translated(offset, 0.0), epsilon_r=eps, voltage=0, incident=(DIRECTION, pol)
        )
        implied = -1j * rx.k * ETA * rx.current / (4 * pi)
        relative = abs(implied / tx[index] - 1).item()
        if relative > 1.0e-7:
            raise AssertionError(f"reception in {key} differs by {relative:g}")
        columns["receive_" + key] = relative
    return columns


def measure(label, grid, system, air, case, center, eps, *, extra=False):
    t = time.monotonic()
    offset = tuple(x - y for x, y in zip(center, CENTERS["nominal"], strict=True))
    value, dx, sol = slopes(system, offset, eps, position=True)
    other, deps, other_sol = slopes(system, offset, eps, position=False)
    torch.testing.assert_close(value, other, rtol=1.0e-10, atol=1.0e-12)
    feed = sol.accepted_power.item()
    radiated = sol.radiated_power(order=12).item()
    heat = sol.absorbed_power(order=10).item()
    result = dict(
        case=case,
        refinement=label,
        x_m=center[0],
        y_m=center[1],
        z_m=center[2],
        eps_re=eps.real,
        eps_im=eps.imag,
        level=grid.level,
        around=grid.sides,
        plate=grid.plate,
        divisions=grid.solid,
        edges=system.unknowns,
        **write_complex("air_", air),
        **write_complex("d", value - air),
        **write_complex("dx_", dx),
        **write_complex("deps_", deps),
        feed_W=feed,
        radiated_W=radiated,
        heat_W=heat,
        imbalance=(radiated + heat - feed) / feed,
        residual=max(sol.relative_residual, other_sol.relative_residual),
    )
    if extra:
        result.update(receive(system, offset, eps, value))
        for order in (10, 16):
            result[f"flux{order}_W"] = sol.inward_flux(center, 0.051, order=order).item()
    print(
        case,
        "seconds",
        round(time.monotonic() - t, 2),
        "ΔZ",
        (value - air)[0].item(),
        "dx",
        dx[0].item(),
        "heat µW",
        heat * 1.0e6,
        "balance",
        result["imbalance"],
        flush=True,
    )
    return result


def save(file, rows):
    file.parent.mkdir(parents=True, exist_ok=True)
    with file.open("w", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def search(folder):
    """Run the standalone example, preserving full precision between solvers."""
    steps = runpy.run_path(str(HERE.parents[1] / "examples/place_block.py"))["steps"]
    rows = [dict(mm=mm, dX_ohm=value, slope_ohm_per_mm=slope) for mm, value, slope in steps()]
    save(folder / "design.csv", rows)
    print(rows[-1]["mm"])


def main():
    parser = ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--mesh", choices=GRIDS)
    action.add_argument("--search", action="store_true", help="print the selected travel in mm")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--design-mm", type=float)
    parser.add_argument("--extra", action="store_true", help="also test receive and local flux")
    args = parser.parse_args()
    if args.search:
        if args.extra or args.design_mm is not None:
            parser.error("--extra and --design-mm require --mesh")
        search(args.out)
        return
    if args.design_mm is not None and not 0 <= args.design_mm <= 10:
        parser.error("design displacement must lie between zero and ten millimetres")
    g = GRIDS[args.mesh]
    tic = time.monotonic()
    system = prepare(g, CENTERS["nominal"])
    air = observe(system.without_solid().solve())
    print(
        "Air",
        args.mesh,
        air[0].item(),
        "total unknowns",
        system.unknowns,
        "seconds",
        round(time.monotonic() - tic, 2),
        flush=True,
    )
    rows = []
    for tag, center in CENTERS.items():
        rows.append(measure(args.mesh, g, system, air, tag, center, 2.0 - 0.2j, extra=args.extra))
        save(args.out / (args.mesh + ".csv"), rows)
    if args.design_mm is not None:
        x, y, z = CENTERS["nominal"]
        pos = (x + 0.001 * args.design_mm, y, z)
        trial = measure(args.mesh, g, system, air, "design", pos, 2.0 + 0j)
        save(args.out / ("design-" + args.mesh + ".csv"), [trial])


if __name__ == "__main__":
    main()
