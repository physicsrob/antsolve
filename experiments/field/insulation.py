"""Predict a touching finite jacket and physical source before the boundary comparison."""

from argparse import ArgumentParser
from pathlib import Path
from time import monotonic

import torch

from examples.insulated_dipole import dipole
from ..assembly.records import complex_columns, save


def monitor(solution):
    with torch.no_grad():
        z = solution.impedance.item()
        f = solution.far_field([[1, 0, 0]])[0, 2].item()
        accepted = solution.accepted_power.item()
        heat = solution.absorbed_power().item()
        radiated = solution.radiated_power().item()
        angle_change = solution.radiated_power(order=24).item() - radiated
        return dict(
            **complex_columns("Z", z),
            **complex_columns("Fz", f),
            accepted_W=accepted,
            heat_W=heat,
            radiated_W=radiated,
            imbalance=(heat + radiated) / accepted - 1,
            angle_error_W=angle_change,
            residual=solution.relative_residual,
        )


def evaluate(level, controls):
    start = monotonic()
    bare = dipole(level=level)
    z0 = bare.impedance.item()
    rows = [dict(label="bare", **monitor(bare))]
    del bare
    er = torch.tensor(2.3, dtype=torch.float64, requires_grad=True)
    loaded = dipole(er - 0.05j, level=level)
    z = loaded.impedance
    (re,) = torch.autograd.grad(z.real, er, retain_graph=True)
    (im,) = torch.autograd.grad(z.imag, er)
    dz = complex(re.item(), im.item())
    rows.append(dict(label="coated", **monitor(loaded)))
    print(
        f"level {level} in {monotonic() - start:.2f}s, Z {z.item():.6f} Ω, "
        f"change {(z.item() - z0):.6f} Ω, slope {dz:.6f} Ω, "
        f"heat {rows[-1]['heat_W'] * 1e6:.6f} µW, balance {rows[-1]['imbalance']:.4g}",
        flush=True,
    )
    del loaded
    vacuum = dipole(1, level=level)
    rows.append(dict(label="transparent", **monitor(vacuum)))
    del vacuum
    for row in rows:
        row.update(complex_columns("slope", dz if row["label"] == "coated" else 0))
    check = None
    if controls:
        step = 0.001
        center = 2.3 - 0.05j
        results = [dipole(center + sign * step, level=level).impedance.item() for sign in (1, -1)]
        diff = (results[0] - results[1]) / (2 * step)
        check = dict(
            level=level,
            step=step,
            **complex_columns("derivative", diff),
            relative_error=abs(diff / dz - 1),
        )
        print("centered perturbation", check, flush=True)
    return rows, check


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("levels", type=int, choices=(1, 2, 3), nargs="+")
    parser.add_argument(
        "--controls", action="store_true", help="check level 2 by finite differences"
    )
    parser.add_argument("--out", type=Path, default=Path(__file__).with_name("insulated"))
    args = parser.parse_args()
    torch.set_num_threads(1)
    for level in args.levels:
        rows, check = evaluate(level, args.controls and level == 2)
        save(args.out / f"level{level}.csv", rows)
        if check is not None:
            save(args.out / f"level{level}_difference.csv", [check])


if __name__ == "__main__":
    main()
