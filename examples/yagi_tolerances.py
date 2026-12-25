"""Which dimensions of the 70 cm Yagi deserve the most care?

Antsolve optimized the dimensions below starting from Martin Steyer's
14-element 70 cm Yagi (DK7ZB). https://dk7zb.darc.de/PVC-Yagis/14-Ele-70cm.htm
"""

import argparse
import csv
import sys

import numpy as np
import torch

# Reproduce the original cutting-error study and its saved Fortran controls.
from antsolve import NEC2

if __package__:
    from . import yagi_rejection as yagi
else:
    import yagi_rejection as yagi

ELEMENTS = ["Reflector", "Driven", *(f"Director {i}" for i in range(1, 13))]
# The NEC-2 compatibility redesign has a 337 mm reflector. Running
# yagi_rejection.py with its default solver gives 339 mm instead.
# The first 14 values are tip-to-tip lengths.
# The next 12 are absolute positions along the boom. Both ends stay fixed.
REDESIGN = torch.tensor(
    [337, 338, 315, 302, 290, 288, 290, 287, 287, 284, 271, 279, 285, 265]
    + [145, 194, 334, 576, 852, 1109, 1377, 1655, 1912, 2200, 2512, 2752],
    dtype=torch.float64,
)
# Whole-millimetre solution from optimize(robust=True).
ROBUST = torch.tensor(
    [338, 340, 315, 302, 289, 290, 289, 284, 290, 288, 276, 281, 283, 259]
    + [150, 188, 321, 573, 847, 1095, 1387, 1665, 1909, 2202, 2502, 2741],
    dtype=torch.float64,
)
# Follow-up fit with a higher threshold for the realized gain penalty.
HIGHER_GAIN = torch.tensor(
    [338, 340, 315, 302, 292, 290, 289, 285, 288, 287, 277, 283, 284, 260]
    + [149, 190, 327, 570, 839, 1095, 1380, 1663, 1913, 2207, 2504, 2743],
    dtype=torch.float64,
)
REAR = [0, *range(90, 181)]


def dimensions(mm):
    """Unpack the 26 physical dimensions, preserving derivatives in millimetres."""
    position = torch.cat((mm.new_zeros(1), mm[14:], mm.new_full((1,), 2980)))
    return position, mm[:14]


def swr_slopes(mm, cuts):
    """One backward pass per frequency gives SWR slopes per millimetre for all 26 dimensions."""
    x = mm.detach().requires_grad_()
    _, _, swr = yagi.response(*dimensions(x), cuts, yagi.TARGET_MHZ, REAR, solver=NEC2())
    return torch.stack([torch.autograd.grad(value, x, retain_graph=True)[0] for value in swr])


def cut_plan(slopes, *, tighten=2):
    """Halve the tolerances that contribute most to first-order SWR variance."""
    score = slopes.square().sum(dim=0)
    bounds = torch.ones_like(score)
    bounds[score.topk(tighten).indices] = 0.5
    return bounds, score / score.sum()


def training_errors(robust):
    """Keep the same errors at every trial so line searches compare like with like."""
    nominal = REDESIGN.new_zeros((1, 26))
    if not robust:
        return nominal
    draws = np.random.default_rng(306).uniform(-1, 1, (5, 26))
    errors = torch.from_numpy(draws)
    return torch.cat((nominal, errors, -errors))


def objective(mm, cuts, gain_target=16.25):
    rear, forward, swr = yagi.response(
        *dimensions(mm), cuts, yagi.TARGET_MHZ, yagi.TARGET_DEG, solver=NEC2()
    )
    worst = 0.8 * torch.logsumexp(-rear.flatten() / 0.8, dim=0)
    return (
        worst
        + 40 * (gain_target - forward).relu().square().sum()
        + 30 * (swr - 1.16).relu().square().sum()
    )


def optimize(*, robust, gain_target=16.25):
    """Refit the 26 dimensions with or without simulated cutting and drilling errors."""
    cuts = yagi.mesh(21)
    errors = training_errors(robust)
    travel = REDESIGN.new_tensor([6] * 14 + [16] * 12)
    u = torch.nn.Parameter(torch.zeros_like(REDESIGN))
    optimizer = torch.optim.LBFGS([u], max_iter=26, line_search_fn="strong_wolfe")

    def closure():
        optimizer.zero_grad()
        total = 0
        for error in errors:
            # Accumulate the mean gradient one solve at a time to bound memory use.
            mm = REDESIGN + travel * u.tanh()
            loss = objective(mm + error, cuts, gain_target) / len(errors)
            loss.backward()
            total = total + loss.detach()
        return total

    optimizer.step(closure)
    return (REDESIGN + travel * u.detach().tanh()).round()


@torch.no_grad()
def at_435(mm, cuts):
    """Solve the changed antenna, including a fresh search for the strongest rear lobe."""
    mhz = mm.new_tensor([435])
    rejection, forward, swr = yagi.response(*dimensions(mm), cuts, mhz, REAR, solver=NEC2())
    return swr.item(), rejection.min().item(), forward.item()


def print_plan(mm, bounds, shares, cuts):
    position, length = dimensions(mm)
    swr, rear, _ = at_435(mm, cuts)
    print("Millimetres from the reflector and tip to tip. The driven length includes a 12 mm gap.")
    print(f"Use two equal arms of {(length[1] - 12) / 2:g} mm. End positions and gap stay fixed.")
    print(f"At 435 MHz, SWR is {swr:.3f}:1 and front-to-rear is {rear:.2f} dB.")
    print("Last two columns show a fresh solve with that element 1 mm too long.\n")
    print("Element         Position      Length     SWR share      SWR    F/R (dB)")
    for i, name in enumerate(ELEMENTS):
        pos = f"{position[i]:g} fixed" if i in (0, 13) else f"{position[i]:g} ±{bounds[13+i]:g}"
        size = f"{length[i]:g} ±{bounds[i]:g}"
        changed = mm.clone()
        changed[i] += 1
        s, r, _ = at_435(changed, cuts)
        print(f"{name:12} {pos:>11} {size:>11} {shares[i]:12.1%} {s:8.3f} {r:11.2f}")
    print("\nThe ± values are the ranges tested in simulation.")
    print("SWR share uses squared slopes at 430, 435 and 440 MHz. It assumes independent")
    print("errors of equal variance on all 26 dimensions before tightening any cuts.")
    print("Use --csv for drilling errors and both signs of error.")


def write_csv(mm, bounds, shares, slopes, cuts):
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        [
            "element",
            "dimension",
            "nominal_mm",
            "bound_mm",
            "swr_share",
            *(f"d_swr_{int(f)}_per_mm" for f in yagi.TARGET_MHZ),
            *(
                f"{metric}_435_{sign}_1mm"
                for sign in ("minus", "plus")
                for metric in ("swr", "front_to_rear_db", "realized_dbi")
            ),
        ]
    )
    for i, name in enumerate(ELEMENTS + ELEMENTS[1:-1]):
        delta = torch.zeros_like(mm)
        delta[i] = 1
        writer.writerow(
            [
                name,
                "length" if i < 14 else "position",
                f"{mm[i]:g}",
                f"{bounds[i]:g}",
                f"{shares[i]:.8f}",
                *(f"{s:.8f}" for s in slopes[:, i]),
                *(f"{v:.6f}" for x in (mm - delta, mm + delta) for v in at_435(x, cuts)),
            ]
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--csv", action="store_true", help="include both error signs and drilling positions"
    )
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--robust", action="store_true", help="show the design for uniform ±1 mm errors"
    )
    group.add_argument(
        "--margin", action="store_true", help="show the follow-up with extra gain margin"
    )
    group.add_argument(
        "--optimize",
        choices=("robust", "nominal", "margin"),
        help="rerun a search from the redesign",
    )
    args = parser.parse_args()
    cuts = yagi.mesh(23)
    mm, tighten = REDESIGN, 2
    if args.optimize:
        target = 16.45 if args.optimize == "margin" else 16.25
        mm, tighten = optimize(robust=args.optimize != "nominal", gain_target=target), 0
    elif args.robust or args.margin:
        mm, tighten = (ROBUST if args.robust else HIGHER_GAIN), 0
    slopes = swr_slopes(mm, cuts)
    bounds, shares = cut_plan(slopes, tighten=tighten)
    if args.csv:
        write_csv(mm, bounds, shares, slopes, cuts)
    else:
        print_plan(mm, bounds, shares, cuts)


if __name__ == "__main__":
    torch.set_num_threads(1)
    main()
