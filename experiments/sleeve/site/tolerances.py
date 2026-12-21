"""Compare local PyTorch predictions with two actual changes to the installation."""

from argparse import ArgumentParser
from pathlib import Path
from time import monotonic

import torch

from examples.insulated_doublet import installation, measure, with_wall
from ...assembly.records import cache, complex_columns, save


def study(refine):
    start = monotonic()
    system = installation(refine=refine)
    base, original, (stock, motion) = measure(system)
    z = original.impedance.item()
    print(f"{system.unknowns} coefficients at {monotonic() - start:.1f}s, Z {z:.7f} Ω")
    print(f"Reactance slopes {stock.item():+.8g}, {motion.item():+.8g} Ω/mm")
    row = dict(
        unknowns=system.unknowns,
        **complex_columns("base_Z", base.impedance.item()),
        **complex_columns("Z", z),
        dX_dcoat=stock.item(),
        dX_dwall=motion.item(),
    )
    for key, thickness, shift in (("coat", 0.55, 0.0), ("wall", 0.5, 10.0)):
        changed = with_wall(system, thickness, shift)
        predicted = stock.item() * (thickness - 0.5) + motion.item() * shift
        delta = changed.impedance.item() - z
        print(
            f"{key} predicted ΔX {predicted:+.7f}, solved ΔZ {delta:.7f} Ω at {monotonic() - start:.1f}s"
        )
        row.update(complex_columns(key, delta))
    return row


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    cli.add_argument("--refine", action="store_true")
    cli.add_argument("--cache", type=Path)
    args = cli.parse_args()
    torch.set_num_threads(1)
    with cache(args.cache):
        save(args.out, [study(args.refine)])
