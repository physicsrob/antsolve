"""Supplementary perfect-conductor search at gaps smaller than 50 mm."""

from argparse import ArgumentParser
from pathlib import Path
from time import monotonic

from .records import cache, complex_columns, save
from .site import CLOSE, GRIDS, at, prepare


def survey(path):
    system = prepare(GRIDS["survey"], "pec", loaded=True)
    z0 = system.without_passive_metals().solve().impedance.item()
    observations = []
    for i in range(5):
        start = monotonic()
        h = CLOSE / 2**i
        tx = at(system, h)
        delta = tx.impedance.item() - z0
        fraction = abs(delta / z0)
        observations.append(
            dict(
                gap_m=h,
                **complex_columns("Z0", z0),
                **complex_columns("delta", delta),
                R=fraction,
                residual=tx.relative_residual,
            )
        )
        save(path, observations)
        print(f"{1000 * h:g} mm {100 * fraction:.6f}% ({monotonic() - start:.1f} s)", flush=True)
        if fraction >= 0.05:
            return


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--cache", type=Path)
    args = p.parse_args()
    with cache(args.cache):
        survey(args.output)
