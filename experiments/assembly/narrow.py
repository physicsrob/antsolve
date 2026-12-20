"""Supplementary perfect-conductor search at gaps smaller than 50 mm."""

from argparse import ArgumentParser
from dataclasses import asdict, replace
from pathlib import Path
from time import monotonic

from .records import cache, complex_columns, save
from .site import CLOSE, GRIDS, at, change, prepare


def survey(path, *, modes=1):
    g = replace(GRIDS["survey"], support_m=modes)
    system = prepare(g, "pec", loaded=True)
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


def search(path):
    """Safeguarded Newton iteration inside a fresh, higher-order bracket."""
    g = replace(GRIDS["survey"], panels=32, support_m=7)
    system = prepare(g, "pec", loaded=True)
    z0 = system.without_passive_metals().solve().impedance.item()
    rows = []

    def evaluate(h):
        t = monotonic()
        tx, dz = at(system, h, slope=True)
        data = change(tx, z0, dz)
        rows.append(dict(**asdict(g), gap_m=h, **data, residual=tx.relative_residual))
        save(path, rows)
        print(f"{h * 1000:.6f} mm {data['R'] * 100:.6f}% ({monotonic() - t:.1f} s)", flush=True)
        return data["R"] - 0.05, data["dR"]

    lo, hi = CLOSE / 16, CLOSE / 8
    a, _ = evaluate(hi)
    b, _ = evaluate(lo)
    if not a < 0 < b:
        raise ArithmeticError("no bracket on the search mesh")
    h = (lo + hi) / 2
    for _ in range(8):
        error, slope = evaluate(h)
        if abs(error) < 1e-5:
            print(f"Propose {h * 1000:.2f} mm")
            return
        if error > 0:
            lo = h
        else:
            hi = h
        x = h - error / slope if slope < 0 else lo
        h = x if lo < x < hi else (lo + hi) / 2
    raise ArithmeticError("unresolved crossing on the search mesh")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--cache", type=Path)
    p.add_argument("--modes", type=int, default=1)
    p.add_argument("--search", action="store_true")
    args = p.parse_args()
    with cache(args.cache):
        if args.search:
            search(args.output)
        else:
            survey(args.output, modes=args.modes)
