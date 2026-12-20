"""Supplementary perfect-conductor search and a copper comparison at the fixed gap."""

from argparse import ArgumentParser
from dataclasses import asdict, replace
from pathlib import Path
from time import monotonic

from .records import cache, complex_columns, save
from .site import CLOSE, GRIDS, at, change, patterns, prepare, support_point


BASE = replace(GRIDS["fine"], support_m=9)
CHECKS = {
    "fine": BASE,
    "wire_axial": replace(BASE, level=3),
    "wire_angular": replace(BASE, wire_m=3),
    "support_axial": replace(BASE, panels=64),
    "support_angular": replace(BASE, support_m=8),
    "quadrature": replace(BASE, order=8, mutual=6),
}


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


def check(path, label, gap, *, metal="pec"):
    """Hold a rounded proposal fixed. Only the reference grid samples its two sides."""
    grid = CHECKS[label]
    system = prepare(grid, metal, loaded=True)
    print(label, grid, system.unknowns, "unknowns", flush=True)
    bare = system.without_passive_metals().solve()
    rows = []
    for factor in (1, 0.95, 1.05) if label == "fine" and metal == "pec" else (1,):
        _, row = support_point(system, bare, grid, round(gap * factor, 15))
        rows.append(dict(metal=metal, grid=label, **asdict(grid), **row))
        save(path, rows)
        print(
            f"{1000 * row['gap_m']:.4f} mm  {100 * row['R']:.5f}%  slope {row['dR']:.5f}/m",
            flush=True,
        )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--cache", type=Path)
    p.add_argument("--modes", type=int, default=1)
    p.add_argument("--search", action="store_true")
    p.add_argument("--check", choices=CHECKS)
    p.add_argument("--gap-mm", type=float)
    p.add_argument(
        "--copper", action="store_true", help="compare at the proposal, without a new search"
    )
    p.add_argument("--cuts", action="store_true", help="compute only the three principal cuts")
    args = p.parse_args()
    with cache(args.cache):
        if args.copper and not (args.check or args.cuts):
            p.error("copper uses only the fixed proposal")
        if args.check or args.cuts:
            if args.gap_mm is None or not 3.125 < args.gap_mm < 6.25:
                p.error("--check requires --gap-mm inside the higher-order bracket")
            h = round(args.gap_mm / 1000, 15)
            metal = "copper" if args.copper else "pec"
            if args.cuts:
                system = prepare(BASE, metal, loaded=True)
                bare = system.without_passive_metals().solve()
                save(args.output, patterns(bare, at(system, h)))
            else:
                check(args.output, args.check, h, metal=metal)
        elif args.search:
            search(args.output)
        else:
            survey(args.output, modes=args.modes)
