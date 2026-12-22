"""Scan the same descending crossings as the wire runs, or replay recorded solves."""

import argparse
import csv
from itertools import pairwise
from math import isfinite
from pathlib import Path
from statistics import mean
import sys

from ..expanded.pipes import DEGREE, PIN, observations
from ..paired.native import rows

HERE = Path(__file__).resolve().parent
DIAMETERS = (0.5, *range(1, 10))
SCREENS = {"disk": 6 * 0.3048, "plane": None}
COLUMNS = "ground diameter_deg height_deg level role R_ohm X_ohm residual power_defect".split()


def search(sample):
    """Run the full scan even if one or more sign changes have already been seen."""
    scans = [(x, sample(x, "scan", 1)) for x in range(66, 199, 6)]
    for (lo, left), (hi, right) in pairwise(scans):
        if not left >= 0 > right:
            continue
        for _ in range(12):
            mid = (lo + hi) / 2
            if sample(mid, "bisect", 1) >= 0:
                lo = mid
            else:
                hi = mid
        root = (lo + hi) / 2
        x = sample(root, "crossing", 1)
        previous = sample(root - 0.1, "check", 2)
        following = sample(root + 0.1, "check", 2)
        yield root, x, previous, following


def predict(ground, diameters):
    from antsolve import DefaultSolver
    from antsolve.solvers.axial import CoaxialFeed

    output = csv.writer(sys.stdout, lineterminator="\n")
    output.writerow(COLUMNS)
    solver = DefaultSolver()
    feed = CoaxialFeed(PIN, 0.785 * 0.0254 / 2, pin_height=DEGREE)
    for d in diameters:

        def sample(h, role, level):
            state = solver.solve_monopole(
                height=h * DEGREE,
                radius=d * DEGREE / 2,
                frequency_hz=60e6,
                screen_radius=SCREENS[ground],
                feed=feed,
                level=level,
            )
            z = state.impedance.item()
            power = (state.radiated_power(order=48) + state.absorbed_power()) / state.accepted_power
            output.writerow(
                [
                    ground,
                    d,
                    h,
                    level,
                    role,
                    z.real,
                    z.imag,
                    state.relative_residual,
                    power.item() - 1,
                ]
            )
            sys.stdout.flush()
            return z.imag

        for _ in search(sample):
            pass


def replay(records, ground, diameters=DIAMETERS):
    stream = iter(records)
    crossings = {}
    for d in diameters:

        def sample(h, role, level):
            row = next(stream, None)
            if row is None or (
                row["ground"],
                float(row["diameter_deg"]),
                float(row["height_deg"]),
                row["role"],
                int(row["level"]),
            ) != (ground, d, h, role, level):
                raise ValueError(f"expected {ground} D={d}, h={h}, {role}, level {level}")
            r, x, error, defect = (float(row[name]) for name in COLUMNS[5:])
            if not (
                isfinite(r) and r > 0 and isfinite(x) and 0 <= error < 1e-4 and abs(defect) < 1e-3
            ):
                raise ValueError(f"unresolved trial {row}")
            return x

        trials = list(search(sample))
        if len(trials) != 1:
            raise ValueError(f"{ground} D={d} has {len(trials)} crossings")
        h, _, prev, after = trials[0]
        if not prev >= 0 > after:
            raise ValueError(f"level 2 failed to bracket {ground} D={d} at {h}")
        crossings[d] = h
    if next(stream, None) is not None:
        raise ValueError("unexpected additional height trial")
    return crossings


def results(folder=HERE):
    original = {
        float(r["diameter"]): float(r["height"])
        for r in rows(HERE.parent / "expanded/pipes-default.csv")
        if r["role"] == "crossing" and r["level"] == "1"
    }
    lab = {d: h for d, h, z in observations() if z is None}
    if list(original) != list(lab) or list(lab) != list(DIAMETERS):
        raise ValueError("diameter grid or earlier control changed")
    variants = {"gap": original}
    for ground in ("plane", "disk"):
        variants[ground] = replay(rows(folder / f"height-{ground}.csv"), ground)
    return lab, variants


def report(folder=HERE):
    lab, variants = results(folder)
    print("D (deg), measured A, gap, coax and plane, coax and disk (cm)")
    for d, h in lab.items():
        print(d, *(f"{x * DEGREE * 100:.3f}" for x in (h, *(v[d] for v in variants.values()))))
    for name, vals in variants.items():
        for n in (8, 10):
            delta = [abs(vals[d] - lab[d]) * DEGREE * 100 for d in DIAMETERS[:n]]
            print(name, n, f"mean absolute difference {mean(delta):.4f} cm")
    for old, new in pairwise(variants):
        shift = [(variants[new][d] - variants[old][d]) * DEGREE * 100 for d in lab]
        print(old, new, "range of height changes (cm)", min(shift), max(shift))
    for ground in SCREENS:
        samples = rows(folder / f"height-{ground}.csv")
        print(ground, "trials", len(samples))
        for key in ("residual", "power_defect"):
            print("max absolute", key, max(abs(float(r[key])) for r in samples))
        roots = [r for r in samples if r["role"] == "crossing"]
        print(
            "max |X/R| at crossing", max(abs(float(r["X_ohm"]) / float(r["R_ohm"])) for r in roots)
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--solve", choices=SCREENS)
    cli.add_argument("--folder", type=Path, help="replay both CSV files from this directory")
    cli.add_argument("--diameters", type=float, choices=DIAMETERS, nargs="+", default=DIAMETERS)
    args = cli.parse_args()
    if args.solve and args.folder:
        cli.error("--solve writes to stdout, --folder is for replay")
    if not args.solve and args.diameters != DIAMETERS:
        cli.error("--diameters selects a subset of new solves only")
    if args.solve:
        predict(args.solve, args.diameters)
    else:
        report(args.folder or HERE)
