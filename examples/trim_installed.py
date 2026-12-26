"""Trim a 435 MHz three-rod Yagi beside its boom and mast, using gradients.

One named drawing serves a wire-rod mesh for the search and an all-surface
mesh for the check. Maximize the smallest realized rejection, 0° over 135°,
across 432-438 MHz and ±1 mm cutting errors, with at least 6.5 dBi wanted
realized gain and at most 2:1 SWR on 50 Ω. Lengths are tip to tip in mm.

The search takes three steps of at most 2 mm per rod, so it reaches no
further than 6 mm from the baseline. Each check solves the nominal cut and
the eight corners where every rod is 1 mm long or short. That is 9 of the 27
whole-mm error combinations. The 18 with a rod at nominal are not solved.
"""

import argparse
from itertools import product

import torch

from antsolve.design import Point, Voltage, mesh_for, solve, wire

try:  # run as the module examples.trim_installed
    from . import installed_beam as beam
except ImportError:  # run as the script examples/trim_installed.py
    import installed_beam as beam

BASELINE_MM = (349, 320, 294)  # docs/installed-yagi.md: reflector, driven, director
MAST_X_MM, MAST_TOP_MM = 70, 100
SEARCH_MHZ = (432.0, 435.0, 438.0)
VERIFY_MHZ = (432.0, 433.5, 435.0, 436.5, 438.0)
MIN_GAIN_DBI, MAX_SWR = 6.5, 2.0  # acceptance limits
SEARCH_GAIN_DBI, SEARCH_SWR = 6.6, 1.92  # margins for the linear predictions
STEPS, STEP_MM, REACH_MM, PENALTY_DB_PER_MM2 = 3, 0.25, 2.0, 0.04  # reach is per step
CORNERS = ((0, 0, 0), *product((-1, 1), repeat=3))  # nominal, then all rods off by 1 mm
NAMES = ("reflector", "lower", "upper", "director", "boom", "mast")
SEGMENTS = (12, 6, 6, 12, 14, 30)  # per wire at level 1, in NAMES order
SCORES = (("rejection", "dB"), ("gain", "dB"), ("SWR", ""))
SIGN = torch.tensor([1, 1, -1], dtype=torch.float64)  # +1 where larger is better


def drawing(lengths_mm):
    """Return (wires, Voltage) for the rods, the boom and the detached mast."""
    mm = 1e-3  # every Point below is in metres
    reflector, driven, director = (torch.as_tensor(lengths_mm, dtype=torch.float64) / 2).unbind()
    back, feed, front = (x * mm for x in beam.ROD_X_MM)
    rod, gap = beam.ROD_RADIUS_MM * mm, beam.DRIVE_MM / 2 * mm
    boom_y, half = beam.BOOM_Y_MM * mm, beam.BOOM_HALF_MM * mm
    mast_x, mast_y = MAST_X_MM * mm, beam.MAST_Y_MM * mm
    minus, plus = Point(feed, 0, -gap), Point(feed, 0, gap)
    wires = {
        "reflector": wire(Point(back, 0, -reflector * mm), Point(back, 0, reflector * mm), radius=rod),
        "lower": wire(Point(feed, 0, -driven * mm), minus, radius=rod),
        "upper": wire(plus, Point(feed, 0, driven * mm), radius=rod),
        "director": wire(Point(front, 0, -director * mm), Point(front, 0, director * mm), radius=rod),
        "boom": wire(Point(-half, boom_y, 0), Point(half, boom_y, 0), radius=beam.BOOM_RADIUS_MM * mm),
        "mast": wire(Point(mast_x, mast_y, beam.MAST_BOTTOM_MM * mm),
                     Point(mast_x, mast_y, MAST_TOP_MM * mm), radius=beam.MAST_RADIUS_MM * mm),
    }
    return wires, Voltage(minus=minus, plus=plus)


def plan(layout, level=1, hardware_order=1, rod_order=None):
    """Explicit mesh: round boom and mast, wire rods unless rod_order is given."""
    counts = {name: (n * level,) for name, n in zip(NAMES, SEGMENTS, strict=True)}
    orders = {"boom": hardware_order, "mast": hardware_order}
    if rod_order is not None:
        orders.update(dict.fromkeys(NAMES[:4], rod_order))
    return mesh_for(*layout, counts=counts, drive_parts=2 * level, round_orders=orders)


def scores(solution):
    """float64 [rejection_dB, wanted_realized_dBi, swr] for one frequency."""
    z = solution.impedance_ohm
    rho = ((z - beam.MATCH_OHM) / (z + beam.MATCH_OHM)).abs()
    gain = solution.gain(azimuth_deg=[0, 135], elevation_deg=0)
    realized_dbi = 10 * (gain * (1 - rho.square())).log10()
    swr = (1 + rho) / (1 - rho)
    return torch.stack([realized_dbi[0] - realized_dbi[1], realized_dbi[0], swr]).double()


def gradients(lengths_mm, mesh):
    """Scores [frequency, score] and their slopes per mm [frequency, score, rod]."""
    values, slopes = [], []
    for mhz in SEARCH_MHZ:
        x = lengths_mm.clone().requires_grad_()
        s = scores(solve(*drawing(x), frequency_hz=mhz * 1e6, mesh=mesh))
        slope = torch.stack([
            torch.autograd.grad(y, x, retain_graph=i < len(s) - 1)[0]
            for i, y in enumerate(s)
        ])
        if not (s.isfinite().all() and slope.isfinite().all()):
            raise ValueError(f"nonfinite search result at {mhz} MHz for lengths {lengths_mm.tolist()} mm, "
                             f"scores {s.tolist()}, slopes per mm {slope.tolist()}")
        slopes.append(slope)
        values.append(s.detach())
    return torch.stack(values), torch.stack(slopes)


def optimize():
    """Three trust-region steps on linear worst-case predictions, then round to whole mm."""
    start = torch.tensor(BASELINE_MM, dtype=torch.float64)
    longest = torch.tensor(beam.STOCK_MM, dtype=torch.float64) - 1  # +1 mm must still fit the stock
    mesh = plan(drawing(start))
    axis = torch.arange(-REACH_MM, REACH_MM + STEP_MM / 2, STEP_MM, dtype=torch.float64)
    moves = torch.cartesian_prod(axis, axis, axis)
    x = start
    for step in range(1, STEPS + 1):
        values, slopes = gradients(x, mesh)
        if step == 1:
            print(f"Slopes at the baseline {x.tolist()} mm, per mm of reflector, driven, director")
            for mhz, row in zip(SEARCH_MHZ, slopes.tolist(), strict=True):
                for (label, unit), slope in zip(SCORES, row, strict=True):
                    print(f"  {mhz:5.1f} MHz {label:9} " + " ".join(f"{v:+8.4f}" for v in slope) + f" {unit}/mm")
        # Linear estimate of the worst ±1 mm corner. An estimate, not a guarantee.
        worst = values - SIGN * slopes.abs().sum(-1)
        predicted = worst + torch.einsum("fkv,sv->sfk", slopes, moves)
        rejection, gain = predicted[..., 0].amin(1), predicted[..., 1].amin(1)
        swr, new = predicted[..., 2].amax(1), x + moves
        allowed = (gain >= SEARCH_GAIN_DBI) & (swr <= SEARCH_SWR) & (new <= longest).all(1)
        objective = rejection - PENALTY_DB_PER_MM2 * moves.square().sum(1)
        objective[~allowed] = -torch.inf
        best = objective.argmax()
        print("Step {} at {} mm. Linear ±1 mm worst case: rejection {:.2f} dB, gain {:.2f} dBi, SWR {:.3f}".format(
            step, x.tolist(), worst[:, 0].min(), worst[:, 1].min(), worst[:, 2].max()))
        if not objective[best].isfinite() or not moves[best].any():
            print("  No allowed move improves the prediction.")
            break
        x = x + moves[best]
        print(f"  Move {moves[best].tolist()} mm, predicted rejection {rejection[best]:.2f} dB")
    return tuple(int(v) for v in torch.round(x))


def validate(label, lengths_mm, mesh, frequencies_mhz):
    """Solve nominal and the eight all-rod ±1 mm corners at each frequency. Return pass or fail."""
    cases = [(mhz, error) for mhz in frequencies_mhz for error in CORNERS]
    with torch.no_grad():
        rows = torch.stack([
            scores(solve(*drawing([n + e for n, e in zip(lengths_mm, error)]),
                         frequency_hz=mhz * 1e6, mesh=mesh))
            for mhz, error in cases
        ])
    cut = f"{label:>10} {'/'.join(map(str, lengths_mm))} mm:"
    bad = [(case, row.tolist()) for case, row in zip(cases, rows, strict=True) if not row.isfinite().all()]
    if bad:
        print(f"{cut} FAIL, {len(bad)} of {len(rows)} solves gave nonfinite scores")
        for (mhz, error), row in bad:
            print(f"    {mhz} MHz, cut errors {error} mm, [rejection dB, gain dBi, SWR] = {row}")
        return False
    rejection, gain, swr = rows[:, 0].min(), rows[:, 1].min(), rows[:, 2].max()
    passed = bool(gain >= MIN_GAIN_DBI) and bool(swr <= MAX_SWR)
    print(f"{cut} minimum rejection {rejection:.2f} dB, minimum gain {gain:.2f} dBi, "
          f"maximum SWR {swr:.3f}  {'PASS' if passed else 'FAIL'} ({len(rows)} solves)")
    return passed


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--verify", nargs="?", type=int, const=2, choices=(2, 3), metavar="LEVEL",
                        help="also check with every conductor a round surface at axial level 2 "
                             "(the default) or 3 (slow)")
    args = parser.parse_args()
    trimmed = optimize()
    print("\nTip to tip (mm)   Baseline   Trimmed   Stock")
    for name, old, new, stock in zip(("Reflector", "Driven", "Director"), BASELINE_MM, trimmed, beam.STOCK_MM):
        print(f"{name:<15} {old:10d} {new:9d} {stock:7d}")
    builds = (("Baseline", BASELINE_MM), ("Trimmed", trimmed))
    checks = [("Search mesh, level 1, wire rods, boom and mast surfaces of angular order 1, 432/435/438 MHz",
               plan(drawing(BASELINE_MM)), SEARCH_MHZ)]
    if args.verify:
        fine = plan(drawing(BASELINE_MM), level=args.verify, hardware_order=2, rod_order=1)
        checks.append((f"Level {args.verify}, rod surfaces of angular order 1, boom and mast surfaces of "
                       "angular order 2, 432-438 MHz in 1.5 MHz steps", fine, VERIFY_MHZ))
    passed = True
    for title, mesh, frequencies in checks:
        print(f"\n{title}.\nNominal and the 8 corners with every rod off by 1 mm, "
              f"limits {MIN_GAIN_DBI} dBi and {MAX_SWR}:1 SWR")
        for label, lengths in builds:
            passed &= validate(label, lengths, mesh, frequencies)
    print("\nThese are sampled free-space predictions. They do not bound the response between samples, "
          "and the 18 error combinations with a rod at nominal length were not solved.")
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
