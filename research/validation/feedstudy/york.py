"""Isolate the feed, tip and ground shape at two measured frequencies."""

import argparse
import csv
from math import exp
from pathlib import Path
import numpy as np

from antsolve.solvers.joint import bond
from antsolve.solvers.joint.types import K_PER_HZ

from ..square import model, observe, sector
from .launch import Fixture, _wedges, drives, solve

CASES = ("band", "coax", "cap", "disk")
PINS = {"pin1": model.RADIUS, "pin2": 2 * model.RADIUS, "refined": 2 * model.RADIUS}


def geometry(height, mhz, case):
    if case not in (*CASES, *PINS):
        raise ValueError("unknown York trial")
    cfg = model.grid(height, mhz, 1)
    original, span = model.geometry(height, cfg)
    t = np.unique(original.surface.points[:, 2])
    axis = bond._halves(model.SIDE, 0.0, cfg.side)
    outer = 0.7 * axis[0][1][1]
    wall = model.RADIUS * exp(50 / 60)
    # Pick a single ring to set at the mouth and regrade on either side.
    start = np.geomspace(model.RADIUS, outer, cfg.rings + 1)
    inside = int(np.argmin(abs(start - wall)))
    if not 0 < inside < cfg.rings:
        raise ValueError("cannot preserve the outer grid around this line")
    pin_height = PINS.get(case, 0.0)
    refinement = 2 if case == "refined" else 1
    original_wall = None
    pin = model.RADIUS
    line = 0 if case == "band" else 20
    if pin_height:
        if height != 0.074:
            raise ValueError("pin sensitivity uses the 74 mm tube only")
        original_wall, wall = wall, wall / 4
        pin /= 4
        line = 40 * refinement
        # z supplied to _wedges is relative to the shoulder. Compress the
        # base region alone. Both cases rejoin the same tube at 2 * span.
        t -= pin_height * np.minimum(1.0, t / (2 * span))
        if refinement == 2:
            midpoints = 0.5 * (t[: cfg.foot] + t[1 : cfg.foot + 1])
            t = np.sort(np.r_[t, midpoints])
    c = Fixture(
        position="sheet",
        radius=model.RADIUS,
        pin=pin,
        pin_height=pin_height,
        wall=wall,
        length=height,
        around=cfg.around,
        rings=cfg.rings - inside,
        sides=cfg.side,
        depth=0.016 if line else 0.0,
        line=line,
        cap=case in ("disk", "cap"),
    )
    wedge, arc = _wedges(c, outer, t, inside, original_wall=original_wall, refinement=refinement)
    body = bond._mesh(axis, axis, wedge, arc, 0.0, 0, c.center, False, None)
    if pin_height:
        return c, next(drives(c, body)), span
    # For the optional disk use the same map as the published square controls.
    start, stop, tol = bond._band(0.0, span, height, 0.0)
    p = bond.BondedRod(body, bond._field(body, 0.0, start, stop, tol), 0.0)
    if case == "disk":
        p = model._disk(p)
    return c, p, span


def predict(height_mm, mhz, case):
    c, p, span = geometry(height_mm / 1000, mhz, case)
    if case == "band":
        q = sector.eighth(p)
        r = observe.solve([q], K_PER_HZ * mhz * 1e6, order=8)
        z = r["impedance"][0]
        checks = dict(
            unknowns=q.surface.n,
            residual=r["residual"],
            balance=r["balance"],
            reciprocity=r["reciprocity"],
            line="",
            fit="",
            window_mS="",
            drive_mS="",
        )
    else:
        r = solve(c, mhz, body=p.surface)
        y = complex(r["G_mS"], r["B_mS"])
        z = 2000 / y
        checks = dict(
            unknowns=r["unknowns"],
            residual=r["residual"],
            balance=r["balance"],
            reciprocity="",
            line=r["line"],
            fit=r["fit"],
            window_mS=r["window_mS"],
            drive_mS=abs(y - complex(r["narrow_G_mS"], r["narrow_B_mS"])),
        )
        if c.pin_height:
            checks.update(
                pin_mm=c.pin * 1000,
                wall_mm=c.wall * 1000,
                shoulder_mm=c.pin_height * 1000,
                line_cuts=c.line,
                min_G_mS=r["min_G_mS"],
                exchange_S=r["exchange_S"],
            )
    return dict(
        height_mm=height_mm,
        mhz=mhz,
        case=case,
        span_mm=span * 1000,
        R_ohm=z.real,
        X_ohm=z.imag,
        **checks,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--height", nargs="+", type=int, choices=(295, 74), default=(295, 74))
    mode.add_argument("--pins", action="store_true", help="two exposed-pin controls at 74 mm")
    mode.add_argument("--refined", action="store_true", help="refine the 6.35 mm exposed pin")
    args = parser.parse_args()
    cases = ("pin1", "pin2") if args.pins else ("refined",) if args.refined else CASES
    heights = (74,) if args.pins or args.refined else args.height
    with (Path(__file__).resolve().parents[1] / "york/table.csv").open() as f:
        stations = {int(r["height_mm"]): float(r["MHz"]) for r in csv.DictReader(f)}
    with args.path.open("x") as f:
        writer = None
        for h in heights:
            for case in cases:
                row = predict(h, stations[h], case)
                if writer is None:
                    writer = csv.DictWriter(f, tuple(row), lineterminator="\n")
                    writer.writeheader()
                writer.writerow(
                    {k: f"{v:.12g}" if isinstance(v, float) else v for k, v in row.items()}
                )
                f.flush()
                print(row, flush=True)


if __name__ == "__main__":
    main()
