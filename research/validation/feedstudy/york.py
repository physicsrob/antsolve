"""Isolate the feed, tip and ground shape at two measured frequencies."""

import argparse
import csv
from math import exp
from pathlib import Path
import numpy as np

from necneo.solvers.joint import bond
from necneo.solvers.joint.types import K_PER_HZ

from ..square import model, observe, sector
from .launch import Fixture, _wedges, solve

CASES = ("band", "coax", "cap", "disk")


def geometry(height, mhz, case):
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
    band = case == "band"
    c = Fixture(
        position="sheet",
        radius=model.RADIUS,
        pin=model.RADIUS,
        wall=wall,
        length=height,
        around=cfg.around,
        rings=cfg.rings - inside,
        sides=cfg.side,
        depth=0.0 if band else 0.016,
        line=0 if band else 20,
        cap=case in ("disk", "cap"),
    )
    wedge, arc = _wedges(c, outer, t, inside)
    body = bond._mesh(axis, axis, wedge, arc, 0.0, 0, c.center, False, None)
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
    parser.add_argument("--height", nargs="+", type=int, choices=(295, 74), default=(295, 74))
    args = parser.parse_args()
    with (Path(__file__).resolve().parents[1] / "york/table.csv").open() as f:
        stations = {int(r["height_mm"]): float(r["MHz"]) for r in csv.DictReader(f)}
    with args.path.open("x") as f:
        writer = None
        for h in args.height:
            for case in CASES:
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
