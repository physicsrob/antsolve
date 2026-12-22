"""Compare the strongest rear lobe on each cut in NBS TN 688, Figs. 14–19."""

import argparse
import csv
import math
from pathlib import Path
import sys

from .change import ROOT
from .figure import LINE, MEASURED, MUTED, PREDICTED, TEXT

HERE = Path(__file__).resolve().parent
ORDER = (3, 5, 6, 12, 17, 15)
TARGET = ROOT / "docs/figures/yagi-sector.svg"


def measurements():
    with (HERE / "peaks.csv").open() as f:
        picks = list(csv.DictReader(f))
    if tuple(int(r["elements"]) for r in picks) != ORDER:
        raise ValueError("NBS peak order")
    for n, row in zip(ORDER, picks, strict=True):
        r = {key: int(v) for key, v in row.items()}
        for plane in ("E", "H"):
            sides = []
            for side in ("l", "r"):
                x, y = (r[f"{plane}_{side}{coord}"] for coord in "xy")
                t = (x - r["left"]) / (r["right"] - r["left"])
                if not (0 <= t <= 0.25 if side == "l" else 0.75 <= t <= 1):
                    raise ValueError(f"outside rear sector {n} {plane} {side}")

                def grid(level):
                    return (1 - t) * r[level + "_L"] + t * r[level + "_R"]

                zero = grid("top")
                sides.append(20 * (y - zero) / (grid("minus20") - zero))
            yield (n, plane), tuple(sides)


def solve():
    import numpy as np
    import torch
    from antsolve import DefaultSolver

    torch.set_num_threads(1)
    solver = DefaultSolver()
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "elements plane forward_dBi back_dBi peak_offset_deg rejection_dB fine_dB copolar_dB".split()
    )
    for n in ORDER:
        deck = (ROOT / f"benchmarks/nbs/free/yagi_{n:02}.nec").read_text().splitlines()
        if not deck[-2].startswith("RP "):
            raise ValueError("missing pattern")
        # Both cuts use the same currents. RP option 1000 separates theta and phi.
        deck[-2:-1] = ["RP 0 1 1081 1000 90 0 0 .25", "RP 0 721 1 1000 0 180 .25 0"]
        pair = solver.simulate("\n".join(deck) + "\n").results
        if not all(r.frequency_mhz == 400 for r in pair):
            raise ValueError("frequency")
        (e,), (h,) = (r.observations for r in pair)
        np.testing.assert_array_equal(e.points[:, 1], np.arange(1081) / 4)
        np.testing.assert_array_equal(h.points[:, 0], np.arange(721) / 4)
        if not ((e.points[:, 0] == 90).all() and (h.points[:, 1] == 180).all()):
            raise ValueError("cut geometry")
        forward = e.pattern.total_db[0]
        for plane, obs, start in (("E", e, 360), ("H", h, 0)):
            if not obs.grid.vertical_horizontal or obs.grid.directive:
                raise ValueError("expected theta/phi power gains")
            rear = obs.pattern.total_db[start:]
            coarse = rear[::4]
            co = obs.pattern.second_db[start::4]
            out.writerow(
                [
                    n,
                    plane,
                    forward,
                    coarse[90],
                    abs(int(np.argmax(coarse)) - 90),
                    forward - max(coarse),
                    forward - max(rear),
                    e.pattern.second_db[0] - max(co),
                ]
            )
            sys.stdout.flush()


def draw(rows):
    """A paired dot plot of the cut perpendicular to the elements."""
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="760" height="368" viewBox="0 0 760 368" role="img" aria-labelledby="title desc">',
        '<title id="title">Front-to-rear ratio at 400 MHz in the H plane</title>',
        '<desc id="desc">Each row compares the highest rear lobe in the NBS plot to Antsolve, in increasing order of boom length. The three-element antenna has the largest disagreement.</desc>',
        '<rect width="760" height="368" rx="18" fill="#0c2032"/>',
        '<g font-family="DejaVu Sans, sans-serif" text-anchor="middle" font-size="22">',
        f'<text x="24" y="39" fill="{TEXT}" font-size="25" font-weight="700" text-anchor="start">Front-to-rear ratio in the H plane</text>',
        f'<text x="734" y="39" fill="{MUTED}" text-anchor="end">400 MHz</text>',
    ]

    def label(x, y, text, color=TEXT):
        parts.append(f'<text x="{x}" y="{y}" fill="{color}">{text}</text>')

    def position(db):
        return 238 + 21.5 * (db - 8)

    def circle(x, y):
        parts.append(f'<circle cx="{x:.2f}" cy="{y}" r="6.5" fill="{MEASURED}"/>')

    def square(x, y):
        parts.append(
            f'<rect x="{x - 6:.2f}" y="{y - 6}" width="12" height="12" fill="{PREDICTED}"/>'
        )

    label(54, 82, "Boom", MUTED)
    label(150, 82, "Elements", MUTED)
    circle(549, 74)
    label(590, 82, "NBS", MEASURED)
    square(644, 74)
    label(702, 82, "Antsolve", PREDICTED)
    for db in (8, 12, 16, 20):
        x = position(db)
        label(x, 82, f"{db} dB", MUTED)
        parts.append(f'<path d="M{x} 96 V350" stroke="{LINE}" stroke-width="2"/>')
    for i, (span, n, read, model) in enumerate(rows):
        y = 116 + 43 * i
        a, b = position(read), position(model)
        label(54, y + 8, f"{span}λ")
        label(150, y + 8, n)
        parts.append(
            f'<path d="M{a:.2f} {y - 5} L{b:.2f} {y + 5}" stroke="{MUTED}" stroke-width="3"/>'
        )
        circle(a, y - 5)
        square(b, y + 5)
        label(580, y + 8, f"{read:.1f}", MEASURED)
        label(692, y + 8, f"{model:.1f}", PREDICTED)
    parts.append("</g></svg>")
    return "\n".join(parts) + "\n"


def check(write=False):
    with (HERE / "sector.csv").open() as f:
        records = list(csv.DictReader(f))
    with (ROOT / "compatibility/validation/evidence/nbs.csv").open() as f:
        nominal = {
            int(r["elements"]): r for r in csv.DictReader(f) if r["solver"] == "default"
        }
    back = {}
    step, polarization = [], []
    h_plane = []
    for row, ((n, plane), peaks) in zip(records, measurements(), strict=True):
        if (n, plane) != (int(row["elements"]), row["plane"]):
            raise ValueError("expected both planes for each array")
        fwd, aft, level, fine, co = (
            float(row[k])
            for k in (
                "forward_dBi",
                "back_dBi",
                "rejection_dB",
                "fine_dB",
                "copolar_dB",
            )
        )
        previous_back = back.setdefault(n, aft)
        if not (
            all(map(math.isfinite, (fwd, aft, level, fine, co)))
            and abs(fwd - float(nominal[n]["antenna_dBi"])) < 1e-6
            and abs(aft - previous_back) < 1e-8
            and 0 <= int(row["peak_offset_deg"]) <= 90
            and 0 < fine <= level + 1e-9
            and level <= fwd - aft + 1e-8
        ):
            raise ValueError(f"check {n} {plane} sector")
        if n in (3, 5) and abs(fwd - aft - float(nominal[n]["front_back_db"])) > 1e-6:
            raise ValueError("unexpected direct rear gain")
        step.append(abs(level - fine))
        polarization.append(abs(level - co))
        if plane == "H":
            h_plane.append((nominal[n]["boom"], n, min(peaks), level))
        print(
            f"Yagi {n:2} {plane}: peaks {peaks[0]:5.2f} {peaks[1]:5.2f}, "
            f"rejection read {min(peaks):5.2f}, modeled {level:5.2f} dB"
        )
    print(
        f"Largest grid and polarization changes {max(step):.4f}, {max(polarization):.4f} dB"
    )
    svg = draw(h_plane)
    if write:
        TARGET.write_text(svg, encoding="utf-8")
    if TARGET.read_text(encoding="utf-8") != svg:
        raise ValueError(
            "regenerate with python -m research.validation.yagi.sector --write"
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--solve", action="store_true")
    action.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.solve:
        solve()
    else:
        check(write=args.write)
