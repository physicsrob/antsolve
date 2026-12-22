"""Draw the change between the two short NBS Yagis from the saved comparisons."""

import argparse
import csv
from math import isclose
from pathlib import Path

from .change import CASES, ROOT

HERE = Path(__file__).resolve().parent
TARGET = ROOT / "docs/figures/yagi-comparison.svg"
MEASURED, PREDICTED = "#ffb574", "#62efd1"
TEXT, MUTED, LINE = "#f2f8ff", "#b4ccdb", "#385567"


def changes():
    """Pair matching designs and verify against the earlier full angular scans."""
    with (ROOT / "compatibility/validation/evidence/nbs.csv").open() as src:
        original = {
            int(r["elements"]): r
            for r in csv.DictReader(src)
            if r["solver"] == "default"
        }
    metrics = ("NBS_dBd", "NBS_front_back_db")
    values = {
        "range": tuple(float(original[5][k]) - float(original[3][k]) for k in metrics)
    }
    with (HERE / "change.csv").open() as src:
        records = list(csv.DictReader(src))
    if [(r["case"], int(r["elements"])) for r in records] != [
        (key, n) for key in CASES for n in (3, 5)
    ]:
        raise ValueError("expected the 3- and 5-element pair for every setup")
    for a, b in zip(records[::2], records[1::2], strict=True):
        for row in (a, b):
            forward, back, ratio = (
                float(row[k]) for k in ("forward_dBi", "back_dBi", "front_back_db")
            )
            if not isclose(forward - back, ratio, abs_tol=1e-10):
                raise ValueError("check 180 degree gain")
            if row["case"] == "original":
                prior = original[int(row["elements"])]
                if (
                    max(
                        abs(forward - float(prior["antenna_dBi"])),
                        abs(ratio - float(prior["front_back_db"])),
                    )
                    > 1e-6
                ):
                    raise ValueError("disagreement with earlier full patterns")
        values[a["case"]] = tuple(
            float(b[k]) - float(a[k]) for k in ("forward_dBi", "front_back_db")
        )
    return values


def draw(values):
    out = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="760" height="464" viewBox="0 0 760 464" role="img" aria-labelledby="title desc">',
        '<title id="title">The effect of changing from three to five elements at 400 MHz</title>',
        '<desc id="desc">The range and Antsolve agree about forward gain. They disagree on which antenna rejects a signal from behind more strongly relative to the front.</desc>',
        '<rect width="760" height="464" rx="18" fill="#0c2032"/>',
        '<g font-family="DejaVu Sans, sans-serif">',
    ]

    def label(x, y, s, size=22, c=TEXT, align="start", weight=400):
        out.append(
            f'<text x="{x:g}" y="{y:g}" font-size="{size}" fill="{c}" stroke="#0c2032" stroke-width="4" paint-order="stroke" text-anchor="{align}" font-weight="{weight}">{s}</text>'
        )

    def line(x1, y1, x2, y2, color, w=2):
        out.append(
            f'<path d="M{x1:.2f} {y1:.2f} L{x2:.2f} {y2:.2f}" stroke="{color}" stroke-width="{w}" stroke-linecap="round"/>'
        )

    for count, middle, left in ((3, 95, 183), (5, 470, 591)):
        wires = []
        path = ROOT / f"benchmarks/nbs/free/yagi_{count:02}.nec"
        for raw in path.read_text().splitlines():
            c = raw.split()
            if c[0] == "GW" and (c[1] == "1" or int(c[1]) > 4):
                wires.append((float(c[3]), float(c[4]), float(c[7])))
        wires.sort()
        if len(wires) != count:
            raise ValueError("element count")
        span = wires[-1][0] - wires[0][0]

        def x(pos):
            return middle + 280 * (pos - wires[0][0] - span / 2)

        line(x(wires[0][0]), 83, x(wires[-1][0]), 83, "#7496aa", 3)
        for p, y, z in wires:
            line(x(p), 83 + 280 * y, x(p), 83 + 280 * z, TEXT, 5)
        label(left, 77, f"{count} elements", 23, TEXT, weight=700)
        label(left, 110, f"{span * 100:.0f} cm boom", 22, MUTED)
    line(26, 161, 734, 161, LINE)
    origin, scale = 279, 49
    for y, heading, idx in ((197, "Forward gain", 0), (332, "Front-to-back ratio", 1)):
        label(25, y, heading, 23, TEXT, weight=700)
        for tick in (0, 2, 4, 6, 8):
            x = origin + scale * tick
            line(x, y + 15, x, y + 92, "#94afc0" if tick == 0 else LINE)
        for offset, who, key, color in (
            (35, "NBS", "range", MEASURED),
            (73, "Antsolve", "original", PREDICTED),
        ):
            v = values[key][idx]
            label(26, y + offset + 7, who, 21, color)
            a = origin + v * scale
            out.append(
                f'<rect x="{min(a, origin):.2f}" y="{y + offset - 9}" width="{abs(v) * scale:.2f}" height="18" rx="3" fill="{color}"/>'
            )
            s = (f"{v:+g}" if key == "range" else f"{v:+.2f}").replace("-", "−")
            label(
                a + 11 if v > 0 else a - 10,
                y + offset + 7,
                f"{s} dB",
                21,
                color,
                "start" if v > 0 else "end",
                700,
            )
    label(origin, 448, "0 dB", 18, MUTED, "middle")
    label(730, 448, "Change from three to five elements", 18, MUTED, "end")
    out.append("</g></svg>")
    return "\n".join(out) + "\n"


def check():
    values = changes()
    if TARGET.read_text() != draw(values):
        raise ValueError(
            "regenerate the Yagi comparison with python -m research.validation.yagi.figure --write"
        )
    for name, (gain, ratio) in values.items():
        print(f"Yagi {name}, forward {gain:+.3f} dB, front-to-back {ratio:+.3f} dB")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write:
        TARGET.write_text(draw(changes()), encoding="utf-8")
    check()
