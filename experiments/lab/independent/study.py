"""Reproduce graph readings and compare with the saved nominal coated-dipole sweep."""

import argparse
import csv
import io
from dataclasses import replace
from math import ceil
from pathlib import Path

from ..fixture.check import Sample, read, zero
from ..fixture.read_plots import Plot, burke, scale

HERE = Path(__file__).parent
LAB = HERE.parent

# Native JPEG pixel centers. The grid scale is different for G and B.
QEX = {
    4: ("G", (18, 38.5, 59.2, 80, 101, 122, 142.5, 163.1, 184.2, 204.7), 18, 2),
    5: ("B", (16, 35.9, 55, 74.4, 94, 113, 133, 152, 171.2, 191, 210.4), 12, 2),
    6: ("G", (18, 36.6, 55.7, 74, 93, 111.5, 130, 149, 167.8, 186.2, 204.7), 10, 1),
    7: ("B", (16, 40.2, 65, 89, 113, 138, 162, 186, 210.4), 8, 2),
}
X_TICKS = {
    "G": (45.6, 79.5, 113, 147, 181, 214.6, 248.6, 282.4, 316.4),
    "B": (38.1, 73, 108, 143.5, 178.6, 213.5, 248.6, 283.5, 318.6),
}


def qex(fig):
    component, ticks, top, dy = QEX[fig]
    dx = 0.1 if fig in (4, 5) else 0.2
    x = scale([(pix, k * dx) for k, pix in enumerate(X_TICKS[component])])
    y = scale([(pix, top - k * dy) for k, pix in enumerate(ticks)])
    return Plot((0, 0), x, y, 0, 0, 1.5)


# Blue symbols are separate from the nearly coincident dark and green curves.
# First and second negative points are on the high-frequency side.
MARKS = {
    4: {
        "trace": [("crest", 188, 29.5)],
        "OSU": [("left", 182.1, 100.2), ("highest", 187, 42.8), ("right", 194.3, 73.7)],
    },
    5: {
        "trace": [
            ("crest", 175, 32),
            ("zero", 185.4, 133),
            ("negative_1", 193, 195),
            ("minimum", 195, 196),
            ("negative_2", 199, 191),
        ],
        "OSU": [
            ("crest", 182, 35.4),
            ("positive", 185.6, 83.2),
            ("near_zero", 189.3, 133.3),
            ("negative_1", 192.7, 166.9),
            ("negative_2", 198.9, 179.2),
            ("negative_3", 205.9, 175.1),
        ],
    },
    6: {"trace": [("crest", 209, 37.5)], "OSU": [("high", 203, 57.8)]},
    7: {
        "trace": [("zero", 210, 113), ("minimum", 222, 149)],
        "OSU": [
            ("positive", 204.6, 99.7),
            ("near_zero", 208.4, 113.1),
            ("negative_1", 211.3, 122.2),
            ("negative_2", 216.4, 128.7),
        ],
    },
}
# AGARD uses the two local origins from fixture/read_plots.py. The continuous
# trace is the older calculation. Only crosses are explicitly labelled NEC.
AGARD = [
    ("G", "NEC", "high", 349.5, 87.5),
    ("B", "NEC", "near_zero", 345.5, 481),
    ("B", "NEC", "right", 381, 638),
    ("B", "Richmond-Newman", "zero", 343, 434),
    ("B", "Richmond-Newman", "minimum", 362, 677),
]


def readings():
    for fig, groups in MARKS.items():
        for source, points in groups.items():
            for feature, u, v in points:
                yield fig, QEX[fig][0], source, feature, qex(fig), u, v
    for component, source, feature, u, v in AGARD:
        yield 14, component, source, feature, replace(burke(component), px=3), u, v


def table():
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow("figure component source feature u v x read_mS dx dy_mS".split())
    for fig, component, source, feature, plot, u, v in readings():
        x, y = plot.read(u, v)
        dx, dy = plot.bounds()
        writer.writerow(
            (
                fig,
                component,
                source,
                feature,
                u,
                v,
                f"{x:.5f}",
                f"{y:.3f}",
                f"{ceil(dx * 1e5 + 0.5) / 1e5:.5f}",
                f"{ceil(dy * 1e3 + 0.5) / 1e3:.3f}",
            )
        )
    return out.getvalue()


def compare():
    for fig in (5, 7):
        samples = []
        for _, u, v in MARKS[fig]["OSU"]:
            plot = qex(fig)
            samples.append(Sample("B", *plot.read(u, v), *plot.bounds()))
        print(f"QEX {fig} blue zero and graph range", *(f"{x:.4f}" for x in zero(samples)))
        _, u, _ = next(row for row in MARKS[fig]["trace"] if row[0] == "zero")
        allowance = plot.bounds()[0]
        print(f"QEX {fig} computed zero {plot.x(u):.4f} +/- {allowance:.4f}")
    for name in ("burke", "jiao", "trace"):
        values = read(LAB / "fixture" / f"{name}.csv")
        print(name, "descending B zero and graph range", *(f"{x:.4f}" for x in zero(values)))
        if name in ("jiao", "trace"):
            shoulder = min((p for p in values if p.part == "B"), key=lambda p: abs(p.x - 0.466))
            print(f"  B near 0.466  {shoulder.y:+.3f} mS at {shoulder.x:.5f}")
    with (LAB / "delta" / "crossings.csv").open() as file:
        for row in csv.DictReader(file):
            if row["case"] in ("sheet", "inch"):
                print(row["case"], "B zero", row["x_zero"], "peak G", row["peak_mS"])
    with (LAB / "delta" / "base.csv").open() as file:
        data = {
            float(r["x"]): float(r["B_mS"]) for r in csv.DictReader(file) if r["case"] == "sheet"
        }
    print("x         nominal B    QEX trace B   QEX blue B (mS)")
    for x, label in zip((0.44, 0.46), ("negative_1", "negative_2")):
        values = []
        for source in ("trace", "OSU"):
            _, u, v = next(r for r in MARKS[5][source] if r[0] == label)
            ref, value = qex(5).read(u, v)
            if abs(ref - x) > qex(5).bounds()[0]:
                raise ValueError("nominal sample outside horizontal reading window")
            values.append(value)
        print(f"{x:.2f}      {data[x]:8.3f}       {values[0]:8.3f}       {values[1]:8.3f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--scans", type=Path)
    args = parser.parse_args()
    records = HERE / "landmarks.csv"
    if args.write:
        records.write_text(table())
    if table() != records.read_text():
        raise ValueError("saved graph readings have changed")
    compare()
    if args.scans:
        from .pixels import inspect

        inspect(args.scans)
