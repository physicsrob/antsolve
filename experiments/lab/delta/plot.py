"""Render the central comparison directly from the stored dipole curves."""

from html import escape
from pathlib import Path
import sys

from .curves import HERE, read, tracks

INK = "#173348"
GREY = "#546878"
CASES = (("sheet", "#005d62", ""), ("tips4", "#758020", "9 5"), ("tips8", "#db7514", "3 4"))
POINTS = (("miller_burke", "#84416e"), ("jiao", "#235adb"))


def draw(folder):
    data = read(folder / "ordinates.csv")
    curves = tracks(folder)
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1140" height="600" viewBox="0 0 1140 600">',
        "<title>Input admittance of a 203.2 mm insulated dipole</title>",
        "<desc>Exposing metal at the tips shifts the peaks right. The calculated "
        "susceptance trough remains deeper than in either published plot.</desc>",
        '<rect width="1140" height="600" fill="#ffffff"/>',
        '<g font-family="DejaVu Sans, sans-serif">',
    ]

    def text(x, y, label, size=15, colour=INK, where="start", bold=False):
        weight = 700 if bold else 400
        svg.append(
            f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{where}" fill="{colour}" '
            f'font-size="{size}" font-weight="{weight}">{escape(label)}</text>'
        )

    def line(x, y, a, b, color, width=1, dash=""):
        style = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<path d="M{x:.2f},{y:.2f} L{a:.2f},{b:.2f}" fill="none" stroke="{color}" '
            f'stroke-width="{width}"{style}/>'
        )

    def marker(x, y, kind, color):
        if kind == "jiao":
            svg.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4.6" fill="{color}"/>')
        else:
            svg.append(
                f'<rect x="{x - 4:.2f}" y="{y - 4:.2f}" width="8" height="8" '
                f'fill="white" stroke="{color}" stroke-width="2.2"/>'
            )

    text(62, 40, "Insulated dipole  ·  203.2 mm", 25, bold=True)
    text(62, 78, "Antsolve", bold=True)
    for x, (_, color, dash), label in zip(
        (146, 295, 463), CASES, ("Flush", "4 mm bare", "8 mm bare"), strict=True
    ):
        line(x, 73, x + 42, 73, color, 3, dash)
        text(x + 52, 78, label)
    for x, (kind, color), label in zip(
        (733, 959), POINTS, ("Miller & Burke", "Jiao et al."), strict=True
    ):
        line(x - 16, 73, x + 16, 73, color, 1.5)
        marker(x, 73, kind, color)
        text(x + 24, 78, label)
    for part, label, x0, ticks in [
        ("G", "Conductance G  (mS)", 65, range(0, 19, 3)),
        ("B", "Susceptance B  (mS)", 635, range(-8, 13, 4)),
    ]:

        def px(x):
            return x0 + (x - 0.36) * 470 / 0.15

        def py(y):
            return 477 - (y - ticks[0]) * 345 / (ticks[-1] - ticks[0])

        text(x0, 116, label, 18, bold=True)
        for tick in ticks:
            y = py(tick)
            line(x0, y, x0 + 470, y, "#a0aeb7" if not tick else "#dbe2e7")
            text(x0 - 13, y + 5, str(tick).replace("-", "−"), 14, GREY, "end")
        for idx in range(6):
            ratio = 0.36 + 0.03 * idx
            x = px(ratio)
            line(x, 132, x, 477, "#e8edf0")
            text(x, 501, f"{ratio:.2f}", 14, GREY, "middle")
        text(x0 + 235, 529, "Length in free-space wavelengths", 15, GREY, "middle")
        for name, color, dash in CASES:
            points = []
            for idx in range(181):
                ratio = 0.36 + 0.15 * idx / 180
                value = curves[name](ratio)
                y = value.real if part == "G" else value.imag
                points.append(f"{px(ratio):.2f},{py(y):.2f}")
            style = f' stroke-dasharray="{dash}"' if dash else ""
            svg.append(
                f'<polyline points="{" ".join(points)}" fill="none" stroke="{color}" '
                f'stroke-width="3.1" stroke-linejoin="round"{style}/>'
            )
        for kind, color in POINTS:
            for r in data:
                if (r["plot"], r["source"], r["component"], r["band"]) != (
                    kind,
                    "measurement",
                    part,
                    "central",
                ):
                    continue
                u, v = float(r["x"]), float(r["read_mS"])
                dx, dy = float(r["dx"]), float(r["dy_mS"])
                x, y = px(u), py(v)
                line(px(u - dx), y, px(u + dx), y, color, 1.4)
                for xx in (px(u - dx), px(u + dx)):
                    line(xx, y - 3, xx, y + 3, color, 1.4)
                line(x, py(v - dy), x, py(v + dy), color, 1.4)
                marker(x, y, kind, color)
    text(
        62,
        574,
        "Bare lengths are per tip. Horizontal bars show plot-reading uncertainty. Vertical allowances fit inside the marks.",
        15,
        GREY,
    )
    return "\n".join([*svg, "</g>", "</svg>", ""])


if __name__ == "__main__":
    out = draw(HERE)
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(out)
    elif (HERE / "curves.svg").read_text() != out:
        raise ValueError("stale plot")
