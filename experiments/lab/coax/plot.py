"""Compare displaced zero crossings and the upper shoulder from stored data."""

from pathlib import Path
import sys

from ..delta.curves import read
from .curves import HERE, tracks

INK = "#163347"
GREY = "#526973"


def draw(folder):
    curves = tracks(folder)
    rows = read(folder / "ordinates.csv")
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="505" viewBox="0 0 1000 505">',
        "<title>Reporting delay can match a zero while missing the high-frequency shoulder</title>",
        "<desc>At each apparent resonance a translated curve passes through the measurement marker. Further to the right both translated curves dip below either set of markers.</desc>",
        '<rect width="1000" height="505" fill="white"/>',
        '<g font-family="DejaVu Sans, sans-serif">',
    ]

    def text(x, y, label, size=15, colour=INK, anchor="start", weight=400):
        svg.append(
            f'<text x="{x}" y="{y}" font-size="{size}" text-anchor="{anchor}" fill="{colour}" font-weight="{weight}">{label}</text>'
        )

    def line(x, y, u, v, colour, width=1):
        svg.append(
            f'<path d="M{x:.2f},{y:.2f}L{u:.2f},{v:.2f}" fill="none" stroke="{colour}" stroke-width="{width}"/>'
        )

    def px(x):
        return 70 + 900 * (x - 0.395) / 0.1

    def py(y):
        return 420 - 16 * (y + 8)

    text(55, 37, "Where the predicted susceptance crosses zero", 24, weight=700)
    for y in range(-8, 13, 4):
        line(70, py(y), 970, py(y), "#acbac4" if y == 0 else "#dce3e8", 1.5 if y == 0 else 1)
        text(57, py(y) + 5, str(y).replace("-", "−"), 14, GREY, "end")
    for i in range(40, 50):
        x = px(i / 100)
        line(x, 100, x, 420, "#e5eaee")
        text(x, 441, f"{i / 100:.2f}", 14, GREY, "middle")
    text(55, 76, "B (mS)", 15, weight=700)
    for name, label, x, colour, dash in [
        ("continuation", "Aperture", 155, "#005b61", ""),
        ("plane-6.35", "−6.35 mm", 318, "#806085", "10 4"),
        ("plane-12.7", "−12.7 mm", 487, "#c46713", "3 4"),
    ]:
        points = []
        for i in range(201):
            u = 0.395 + i * 0.0005
            points.append(f"{px(u):.2f},{py(curves[name](u).imag):.2f}")
        style = f' stroke-dasharray="{dash}"' if dash else ""
        stroke = f'fill="none" stroke="{colour}" stroke-width="3" stroke-linejoin="round"{style}'
        svg.append(f'<polyline points="{" ".join(points)}" {stroke}/>')
        svg.append(f'<path d="M{x},71h40" {stroke}/>')
        text(x + 49, 76, label)

    def mark(x, y, dx, colour, round_mark):
        line(x - dx, y, x + dx, y, colour, 1.4)
        for a in (x - dx, x + dx):
            line(a, y - 3, a, y + 3, colour, 1.4)
        if round_mark:
            svg.append(f'<circle cx="{x}" cy="{y}" r="4.6" fill="{colour}"/>')
        else:
            svg.append(
                f'<rect x="{x - 4}" y="{y - 4}" width="8" height="8" fill="white" stroke="{colour}" stroke-width="2"/>'
            )

    for name, label, x, colour in [
        ("burke", "Burke", 700, INK),
        ("jiao", "Jiao et al.", 845, "#235adb"),
    ]:
        mark(x, 71, 18, colour, name == "jiao")
        text(x + 26, 76, label)
        for row in rows:
            if row["plot"] == name and row["component"] == "B" and 0.395 < float(row["x"]) < 0.495:
                mark(
                    px(float(row["x"])),
                    py(float(row["read_mS"])),
                    9000 * float(row["dx"]),
                    colour,
                    name == "jiao",
                )
    text(520, 465, "Full length in free-space wavelengths", 15, GREY, "middle")
    text(
        55,
        491,
        "Bars show graph-reading uncertainty in frequency. The vertical allowance fits within each symbol.",
        14,
        GREY,
    )
    return "\n".join([*svg, "</g>", "</svg>", ""])


if __name__ == "__main__":
    out = draw(HERE)
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(out)
    elif (HERE / "curves.svg").read_text() != out:
        raise ValueError("stale plot")
