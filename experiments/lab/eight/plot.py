"""Plot the measured marker rectangles and two smooth Maxwell predictions."""

from html import escape
from pathlib import Path
import sys

from ..fixture.check import MHZ_PER_UNIT, read, zero
from .check import HERE, PLOT, predictions

INK, SOFT, GRID = "#102F43", "#415F73", "#DCE5EA"
DOT, LINE, SCALE = "#AB3B13", "#1259AE", "#087464"
FIGURE = HERE.parents[2] / "docs/figures/coated-dipole.svg"


def chart():
    _, curve, _ = predictions(HERE / "predictions.csv")
    points = read(PLOT)
    measured = zero(points)[0]
    s = curve.crossing() / measured
    left, right = 77, 831
    low, high = 530, 760

    def axis(mhz):
        return left + (right - left) * (mhz - low) / (high - low)

    out = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="870" height="711" viewBox="0 0 870 711" role="img" aria-labelledby="t d">',
        '<title id="t">How much does fitting the zero tell us?</title>',
        '<desc id="d">The 203.2 mm model and a scaled 200.1 mm model both overpredict peak conductance. Rescaling aligns the zero with the measured marker but makes the error above resonance larger near 673 MHz. Orange bars show the reading intervals on each axis.</desc>',
        '<rect width="870" height="711" fill="white" rx="8"/>',
        '<g font-family="DejaVu Sans, sans-serif" font-size="15">',
    ]

    def text(x, y, value, *, anchor="start", color=INK, size=15, bold=False):
        out.append(
            f'<text x="{x:.2f}" y="{y:.2f}" fill="{color}" font-size="{size}" font-weight="{700 if bold else 400}" text-anchor="{anchor}">{escape(str(value))}</text>'
        )

    def line(x, y, a, b, color=GRID, width=1, dash=False):
        style = ' stroke-dasharray="8 5"' if dash else ""
        out.append(
            f'<path d="M{x:.2f} {y:.2f} L{a:.2f} {b:.2f}" stroke="{color}" stroke-width="{width}"{style} fill="none"/>'
        )

    def marker(x, y, w, h):
        out.append(
            f'<rect x="{x - w:.2f}" y="{y - h:.2f}" width="{2 * w:.2f}" height="{2 * h:.2f}" fill="#FFE1C9" stroke="{DOT}" stroke-width="1"/>'
        )
        out.append(
            f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4.1" fill="{DOT}" stroke="white" stroke-width="1"/>'
        )

    text(29, 37, "What if we scale the model to match resonance?", size=23, bold=True)
    line(31, 71, 71, 71, LINE, 3)
    text(83, 76, "203.2 mm", bold=True, color=LINE)
    line(223, 71, 263, 71, SCALE, 3, True)
    text(275, 76, f"Scaled to {203.2 * s:.1f} mm", bold=True, color=SCALE)
    marker(536, 71, 24, 2)
    text(575, 76, "1982 graph readings", bold=True, color=DOT)
    for part, top, ylo, yhi, ticks, title in (
        ("G", 130, 0, 19, (0, 4, 8, 12, 16), "Conductance  G  (mS)"),
        ("B", 407, -8, 12, (-8, -4, 0, 4, 8, 12), "Susceptance  B  (mS)"),
    ):

        def height(y, top=top, ylo=ylo, yhi=yhi):
            return top + 200 * (yhi - y) / (yhi - ylo)

        text(30, top - 21, title, bold=True, size=18)
        for f in range(550, 751, 25):
            x = axis(f)
            line(x, top, x, top + 200)
            if part == "B":
                text(x, top + 224, f, anchor="middle", color=SOFT)
        for y in ticks:
            h = height(y)
            line(left, h, right, h, "#8498A5" if y == 0 else GRID, 1.3 if y == 0 else 1)
            text(left - 13, h + 5, str(y).replace("-", "−"), anchor="end", color=SOFT)
        for scale, color, sd in ((1.0, LINE, ""), (s, SCALE, ' stroke-dasharray="8 5"')):
            coords = []
            for i in range(481):
                f = low + (high - low) * i / 480
                value = curve(scale * f / MHZ_PER_UNIT)
                y = height(value.real if part == "G" else value.imag)
                coords.append(f"{axis(f):.2f},{y:.2f}")
            out.append(
                f'<polyline fill="none" stroke="{color}" stroke-width="2.9"{sd} points="{" ".join(coords)}"/>'
            )
        for p in points:
            f = p.x * MHZ_PER_UNIT
            if low <= f <= high and part == p.part:
                marker(
                    axis(f),
                    height(p.y),
                    axis(f + p.dx * MHZ_PER_UNIT) - axis(f),
                    height(p.y - p.dy) - height(p.y),
                )
        if part == "G":
            line(419, 145, 457, 145, SOFT)
            text(466, 151, "Both peaks stay above 17 mS", color=SOFT, bold=True)
        else:
            x = axis(0.45633 * MHZ_PER_UNIT)
            line(x, height(-4.729) - 8, x, 489, SOFT)
            line(x, 489, x + 23, 466, SOFT)
            text(x - 45, 437, "At 673 MHz", color=INK, bold=True)
            text(x + 34, 466, "Read    −4.73 mS", color=DOT, bold=True)
            text(x + 34, 488, "Model  −6.29 mS", color=LINE)
            text(x + 34, 510, "Scaled −6.46 mS", color=SCALE)
    text(
        (left + right) / 2,
        663,
        "Frequency for the printed 8-inch antenna (MHz)",
        anchor="middle",
        size=16,
        bold=True,
    )
    text(
        435,
        694,
        "Orange rectangles show the range of readings from the scan. Laboratory uncertainty is unknown.",
        anchor="middle",
        color=SOFT,
        size=14,
    )
    return "\n".join(out + ["</g>", "</svg>", ""])


if __name__ == "__main__":
    graphic = chart()
    if len(sys.argv) == 2:
        Path(sys.argv[1]).write_text(graphic, encoding="utf-8")
    elif graphic != FIGURE.read_text(encoding="utf-8"):
        raise ValueError("figure and recorded predictions differ")
