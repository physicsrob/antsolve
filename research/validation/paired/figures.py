"""Draw two comparisons from the same CSV rows as the numerical report."""

from argparse import ArgumentParser
from html import escape
from math import cos, pi, radians, sin

from .native import HERE, ROOT, rows
from .report import box_data, require, tube_errors

INK, LABEL, GRID = "#10293b", "#405b6b", "#c8d9dd"
TEAL, RUST, PAPER = "#006d67", "#ac4215", "#f6f9fa"
OUTPUT = ROOT / "docs/figures"


class Figure:
    def __init__(self, size, title, description):
        width, height = size
        self.parts = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
            f'viewBox="0 0 {width} {height}" role="img" aria-labelledby="title desc">',
            f'<title id="title">{escape(title)}</title>',
            f'<desc id="desc">{escape(description)}</desc>',
            f'<rect width="{width}" height="{height}" rx="16" fill="{PAPER}"/>',
            '<g font-family="Liberation Sans, Arial, sans-serif">',
        ]

    def label(self, x, y, text, size=18, fill=LABEL, anchor="middle", bold=False):
        weight = 700 if bold else 400
        self.parts.append(
            f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" fill="{fill}" '
            f'text-anchor="{anchor}" font-weight="{weight}">{escape(str(text))}</text>'
        )

    def path(self, points, color, width=1, *, dotted=False, fill="none"):
        path = " L".join(f"{x:.2f} {y:.2f}" for x, y in points)
        dash = ' stroke-dasharray="9 6"' if dotted else ""
        self.parts.append(
            f'<path d="M{path}" stroke="{color}" fill="{fill}" stroke-width="{width}"'
            f' stroke-linejoin="round"{dash}/>'
        )

    def dot(self, x, y, radius=5.5, fill=INK, outline=PAPER, width=2):
        self.parts.append(
            f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{radius}" fill="{fill}" '
            f'stroke="{outline}" stroke-width="{width}"/>'
        )

    def finish(self):
        return "\n".join([*self.parts, "</g>", "</svg>", ""])


def box(narrow):
    obs, dx, variants = box_data()
    default = variants["11", "8", "7.5"]["default"]
    freq = sorted(int(f) for pos, f in obs if pos == "center")
    a = Figure(
        (494, 707) if narrow else (900, 382),
        "A 60 mm monopole at the center of a metal cube",
        "Measurements at eight frequencies. Antsolve follows the conductance peak "
        "more closely. Both predict positive susceptance at the measured zero near 1140 MHz.",
    )
    if narrow:
        a.parts.append('<g transform="translate(-204 0)">')
    a.dot(218, 30, 7)
    a.label(236, 37, "Measured", 20, INK, "start", True)
    for name, x, color, dash in (
        ("NEC-2", 392, RUST, True),
        ("Antsolve", 553, TEAL, False),
    ):
        a.path([(x, 30), (x + 44, 30)], color, 4, dotted=dash)
        a.label(x + 55, 37, name, 20, color, "start", True)
    if narrow:
        a.parts.append("</g>")
    for left, name, part, low in (
        (62, "Conductance", "real", 0),
        (512, "Susceptance", "imag", -20),
    ):
        if narrow:
            a.parts.append(
                f'<g transform="translate({87 - left} {0 if part == "real" else 322})">'
            )

        def x(f):
            return left + (f - 1060) * 1.22

        def y(ms):
            return 309 - (ms - low) * 4.1

        a.label(left, 81, name + "  (mS)", 21, INK, "start", True)
        for level in range(low, low + 51, 10):
            a.path(
                [(left, y(level)), (x(1340), y(level))],
                "#859eaa" if level == 0 else GRID,
                1.6 if level == 0 else 1,
            )
            a.label(
                left - 12, y(level) + 6, str(level).replace("-", "−"), 18, LABEL, "end"
            )
        for f in (1060, 1140, 1200, 1280, 1340):
            a.path([(x(f), 309), (x(f), 314)], LABEL)
            a.label(x(f), 335, f)
        a.label(x(1200), 363, "Frequency (MHz)", 18)
        for data, color, dashed in (
            (dx, RUST, True),
            (default, TEAL, False),
            (obs, INK, False),
        ):
            points = [(x(f), y(getattr(data["center", str(f)], part))) for f in freq]
            if data is obs:
                for u, v in points:
                    a.dot(u, v, 6.5)
            else:
                a.path(points, color, 3.8, dotted=dashed)
        if narrow:
            a.parts.append("</g>")
    return a.finish()


def feeder(narrow):
    samples = {
        int(r["deg_from_facing"]): float(r["axial_A_m"])
        for r in rows(HERE / "ring.csv")
    }
    require(
        set(samples) == set(range(0, 181, 5)) and all(z > 0 for z in samples.values()),
        "axial density",
    )
    ratio = samples[0] / samples[180]
    a = Figure(
        (554, 687) if narrow else (900, 346),
        "Current around the two tubes and error at the antenna terminals",
        f"Predicted axial current density is {ratio:.1f} times as high on the facing sides "
        "at the midpoint of the feed line. Resolving current around the tubes reduces "
        "the reflection error at four of the five measured lengths.",
    )
    if narrow:
        a.path([(24, 341), (530, 341)], GRID, 1.5)
        a.parts.append('<g transform="translate(105 0)">')
    else:
        a.path([(344, 22), (344, 324)], GRID, 1.5)
    a.label(172, 39, "Current on the tubes", 22, INK, bold=True)
    a.label(172, 68, "Simulated cross-section", 18)
    for side in (-1, 1):
        x = 172 + side * 71
        y = 175

        # Thickness encodes |J axial| about a fixed-radius circle.
        def edge(sign):
            points = []
            for angle in range(0, 361, 5):
                radius = 71 * 3.18 / 6.35 + sign * 22 * samples[min(angle, 360 - angle)]
                points.append(
                    (
                        x - side * radius * cos(radians(angle)),
                        y + radius * sin(radians(angle)),
                    )
                )
            return points

        a.path(edge(1) + edge(-1)[::-1], TEAL, 0, fill=TEAL)
    a.label(172, 111, f"{samples[0]:.2f} A/m", 18, TEAL, bold=True)
    for x in (137, 207):
        a.path([(172, 119), (x, 139), (x, 171)], INK, 1.4)
        a.dot(x, 175, 3.3, INK, PAPER, 1)
    a.path([(65, 175), (65, 232), (79, 243)], INK, 1.4)
    a.dot(65, 175, 3.3, INK, PAPER, 1)
    a.label(84, 251, f"{samples[180]:.2f} A/m", 18, INK, "start", True)
    a.label(172, 291, "The facing sides carry", 20, TEAL, bold=True)
    a.label(172, 316, f"{ratio:.1f}× as much per mm", 20, TEAL, bold=True)

    if narrow:
        a.parts.append('</g><g transform="translate(-344 341)">')
    a.label(373, 39, "Reflection error by half-length", 22, INK, "start", True)
    for x, caption, solid in [
        (381, "Uniform current", False),
        (586, "Current free to vary", True),
    ]:
        a.dot(x, 67, 6, TEAL if solid else PAPER, TEAL if solid else INK, 2.5)
        a.label(x + 15, 73, caption, 18, TEAL if solid else INK, "start")

    def position(error):
        return 474 + error * 2320

    for i in range(5):
        v = i * 0.04
        x = position(v)
        a.path([(x, 100), (x, 288)], GRID)
        a.label(x, 314, f"{v:.2f}")
    series = tube_errors()
    for i, beta in enumerate(series[0]):
        y = 115 + 39 * i
        a.label(452, y + 6, f"{beta * 360 / (2 * pi):.0f} mm", 18, LABEL, "end")
        x0, x3 = (position(series[m][beta]) for m in (0, 3))
        a.path([(x0, y), (x3, y)], "#8ca6ae", 3)
        a.dot(x0, y, 6, PAPER, INK, 2.5)
        a.dot(x3, y, 7.2, TEAL, PAPER, 1.5)
    if narrow:
        a.parts.append("</g>")
    return a.finish()


def render(write=False):
    for name, draw in (("monopole-box", box), ("feeder-current", feeder)):
        for suffix in ("", "-narrow"):
            path = OUTPUT / f"{name}{suffix}.svg"
            svg = draw(bool(suffix))
            if write:
                path.write_text(svg, encoding="utf-8")
            require(path.read_text(encoding="utf-8") == svg, f"stale figure {path}")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    render(parser.parse_args().write)
