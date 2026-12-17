"""Static SVG figures made only from the archived numeric rows, no plotting dependency."""

from html import escape
from math import log10
from statistics import median

from .report import ROOT, read, series

INK = "#132e3a"
MUTED = "#425b68"
LINE = "#d4e0e4"
TEAL = "#006d69"
RUST = "#b34520"
BLUE = "#2a598e"
GRAY = "#72838e"


class Chart:
    def __init__(self, height, title, description):
        self.parts = [
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 900 {height}" width="900" height="{height}" role="img" aria-labelledby="title desc">',
            f'<title id="title">{escape(title)}</title><desc id="desc">{escape(description)}</desc>',
            '<rect width="100%" height="100%" fill="white"/>',
            '<g font-family="DejaVu Sans, Arial, sans-serif">',
        ]
        self.text(26, 34, title, 21, INK, "start", 700)
        self.text(26, 59, description, 14, MUTED)

    def text(self, x, y, value, size=13, color=INK, anchor="start", weight=400):
        self.parts.append(
            f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" font-weight="{weight}" fill="{color}">{escape(value)}</text>'
        )

    def line(self, x0, y0, x1, y1, color=LINE, w=1):
        self.parts.append(
            f'<path fill="none" stroke="{color}" stroke-width="{w}" d="M{x0} {y0} L{x1} {y1}"/>'
        )

    def rect(self, x, y, w, h, color):
        self.parts.append(
            f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" fill="{color}"/>'
        )

    def dot(self, x, y, color, r=3.6):
        self.parts.append(
            f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" stroke="white" stroke-width="1.2" fill="{color}"/>'
        )

    def save(self, name):
        out = ROOT / "research/figures"
        out.mkdir(exist_ok=True, parents=True)
        (out / (name + ".svg")).write_text("\n".join([*self.parts, "</g>", "</svg>"]) + "\n")


def band():
    chart = Chart(
        448,
        "What changes when the objective spans a band?",
        "Three-element Yagi, forward realized gain in dBi. PyNEC evaluated each design at 101 frequencies.",
    )
    data = read("robustness")
    a, b = [
        [
            r
            for r in data
            if r["example"] == "yagi" and r["study"] == "frequency" and r["state"] == state
        ]
        for state in ["initial", "final"]
    ]
    c = [r for r in read("band") if r["example"] == "yagi" and r["n"] == "21"]

    def xy(i, db):
        return 67 + 7.91 * i, 119 + (10 - db) * 17.4

    for n in [-4, -2, 0, 2, 4, 6, 8, 10]:
        x, y = xy(0, n)
        chart.line(x, y, 858, y, MUTED if n == 0 else LINE)
        chart.text(52, y + 4, str(n), 13, MUTED, "end")
    for n in range(0, 101, 10):
        x, y = xy(n, -5)
        chart.line(x, y, x, y + 5, MUTED)
        chart.text(x, y + 22, str((n - 50) // 5) + "%", 13, MUTED, "middle")
    chart.line(67, 380, 858, 380, MUTED)
    chart.text(462, 432, "Frequency offset from 299.792458 MHz", 14, INK, "middle")
    for rows, label, x, color, dash in [
        (a, "Initial design", 67, GRAY, "7 5"),
        (b, "One-frequency objective", 270, RUST, ""),
        (c, "11-frequency objective", 566, TEAL, ""),
    ]:
        points = " ".join(
            "%.2f,%.2f" % xy(i, db) for i, db in enumerate(series(rows, "realized_dbi"))
        )
        style = f' stroke-dasharray="{dash}"' if dash else ""
        chart.parts.append(
            f'<polyline points="{points}" fill="none" stroke="{color}" stroke-width="3" stroke-linejoin="round"{style}/>'
        )
        chart.line(x, 89, x + 28, 89, color, 3)
        chart.text(x + 36, 94, label, 14, color, "start", 700)
        for i, r in enumerate(rows):
            if (rows is b and i == 50) or (rows is c and r["training"] == "True"):
                chart.dot(*xy(i, float(r["realized_dbi"])), color, 4.6)
                chart.dot(x + 14, 89, color, 4.4)
    chart.save("band")


def phases():
    chart = Chart(
        458,
        "Where the CPU time goes",
        "Share of elapsed time in PyNEC through currents. Each bar represents a full solve without pattern sampling.",
    )
    colors = ["#b06a22", TEAL, BLUE, "#d9e2e7"]
    for x, label, color in zip(
        (27, 205, 335, 495),
        ("Ground setup", "Matrix fill", "Factorization", "Other work"),
        colors,
        strict=True,
    ):
        chart.rect(x, 80, 14, 14, color)
        chart.text(x + 21, 92, label, 14, INK)
    data = read("scale")
    for offset, g, heading in [(27, -1, "Free space"), (468, 2, "Sommerfeld–Norton ground")]:
        chart.text(offset, 133, heading, 16, INK, "start", 700)
        chart.text(offset + 54, 159, "N", 12, MUTED, "end")
        chart.text(offset + 70, 159, "0%", 12, MUTED)
        chart.text(offset + 310, 159, "100%", 12, MUTED, "end")
        chart.text(offset + 393, 159, "Wall", 12, MUTED, "end")
        for j, n in enumerate([16, 32, 64, 128, 256, 512, 1024, 2048, 4096]):
            rows = [
                r
                for r in data
                if r["n"] == str(n)
                and r["gn"] == str(g)
                and int(r["trial"])
                and r["with_pattern"] == "False"
            ]
            total = median(series(rows, "total"))
            weights = [median(series(rows, k)) / total for k in ("ground", "assembly", "factor")]
            weights.append(max(0, 1 - sum(weights)))
            y = 172 + j * 28
            chart.text(offset + 54, y + 14, f"{n:,}", 13, MUTED, "end")
            x = offset + 70
            for w, color in zip(weights, colors, strict=True):
                width = 240 * w / sum(weights)
                chart.rect(x, y, width, 18, color)
                x += width
            wall = f"{total:.2f} s" if total >= 1 else f"{1000 * total:.3g} ms"
            chart.text(offset + 393, y + 14, wall, 13, INK, "end")
    chart.text(
        27,
        442,
        "Medians after the first run. The 4,096-segment row has just one post-warmup observation.",
        12,
        MUTED,
    )
    chart.save("phases")


def ground():
    chart = Chart(
        482,
        "How much does the ground model change the feed impedance?",
        "Relative difference from the direct spectral calculation, in percent. One soil, three dipole angles, nine clearances.",
    )
    data = read("spectral")
    legend = [("0", "Horizontal", RUST), ("45", "45° tilt", BLUE), ("90", "Vertical", TEAL)]
    for x, (_, label, color) in zip((26, 192, 327), legend, strict=True):
        chart.line(x, 87, x + 28, 87, color, 2.5)
        chart.dot(x + 14, 87, color, 4.2)
        chart.text(x + 38, 92, label, 14, color, "start", 700)
    for start, key, label in [
        (83, "simple_rel", "GN 0   Reflection coefficients"),
        (521, "gn2_rel", "GN 2   Sommerfeld–Norton"),
    ]:
        chart.text(start, 128, label, 16, INK, "start", 700)

        def x(v):
            return start + 334 * log10(v / 5) / log10(400)

        def y(percent):
            return 167 + 32 * (3 - log10(percent))

        for i in range(-4, 4):
            q = 10.0**i
            yy = y(q)
            chart.line(start, yy, start + 334, yy, MUTED if i == 0 else LINE)
            chart.text(start - 9, yy + 4, f"{q:g}%", 12, MUTED, "end")
        for pos in (5, 10, 25, 50, 100, 250, 500, 1000, 2000):
            xx = x(pos)
            chart.line(xx, 391, xx, 397, MUTED)
            chart.text(xx, 412, str(pos), 12, MUTED, "middle")
        for angle, _, color in legend[::-1]:
            pts = [
                (x(float(r["clearance_m"]) * 1000), y(100 * float(r[key])))
                for r in data
                if r["angle"] == angle
            ]
            for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
                chart.line(x0, y0, x1, y1, color, 2)
            for xx, yy in pts:
                chart.dot(xx, yy, color, 4.5)
    chart.text(458, 442, "Height of the lowest point above ground, mm", 14, INK, "middle")
    chart.text(
        26,
        469,
        "Both axes use logarithmic scales. Lines join discrete calculations. The comparison measures solver differences.",
        12,
        MUTED,
    )
    chart.save("ground")


if __name__ == "__main__":
    ground()
    band()
    phases()
