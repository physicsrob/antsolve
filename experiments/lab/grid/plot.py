"""Illustrate the cells refined along the pin and the measured frequency shifts."""

from html import escape

from .check import HERE, CONTINUUM, fields

INK, MUTED, GRID = "#123646", "#485f6c", "#d2e1e3"
TIP, MIDDLE, FEED = "#006c6d", "#355da0", "#9c451b"


def draw(results):
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="420" viewBox="0 0 1060 420" role="img" aria-labelledby="title desc">',
        '<title id="title">Where does the frequency error come from?</title>',
        '<desc id="desc">Refining four cells around the tip moves the reflection minimum up 45 MHz. Four cells mid-pin move it less than 1 MHz. On a fixed transverse grid the minimum approaches the continuum result as the axial cell count increases.</desc>',
        '<rect width="1060" height="420" fill="white"/>',
        '<g font-family="Liberation Sans, Arial, sans-serif">',
    ]

    def label(x, y, s, size=16, color=INK, anchor="start", weight=400):
        parts.append(
            f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" font-weight="{weight}" fill="{color}">{escape(s)}</text>'
        )

    def line(x1, y1, x2, y2, color=GRID, width=1, dashed=False):
        extra = ' stroke-dasharray="5,5"' if dashed else ""
        parts.append(
            f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="{width}"{extra}/>'
        )

    label(15, 32, "Which cells matter?", 21, weight=700)
    label(15, 60, "Each shaded interval is divided into eight.", 16, MUTED)
    label(607, 32, "Minimum reflection frequency", 21, weight=700)
    label(607, 60, "Refine all axial cells, keep the radii fixed.", 16, MUTED)
    x0, step = 113, 25
    label(x0, 109, "Plane", 15, MUTED, "middle")
    label(x0 + 10 * step, 109, "Tip", 15, MUTED, "middle")
    label(534, 109, "Shift", 15, MUTED, "end")
    rows = (("feed", FEED, 0, 2), ("middle", MIDDLE, 4, 8), ("tip", TIP, 8, 12))
    for n, (name, color, a, b) in enumerate(rows):
        y = 152 + 73 * n
        label(15, y + 6, name.capitalize(), 17, color, weight=700)
        parts.append(f'<rect x="{x0}" y="{y - 5}" width="250" height="10" fill="{INK}"/>')
        for j in range(12):
            x = x0 + step * j
            if a <= j < b:
                parts.append(
                    f'<rect x="{x}" y="{y - 20}" width="{step}" height="40" fill="{color}" fill-opacity=".25"/>'
                )
            line(x, y - 20, x, y + 20, GRID if j not in (0, 10) else INK, 2 if j in (0, 10) else 1)
            if a <= j < b:
                for k in range(1, 8):
                    xx = x + k * step / 8
                    line(xx, y - 20, xx, y + 20, color, 0.8)
        line(x0 + 12 * step, y - 20, x0 + 12 * step, y + 20)
        label(
            534,
            y + 6,
            f"{results[name] - results['n10']:+.2f} MHz".replace("-", "−"),
            17,
            color,
            "end",
            700,
        )
    label(15, 367, f"Coarse grid minimum   {results['n10']:,.2f} MHz", 17, weight=700)
    label(15, 394, "Pin length 31.25 mm, ten axial cells, 1.17 mm radius.", 15, MUTED)
    line(566, 20, 566, 398, GRID)

    def height(f):
        return round(312 - 3.25 * (f - 2130), 2)

    for f in (2140, 2160, 2180):
        y = height(f)
        line(678, y, 1020, y)
        label(667, y + 5, f"{f:,}", 15, MUTED, "end")
    line(678, height(CONTINUUM), 1020, height(CONTINUUM), TIP, 1.6, True)
    label(678, 108, "Continuum    2,187.47 MHz", 15, TIP, weight=700)
    line(678, height(2133), 1020, height(2133), FEED, 1.6, True)
    label(1020, height(2133) - 9, "Published    2,133 MHz", 15, FEED, "end", 700)
    path = []
    for j, n in enumerate((10, 20, 40, 80, 160)):
        x = 691 + 78 * j
        f = results[f"n{n}"]
        y = height(f)
        label(x, 337, str(n), 16, INK, "middle")
        if path:
            line(*path[-1], x, y, MIDDLE, 3)
        path.append((x, y))
    for x, y in path:
        parts.append(
            f'<circle cx="{x}" cy="{y}" r="5" fill="{MIDDLE}" stroke="white" stroke-width="1.2"/>'
        )
    label(848, 377, "Axial cells along the pin", 17, INK, "middle", 700)
    return "\n".join([*parts, "</g></svg>", ""])


if __name__ == "__main__":
    (HERE / "tip.svg").write_text(draw(fields(HERE)), encoding="utf-8")
