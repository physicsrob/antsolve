"""Plot build results for Antsolve variants of Martin Steyer's 70 cm Yagi (DK7ZB).

https://dk7zb.darc.de/PVC-Yagis/14-Ele-70cm.htm
"""

import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1] / "benchmarks/results/yagi_builds.csv"
PLANS = (
    ("redesign", "Redesign", "26 dimensions ±1 mm"),
    ("first_directors", "Two tighter cuts", "First two directors ±0.5 mm"),
    ("robust", "Robust design", "26 dimensions ±1 mm"),
)
MINT, GOLD, WHITE, MUTED, GRID = "#62efd1", "#ffb574", "#f2f8ff", "#b4ccdb", "#385567"
WIDTH, HEIGHT = 418, 436


def label(x, y, text, size=18, color=MUTED, weight=400, anchor="middle"):
    return (
        f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" '
        f'font-weight="{weight}" fill="{color}">{text}</text>'
    )


def panel(rows, heading, details):
    # Bounds are identical across panels. Fail loudly if the data no longer fit.
    def x(swr):
        return round(60 + (swr - 1) * 360, 1)

    def y(db):
        return round(363 - (db - 21) * 22, 1)

    dots, misses = [], []
    for row in rows:
        db = float(row["min_rejection_db"])
        gain = float(row["min_realized_dbi"])
        swr = float(row["max_swr"])
        if not (21 < db < 31 and 1 < swr < 1.9):
            raise ValueError(f"point outside plot limits {row}")
        point = f'<circle cx="{x(swr)}" cy="{y(db)}"'
        if swr <= 1.5 and db >= 25 and gain >= 16:
            dots.append(f'{point} r="3.3"/>')
        else:
            misses.append(f'{point} r="4.2"/>')
    parts = [
        label(209, 38, heading, 25, WHITE, 700),
        label(209, 67, details, 19),
        label(209, 108, f"{len(dots)} of {len(rows)} pass", 24, MINT, 700),
        '<g transform="translate(18 253) rotate(-90)">'
        + label(0, 0, "Min. front-to-rear (dB)", 17, WHITE)
        + "</g>",
        f'<path d="M60 143H{x(1.5)}V{y(25)}H60Z" fill="#174349"/>',
    ]
    for db in (22, 25, 28, 30):
        parts.append(f'<path d="M60 {y(db)}h324" stroke="{GRID}"/>')
        parts.append(label(50, y(db) + 6, db, anchor="end"))
    for swr in (1.0, 1.25, 1.5, 1.75):
        parts.append(f'<path d="M{x(swr)} 143V363" stroke="{GRID}"/>')
        parts.append(label(x(swr), 387, f"{swr:.2f}"))
    parts.extend(
        [
            f'<path d="M60 {y(25)}H384M{x(1.5)} 143V363" stroke="{WHITE}" stroke-dasharray="5 5" fill="none"/>',
            f'<g fill="{MINT}" fill-opacity=".60">{"".join(dots)}</g>',
            f'<g fill="none" stroke="{GOLD}" stroke-width="1.9" stroke-opacity=".88">{"".join(misses)}</g>',
            label(218, 418, "Peak SWR (50 Ω)", 20, WHITE),
        ]
    )
    return "\n".join(parts)


def figure(rows, narrow=False):
    width, height = (WIDTH, 3 * HEIGHT) if narrow else (3 * WIDTH, HEIGHT)
    panels = []
    for i, (key, title, subtitle) in enumerate(PLANS):
        sample = [row for row in rows if row["plan"] == key]
        if [int(row["draw"]) for row in sample] != list(range(1, 257)):
            raise ValueError(f"incomplete draws for {key}")
        x, y = (0, HEIGHT * i) if narrow else (WIDTH * i, 0)
        panels.append(f'<g transform="translate({x} {y})">{panel(sample, title, subtitle)}</g>')
    body = "\n".join(panels)
    return f"""<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" role="img" aria-labelledby="title desc">
<title id="title">Peak SWR and minimum front-to-rear ratio for 256 builds per design</title>
<desc id="desc">Lower SWR and higher rear rejection move a build toward the top left. Solid dots pass all three tests. Rings miss at least one.</desc>
<rect width="{width}" height="{height}" rx="18" fill="#0c2032"/>
<g font-family="DejaVu Sans, sans-serif">
{body}
</g>
</svg>
"""


def figures():
    with DATA.open(encoding="ascii", newline="") as stream:
        rows = list(csv.DictReader(stream))
    return {"builds.svg": figure(rows), "builds-narrow.svg": figure(rows, narrow=True)}


if __name__ == "__main__":
    for filename, svg in figures().items():
        (HERE / filename).write_text(svg, encoding="utf-8")
