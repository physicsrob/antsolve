"""Compare the 14-element Yagi by Martin Steyer (DK7ZB) with the Antsolve redesign.

https://dk7zb.darc.de/PVC-Yagis/14-Ele-70cm.htm
"""

from pathlib import Path

import numpy as np

EXAMPLES = Path(__file__).resolve().parents[2] / "examples"
GOLD = "#ffb574"
MINT = "#62efd1"
WHITE = "#f2f8ff"
MUTED = "#b4ccdb"
GRID = "#385567"
INK = "#0c2032"


def simulate(name):
    from antsolve import simulate as run_deck

    deck = (EXAMPLES / f"yagi-{name}.nec").read_bytes()
    runs = run_deck(deck).results
    np.testing.assert_array_equal([r.frequency_mhz for r in runs], np.linspace(430, 440, 41))
    gain = np.array([r.observations[0].pattern.total_db for r in runs])
    if gain.shape != (41, 361):
        raise ValueError("expected a horizontal cut from 0 to 360 degrees at each frequency")
    return gain


def label(x, y, text, size=22, color=MUTED, bold=False, anchor="middle"):
    return f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" font-weight="{700 if bold else 400}" fill="{color}">{text}</text>'


def path(x, y):
    return "M" + " ".join(f"{a:.1f},{b:.1f}" for a, b in zip(x, y, strict=True))


def polar(before, after):
    cx, cy, radius = 278, 250, 172
    parts = [
        label(cx, 47, "Horizontal pattern at 440 MHz", 27, WHITE, True),
        f'<path d="M{cx} {cy-radius} a{radius} {radius} 0 1 0 0 {2*radius}Z" fill="#244254" opacity=".82"/>',
    ]
    for angle in range(0, 180, 30):
        dx, dy = radius * np.cos(np.radians(angle)), radius * np.sin(np.radians(angle))
        parts.append(
            f'<path d="{path([cx-dx,cx+dx],[cy-dy,cy+dy])}" stroke="{GRID}" stroke-width="1.6"/>'
        )
    for r in range(1, 5):
        parts.append(
            f'<circle cx="{cx}" cy="{cy}" r="{r * radius / 4}" fill="none" stroke="#486777" stroke-width="1.5"/>'
        )
    angles = np.radians(np.arange(361))
    for gain, color, style in ((before, GOLD, 'stroke-dasharray="7 5"'), (after, MINT, "")):
        r = radius * np.clip(1 + gain[-1] / 40, 0, 1)
        curve = path(cx + r * np.cos(angles), cy - r * np.sin(angles))
        parts.append(
            f'<path d="{curve}Z" fill="{color}" fill-opacity=".09" stroke="{color}" stroke-linejoin="round" stroke-linecap="round" stroke-width="3.4" {style}/>'
        )
    parts += [
        label(58, cy - 5, "Rear", 22, WHITE, True),
        label(58, cy + 22, "180°", 21),
        label(501, cy - 5, "Front", 22, WHITE, True),
        label(501, cy + 22, "0°", 21),
        label(cx, 465, "0 dB forward  ·  10 dB per ring", 22),
    ]
    return "\n".join(parts)


def rejection(relative):
    # Include both boundaries of the rear half-plane.
    return -relative[:, 90:271].max(axis=1)


def chart(before, after):
    x = np.linspace(80, 525, 41)

    def y(db):
        return 98 + (32 - db) * 17

    parts = [
        label(36, 47, "Front-to-rear ratio", 27, WHITE, True, "start"),
        label(672, 47, "dB", 23, MUTED, False, "end"),
    ]
    for tick in (18, 21, 24, 27, 30):
        parts.append(f'<path d="M80 {y(tick)}H525" stroke="{GRID}" stroke-width="1.4"/>')
        parts.append(label(60, y(tick) + 8, tick, anchor="end"))
    for i in (0, 20, 40):
        parts.append(
            f'<path d="M{x[i]} 90V360" stroke="{GRID}" stroke-width="1.5" stroke-dasharray="5 6"/>'
        )
        parts.append(label(x[i], 394, f"{430+i//4} MHz"))
    for gain, name, color, style in (
        (before, "DK7ZB", GOLD, 'stroke-dasharray="11 9"'),
        (after, "Redesign", MINT, ""),
    ):
        db = rejection(gain)
        ys = y(db)
        parts.append(
            f'<path d="{path(x,ys)}" fill="none" stroke="{color}" stroke-linecap="round" stroke-linejoin="round" stroke-width="5" {style}/>'
        )
        for i in (0, 20, 40):
            parts.append(
                f'<circle cx="{x[i]}" cy="{ys[i]:.1f}" r="8" fill="{color}" stroke="{INK}" stroke-width="3"/>'
            )
        parts.append(label(548, round(ys[-1]) - 3, name, 24, color, True, "start"))
        parts.append(label(548, round(ys[-1]) + 27, f"{db[-1]:.1f} dB", 23, WHITE, False, "start"))
    change = rejection(after)[-1] - rejection(before)[-1]
    top = round(y(rejection(after)[-1])) + 21
    bottom = round(y(rejection(before)[-1])) - 21
    parts += [
        f'<path d="M525 {top}V{bottom}m-7 -7l7 7 7 -7 M518 {top+7}l7 -7 7 7" fill="none" stroke="{MUTED}" stroke-width="2.4"/>',
        label(548, (top + bottom) // 2 + 8, f"+{change:.1f} dB", 24, WHITE, True, "start"),
        label(350, 465, "Dots mark the three optimization frequencies", 22),
    ]
    return "\n".join(parts)


def figure(before, after, *, narrow=False):
    if narrow:
        width, height = 710, 1090
        left, right = "translate(21,0) scale(1.2)", "translate(0,592)"
        divider = "M34 592H676"
    else:
        width, height = 1270, 500
        left, right = "translate(0,0)", "translate(560,0)"
        divider = "M560 28V472"
    return f"""<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" role="img" aria-labelledby="title desc">
<title id="title">Rear rejection of a 14-element Yagi</title>
<desc id="desc">Horizontal gain relative to the forward direction at 440 MHz. The shaded half is the rear sector. The orange dashed line shows the DK7ZB geometry and the green line the redesign. From 430 to 440 MHz the lowest front-to-rear ratio rises from {rejection(before).min():.1f} to {rejection(after).min():.1f} dB. Dots mark the three frequencies used for optimization.</desc>
<defs>
  <radialGradient id="sky" cx=".22" cy=".48" r=".86">
    <stop stop-color="#103444"/><stop offset="1" stop-color="#08192b"/>
  </radialGradient>
</defs>
<rect width="{width}" height="{height}" fill="url(#sky)" rx="20"/>
<path d="{divider}" stroke="{GRID}" stroke-width="1.5"/>
<g font-family="DejaVu Sans, sans-serif">
<g transform="{left}">{polar(before,after)}</g>
<g transform="{right}">{chart(before,after)}</g>
</g>
</svg>
"""


def figures():
    before, after = (simulate(name) for name in ("dk7zb", "default"))
    before = before - before[:, :1]
    after = after - after[:, :1]
    return {
        "rejection.svg": figure(before, after),
        "rejection-narrow.svg": figure(before, after, narrow=True),
    }


if __name__ == "__main__":
    for filename, svg in figures().items():
        Path(__file__).with_name(filename).write_text(svg, encoding="utf-8")
