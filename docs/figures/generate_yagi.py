"""Render the README figure from the two supplied Yagi decks with the NEC-2 solver."""

from pathlib import Path

import numpy as np

from necneo import NEC2

EXAMPLES = Path(__file__).resolve().parents[2] / "examples"
TURN, TILT = np.radians([22, 20])


def simulate(name):
    """Use the sweep as filed. For the overlay, request a sphere at the upper edge."""
    deck = (EXAMPLES / f"yagi-{name}.nec").read_text("ascii")
    solver = NEC2()
    sweep = solver.simulate(deck).results
    np.testing.assert_array_equal([r.frequency_mhz for r in sweep], np.arange(420, 451))
    z = np.array([r.impedances[0] for r in sweep])
    rho = abs((z - 50) / (z + 50))
    accepted = 1 - rho**2
    forward = np.array([r.observations[0].pattern.total_db[0] for r in sweep])

    sphere = deck.replace("FR 0 31 0 0 420 1", "FR 0 1 0 0 450 0")
    sphere = sphere.replace("RP 0 1 73 1000 90 0 0 5", "RP 0 73 145 1000 0 -180 2.5 2.5")
    (result,) = solver.simulate(sphere).results
    # RP advances theta first. Convert to increasing elevation, with azimuth on columns.
    db = result.observations[0].pattern.total_db.reshape(145, 73).T[::-1]
    np.testing.assert_allclose(db[36, 72], forward[-1], atol=1e-9, rtol=0)
    return dict(
        gain=forward + 10 * np.log10(accepted),
        swr=(1 + rho) / (1 - rho),
        field=np.sqrt(10 ** (db / 10) * accepted[-1]),
        wires=result.execution.model.wires,
    )


CYAN = "#66f0cf"
AMBER = "#ffb371"
WHITE = "#edf8fe"
DULL = "#b6cddb"
NAVY = "#0a2032"
GRID = "#315061"


def label(x, y, value, size=22, color=WHITE, bold=False, align="middle"):
    return f'<text x="{x}" y="{y}" text-anchor="{align}" font-size="{size}" font-weight="{700 if bold else 400}" fill="{color}">{value}</text>'


def line(points):
    return "M" + " ".join(f"{x:.1f},{y:.1f}" for x, y in np.round(points, 1) + 0.0)


def chart(before, after):
    x = np.linspace(615, 1055, 31)

    def y(db):
        return 87 + (8 - db) * 42

    parts = [
        label(615, 46, "Forward realized gain", 28, bold=True, align="start"),
        label(1205, 46, "dBi", 25, DULL, align="end"),
    ]
    for tick in (2, 4, 6, 8):
        parts.append(f'<path d="M615 {y(tick)} h440" stroke="{GRID}" stroke-width="1.5"/>')
        parts.append(label(597, y(tick) + 7, tick, 22, DULL, align="end"))
    for i in (0, 15, 30):
        parts.append(
            f'<path d="M{x[i]} 87V362" stroke="{GRID}" stroke-width="1.5" stroke-dasharray="4 6"/>'
        )
        parts.append(label(x[i], 400, f"{420+i} MHz", 22, DULL))
    for case, name, color, style in (
        (before, "Original", AMBER, 'stroke-dasharray="11 9"'),
        (after, "Trimmed", CYAN, ""),
    ):
        gain = case["gain"]
        ys = y(gain)
        parts.append(
            f'<path d="{line(np.c_[x,ys])}" stroke="{color}" fill="none" stroke-linecap="round" stroke-linejoin="round" stroke-width="5" {style}/>'
        )
        for i in (0, 15, 30):
            parts.append(
                f'<circle cx="{x[i]}" cy="{ys[i]:.1f}" r="7.3" fill="{color}" stroke="{NAVY}" stroke-width="3"/>'
            )
        parts.append(label(1078, round(ys[-1]) - 3, name, 23, color, True, "start"))
        parts.append(
            label(1078, round(ys[-1]) + 26, f"{gain[-1]:.2f} dBi", 21, WHITE, False, "start")
        )
    difference = after["gain"][-1] - before["gain"][-1]
    top = round(y(after["gain"][-1])) + 19
    bottom = round(y(before["gain"][-1])) - 19
    parts.append(
        f'<path d="M1055 {top}V{bottom} m-6 -6 l6 6 6 -6 M1049 {top+6} l6 -6 6 6" stroke="{DULL}" stroke-width="2" fill="none"/>'
    )
    parts.append(label(1078, 238, f"+{difference:.1f} dB", 24, WHITE, True, "start"))
    return "\n".join(parts)


def wireframe(case, color, scale, thin=1.3):
    az = np.deg2rad(np.linspace(-180, 180, 145))[None, :]
    el = np.deg2rad(np.linspace(-90, 90, 73))[:, None]
    r = scale * case["field"]
    a = az + TURN
    t = TILT
    x = r * np.cos(el) * np.cos(a)
    depth = r * np.cos(el) * np.sin(a)
    z = r * np.sin(el)
    y = depth * np.sin(t) - z * np.cos(t)
    xy = np.stack((x, y), axis=-1)
    # Draw the far half of each latitude at lower contrast.
    near, far = [], []
    for j in range(0, 144, 4):
        (near if depth[36, j] > 0 else far).append(line(xy[:, j]))
    for i in range(3, 72, 3):
        near.append(line(xy[i, 63:136]))
        far.extend((line(xy[i, :64]), line(xy[i, 135:])))
    return f"""<g fill="none" stroke="{color}" stroke-linejoin="round" stroke-width="{thin}">
    <path d="{''.join(far)}" opacity=".28"/>
    <path d="{''.join(near)}" opacity=".9"/>
    </g>"""


def antenna(wires):
    """Project the trimmed antenna at the centre of the field plot, at its own scale."""

    def point(p):
        x, _, z = p
        return (
            np.array([x * np.cos(TURN), x * np.sin(TURN) * np.sin(TILT) - z * np.cos(TILT)]) * 230
        )

    path = "".join(line([point(w.a), point(w.b)]) for w in wires)
    return f"""<g stroke-linecap="round">
<path d="{path}" stroke="{NAVY}" stroke-width="7"/>
<path d="{path}" stroke="white" stroke-width="3.4"/>
<circle r="5.5" fill="white" stroke="{NAVY}" stroke-width="2.5"/>
</g>"""


def fields(before, after):
    return f"""
{label(38,46,"Radiation at 450 MHz",28,bold=True,align="start")}
<g transform="translate(180,197)">
{wireframe(after,CYAN,140)}
{wireframe(before,AMBER,140,1.55)}
{antenna(after["wires"])}
</g>
{label(38,400,'50 Ω SWR',24,DULL,False,'start')}
{label(245,400,f'{before["swr"][-1]:.2f}:1',25,AMBER,True)}
{label(347,400,'→',28)}
{label(445,400,f'{after["swr"][-1]:.2f}:1',25,CYAN,True)}
"""


def figure(before, after, *, narrow=False):
    # Both layouts use identical data, axes and annotations.
    if narrow:
        width, height = 720, 954
        left = "translate(40,0) scale(1.2)"
        right = "translate(-530,520)"
        divider = "M30 520H690"
    else:
        width, height = 1240, 434
        left = right = "translate(0,0)"
        divider = "M534 26V408"
    return f"""<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" role="img" aria-labelledby="title desc">
<title id="title">Trimming a 70 cm Yagi</title>
<desc id="desc">The orange and green wireframes show field amplitude with the same incident power on a 50 ohm line. The white wires show the trimmed Yagi. At 450 MHz forward realized gain rises from {before['gain'][-1]:.2f} to {after['gain'][-1]:.2f} dBi. The dots mark the three optimization frequencies.</desc>
<defs>
  <radialGradient id="sky" cx=".26" cy=".46" r=".8">
    <stop stop-color="#103646"/><stop offset="1" stop-color="#08192b"/>
  </radialGradient>
</defs>
<rect width="{width}" height="{height}" fill="url(#sky)" rx="20"/>
<path d="{divider}" stroke="{GRID}" stroke-width="1.5"/>
<g font-family="DejaVu Sans, sans-serif">
<g transform="{left}">{fields(before,after)}</g>
<g transform="{right}">{chart(before,after)}</g>
</g>
</svg>
"""


def figures():
    before, after = simulate("original"), simulate("trimmed")
    return {
        "yagi.svg": figure(before, after),
        "yagi-narrow.svg": figure(before, after, narrow=True),
    }


if __name__ == "__main__":
    for filename, svg in figures().items():
        Path(__file__).with_name(filename).write_text(svg, encoding="utf-8")
