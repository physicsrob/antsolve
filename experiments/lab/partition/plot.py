"""Show the moving zero and the contribution from equal-length sections."""

from .check import HERE, rows

INK = "#173348"
DIM = "#546878"
TEAL = "#006b6d"
PLUM = "#833866"


def draw():
    states = list(rows("tracking"))
    regions = list(rows("regions"))
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="390" viewBox="0 0 1060 390">',
        "<title>Adding insulation to the 203.2 mm dipole</title>",
        "<desc>As permittivity rises, the zero falls from 702 to 623 MHz. "
        "The outer quarter of each arm contributes 45 MHz of this drop.</desc>",
        '<rect width="1060" height="390" fill="white"/>',
        '<g font-family="DejaVu Sans, sans-serif">',
    ]

    def label(x, y, s, size=16, color=INK, anchor="start", weight=400):
        svg.append(
            f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{anchor}" fill="{color}" '
            f'font-size="{size}" font-weight="{weight}">{s}</text>'
        )

    def line(x, y, a, b, color="#dbe2e7"):
        svg.append(f'<path d="M{x:.2f},{y:.2f} L{a:.2f},{b:.2f}" stroke="{color}"/>')

    def px(eps):
        return 70 + (eps - 1) * 310

    def py(f):
        return 297 - (f - 620) * 2.7

    label(70, 38, "Resonance (MHz)", 20, weight=700)
    for f in range(620, 701, 20):
        line(70, py(f), px(2.3), py(f))
        label(55, py(f) + 5, str(f), color=DIM, anchor="end")
    for eps in (1.0, 1.3, 1.6, 1.9, 2.3):
        x = px(eps)
        line(x, py(700), x, py(620))
        label(x, 324, str(eps), color=DIM, anchor="middle")
    label(271.5, 362, "Jacket relative permittivity", color=DIM, anchor="middle")
    points = [(px(r["eps"]), py(r["MHz"])) for r in states]
    path = " ".join(f"{x:.2f},{y:.2f}" for x, y in points)
    svg.append(f'<polyline points="{path}" fill="none" stroke="{TEAL}" stroke-width="3"/>')
    for x, y in points:
        svg.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" fill="{TEAL}" r="4"/>')
    label(100, 72, f"Air   {states[0]['MHz']:.1f}", color=TEAL, weight=700)
    label(px(2.3), 244, f"Flush   {states[-1]['MHz']:.1f}", color=TEAL, anchor="end", weight=700)

    label(574, 38, "Share of the drop by location (MHz)", 20, weight=700)
    for i in range(4):
        lo, hi = 25.4 * i, 25.4 * (i + 1)
        drop = -sum(r["integral_MHz"] for r in regions if lo <= (r["z1_mm"] + r["z2_mm"]) / 2 < hi)
        y = 84 + 61 * i
        width = drop * 6.0
        color = PLUM if i == 3 else TEAL
        label(666, y + 16, f"{lo:g}–{hi:g}", color=DIM, anchor="end")
        svg.append(f'<rect x="684" y="{y}" width="{width:.2f}" height="22" fill="{color}"/>')
        label(695 + width, y + 16, f"{drop:.2f}", color=color, weight=700)
    line(684, 68, 684, 305, "#a0aeb7")
    label(797, 362, "Distance from feed on both arms (mm)", color=DIM, anchor="middle")
    svg.append("</g></svg>")
    return "\n".join(svg) + "\n"


if __name__ == "__main__":
    (HERE.parents[2] / "docs/figures/jacket-loading.svg").write_text(draw())
