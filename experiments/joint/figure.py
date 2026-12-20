"""Draw the side view and actual Newton steps using the saved placement data."""

from pathlib import Path

from .compare import read

HERE = Path(__file__).resolve().parent
FILE = HERE.parents[1] / "docs/figures/place_block.svg"
SKY, INK, FAINT = "#0b2133", "#f0f7f9", "#b4cdd7"
CYAN, GOLD = "#67e5da", "#ffbb78"


def diagram():
    trials = read(HERE / "rotation/surface/design.csv")
    steps = [(float(r["mm"]), float(r["dX_ohm"])) for r in trials]
    x0, y0 = steps[0]
    x1, y1 = steps[1]
    xf, yf = steps[-1]
    target = 4.50
    svg = [
        f"""<svg xmlns="http://www.w3.org/2000/svg" width="1104" height="460"
 viewBox="0 0 1104 460" role="img" aria-labelledby="title desc">
<title id="title">Place a dielectric block with the feed reactance gradient</title>
<desc id="desc">Side view with the block at its starting position between the reflector
and the wire. The first local slope predicts {x1:.2f} mm of travel. A new solve there gives
{y1:.3f} ohms. Two corrections lead to {xf:.2f} mm on the search mesh.</desc>
<rect width="1104" height="460" fill="{SKY}" rx="19"/>
<g font-family="DejaVu Sans, sans-serif">
<path d="M363 26V434" stroke="#365460"/>
<path d="M128 82V402" stroke="{FAINT}" stroke-width="6"/>
<path d="M224 82V402" stroke="{GOLD}" stroke-width="4"/>
<path d="M224 234V250" stroke="{INK}" stroke-width="8"/>
<rect x="150.4" y="117.2" width="51.2" height="51.2" fill="#228888"
 stroke="{CYAN}" stroke-width="2"/>
<path d="M160 143H208 m-9 -8l9 8 -9 8" fill="none" stroke="{INK}" stroke-width="3"/>
<path d="M88 143H144 M232 242H251 M225 299H252 M78 348H124"
 stroke="{FAINT}" fill="none"/>
<path d="M128 409V421 M128 415H224 M224 409V421" stroke="{FAINT}" fill="none"/>"""
    ]

    def label(x, y, text, color=INK, size=18, anchor="middle", bold=False):
        weight = "bold" if bold else "normal"
        svg.append(
            f'<text x="{x:g}" y="{y:g}" fill="{color}" font-size="{size}" '
            f'font-weight="{weight}" text-anchor="{anchor}">{text}</text>'
        )

    label(181, 46, "Side view", size=24, bold=True)
    label(60, 133, "80 mm", CYAN)
    label(60, 156, "block", CYAN)
    label(256, 248, "Feed", anchor="start")
    label(256, 293, "500 mm", GOLD, anchor="start")
    label(256, 315, "dipole", GOLD, anchor="start")
    label(65, 336, "Reflector", FAINT)
    label(176, 442, "150 mm", FAINT)

    def x(mm):
        return 450 + 61.2 * mm

    def y(ohm):
        return 364 - 221 * (ohm - 3.6)

    def line(a, b, color, width=1, dash=""):
        svg.append(
            f'<path d="M{x(a[0]):.2f} {y(a[1]):.2f} L{x(b[0]):.2f} {y(b[1]):.2f}" '
            f'stroke="{color}" stroke-width="{width}" fill="none"'
            + (f' stroke-dasharray="{dash}"' if dash else "")
            + "/>"
        )

    label(731, 46, "Added feed reactance", size=24, bold=True)
    for v in (3.6, 3.9, 4.2, 4.5, 4.8):
        highlight = v == target
        color = CYAN if highlight else FAINT
        label(436, y(v) + 6, f"{v:.1f} Ω", color, 17, "end", highlight)
        line((0, v), (10, v), CYAN if highlight else "#355360", 1.5 if highlight else 1)
    for u in range(11):
        line((u, 3.6), (u, 3.58), FAINT)
        label(x(u), 394, str(u), FAINT, 17)
    label(756, 436, "Travel toward the wire (mm)", size=20)

    for start, finish in zip(steps[:-1], steps[1:], strict=True):
        line(start, (finish[0], target), FAINT, 2, "6 5")
        line((finish[0], target), finish, GOLD, 2)
    for u, v in steps:
        svg.append(
            f'<circle cx="{x(u):.2f}" cy="{y(v):.2f}" r="6" '
            f'fill="{GOLD}" stroke="{SKY}" stroke-width="2"/>'
        )
    svg.append(
        f'<circle cx="{x(xf):.2f}" cy="{y(yf):.2f}" r="7" '
        f'fill="{CYAN}" stroke="{SKY}" stroke-width="2"/>'
    )
    label(x(0.17), y(4.5) - 14, "Target", CYAN, 19, "start", True)
    label(x(x0) + 16, y(y0) + 24, f"Start at {y0:.3f} Ω", GOLD, 17, "start")
    label(x(2.3), y(4.10), "First slope", FAINT, 17)
    label(x(7.5), y(4.8) - 14, f"First move   {x1:.2f} mm", GOLD, 18, "middle", True)
    label(x(x1) + 15, y(y1) + 6, f"{y1:.3f} Ω", GOLD, 16, "start")
    line((xf, target - 0.05), (xf, 4.06), CYAN, 1.5)
    label(x(xf), y(4.06) + 25, "After two corrections", CYAN, 17)
    label(x(xf), y(4.06) + 64, f"{xf:.2f} mm", CYAN, 24, "middle", True)
    return "\n".join(svg) + "\n</g>\n</svg>\n"


if __name__ == "__main__":
    FILE.write_text(diagram(), encoding="utf-8")
