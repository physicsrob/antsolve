"""Draw the 7.1 MHz cross section and the three fixed surface predictions."""

from pathlib import Path

from .check_narrow import PROPOSAL, check_points
from .wirecheck.tables import read

HERE = Path(__file__).resolve().parent
FILE = HERE.parents[1] / "docs/figures/clearance.svg"


def diagram():
    records = sorted(read(HERE / "predictions/crossing-fine.csv"), key=lambda r: float(r["gap_m"]))
    points = dict(zip(("nearer", "fine", "farther"), records, strict=True))
    check_points(points)
    gap = 1000 * PROPOSAL
    percent = [100 * float(row["R"]) for row in records]
    gaps = [1000 * float(row["gap_m"]) for row in records]
    slope = float(points["fine"]["dR"]) / 10  # percentage points per millimetre
    # Six pixels per millimetre in the plan view, including both wire radii.
    outside = 386 + 6 * gap
    center = outside + 60

    def x(d):
        return 842 + 685 * (d - gap)

    def y(response):
        return 229 - 278 * (response - 5)

    a, b = min(gaps), max(gaps)
    nodes = []
    for i, (h, r) in enumerate(zip(gaps, percent, strict=True)):
        dx = 14 if i != 2 else -14
        align = "start" if i != 2 else "end"
        pos = y(r) - 11 if i != 2 else y(r) + 26
        nodes.append(f'''<line x1="{x(h):.2f}" y1="{y(r):.2f}" x2="{x(h):.2f}" y2="340" stroke="#547687" stroke-dasharray="4 4"/>
<circle cx="{x(h):.2f}" cy="{y(r):.2f}" r="7" stroke="#0b2133" stroke-width="2" fill="#6ee3c8"/>
<text x="{x(h) + dx:.2f}" y="{pos:.2f}" text-anchor="{align}" font-weight="bold" fill="#94efdd">{r:.3f}%</text>
<text x="{x(h):.2f}" y="370" text-anchor="middle">{h:.3f}</text>''')
    lines = "\n".join(nodes)
    return f'''<svg xmlns="http://www.w3.org/2000/svg" width="1104" height="434" viewBox="0 0 1104 434" role="img" aria-labelledby="title desc">
<title id="title">A {gap:.2f} mm gap shifts the doublet impedance by about 5%</title>
<desc id="desc">Plan view of two 2 mm wires with 50 mm center spacing and a 20 mm isolated support. For perfect conductors the predicted impedance changes at {a:.3f}, {gap:.3f} and {b:.3f} mm are {percent[0]:.3f}%, {percent[1]:.3f}% and {percent[2]:.3f}%. The dashed line is a local derivative.</desc>
<rect width="1104" height="434" rx="19" fill="#0b2133"/>
<g font-family="DejaVu Sans, sans-serif" font-size="18" fill="#d1e5ee">
<path d="M565 36V398" stroke="#335163"/>
<text x="42" y="54" font-size="25" font-weight="bold" fill="#fff">Where is the support?</text>
<text x="42" y="86">Looking down the feeder, to scale</text>
<g stroke="#6c93a5" stroke-width="1.5" fill="none">
<path d="M80 210V147 M380 210V147 M81 160H379 M91 155L81 160 91 165 M369 155L379 160 369 165"/>
<path d="M80 234V260H380V234 M230 260V278"/>
<path d="M{center:.2f} 157V135H450"/>
</g>
<g text-anchor="middle">
<text x="230" y="145">50 mm on center</text>
<text x="230" y="301">Two 2 mm wires</text>
<text x="443" y="126">Support</text>
<circle cx="80" cy="222" r="6" fill="#6ee3c8"/>
<circle cx="380" cy="222" r="6" fill="#6ee3c8"/>
<circle cx="{center:.2f}" cy="222" r="58.5" fill="#193b50" stroke="#b6d2de" stroke-width="3"/>
<text x="{center:.2f}" y="229">20 mm</text>
<path d="M386 222V335 M{outside:.2f} 222V335 M386 324H{outside:.2f} M386 324H{(386 + outside) / 2:.2f}V349" fill="none" stroke="#ffcb77" stroke-width="2"/>
<text x="{(386 + outside) / 2:.2f}" y="377" fill="#ffcb77" font-size="22" font-weight="bold">{gap:.2f} mm gap</text>
</g>
<text x="605" y="54" font-size="25" font-weight="bold" fill="#fff">How much does Z change?</text>
<text x="605" y="86">Perfect metal at 7.1 MHz</text>
<path d="M652 119V340H1042" stroke="#7196a9" stroke-width="1.5" fill="none"/>
<path d="M652 229H1042" stroke="#ffcb77" stroke-width="1.5"/>
<text x="638" y="235" text-anchor="end" fill="#ffcb77">5%</text>
<path d="M{x(a - 0.05):.2f} {y(percent[1] + slope * (a - 0.05 - gap)):.2f} L{x(b + 0.05):.2f} {y(percent[1] + slope * (b + 0.05 - gap)):.2f}" stroke="#6ee3c8" stroke-width="2.5" stroke-dasharray="7 6" fill="none"/>
<path d="M893 137H931" stroke="#6ee3c8" stroke-width="2.5" stroke-dasharray="7 6"/>
<text x="939" y="143" font-size="16">Local slope</text>
{lines}
<text x="842" y="406" text-anchor="middle">Air gap (mm)</text>
</g>
</svg>
'''


if __name__ == "__main__":
    FILE.write_text(diagram(), encoding="utf-8")
