"""Plot the two most diagnostic parts of the blind comparison."""

from .compare import project

BLUE = "#006969"
ORANGE = "#aa460e"
INK = "#173348"
GRAY = "#526674"


def draw(curves, rows, zeros):
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="470" viewBox="0 0 1060 470">',
        "<title>Sampling changes the inferred resonance of a partially coated monopole</title>",
        "<desc>At left, a straight line through two points crosses zero above the dense solution. "
        "At right, the highest observed conductance on the bare rod lies above the computed peak.</desc>",
        '<rect width="1060" height="470" fill="white"/>',
        '<g font-family="DejaVu Sans, sans-serif">',
    ]

    def text(x, y, value, size=15, anchor="start", color=INK, weight=400):
        parts.append(
            f'<text x="{x:.1f}" y="{y:.1f}" fill="{color}" text-anchor="{anchor}" '
            f'font-size="{size}" font-weight="{weight}">{value}</text>'
        )

    def line(x, y, end_x, end_y, color="#dce4ea", weight=1, dashed=False):
        mode = ' stroke-dasharray="6 5"' if dashed else ""
        parts.append(
            f'<path d="M{x:.2f},{y:.2f} L{end_x:.2f},{end_y:.2f}" stroke="{color}" stroke-width="{weight}"{mode}/>'
        )

    def point(x, y):
        parts.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4.6" fill="{ORANGE}" stroke="white"/>')

    line(70, 30, 119, 30, BLUE, 3)
    text(130, 35, "Field solution")
    line(281, 30, 330, 30, BLUE, 2, True)
    text(340, 35, "Same solution at two frequencies")
    line(645, 30, 700, 30, ORANGE, 1.7)
    point(672, 30)
    text(713, 35, "1981 marker and reading interval")

    def panel(left, name, component, title, xticks, yticks):
        def x(f):
            return left + 435 * (f - xticks[0]) / (xticks[-1] - xticks[0])

        def y(v):
            return 355 - 244 * (v - yticks[0]) / (yticks[-1] - yticks[0])

        text(left, 82, title, 19, weight=700)
        for v in xticks:
            line(x(v), 111, x(v), 355)
            text(x(v), 379, v, anchor="middle", color=GRAY)
        for v in yticks:
            line(left, y(v), left + 435, y(v), "#96aab6" if v == 0 else "#dce4ea")
            text(left - 13, y(v) + 5, str(v).replace("-", "−"), anchor="end", color=GRAY)
        text(left + 435, 402, "MHz", anchor="end", color=GRAY)
        model = curves[name]
        data = " ".join(
            f"{x(f):.1f},{y(project(model(f), component)):.1f}"
            for f in range(xticks[0], xticks[-1] + 1)
        )
        parts.append(f'<polyline points="{data}" stroke="{BLUE}" stroke-width="3" fill="none"/>')
        observed = [
            p
            for p, _, _ in rows
            if p.name == name and p.component == component and xticks[0] <= p.f <= xticks[-1]
        ]
        if component == "B":
            a, b = observed
            line(x(a.f), y(model(a.f).imag), x(b.f), y(model(b.f).imag), BLUE, 2, True)
            for p in observed:
                parts.append(
                    f'<circle cx="{x(p.f):.2f}" cy="{y(model(p.f).imag):.2f}" r="4" fill="white" stroke="{BLUE}" stroke-width="2"/>'
                )
        for p in observed:
            line(x(p.band.low), y(p.y), x(p.band.high), y(p.y), ORANGE, 1.7)
            for limit in p.band.ends():
                line(x(limit), y(p.reading.low), x(limit), y(p.reading.high), ORANGE, 1.7)
            point(x(p.f), y(p.y))

    panel(
        68, "coated", "B", "Sleeved rod · susceptance (mS)", range(470, 571, 20), range(-12, 25, 6)
    )
    panel(585, "bare", "G", "Bare rod · conductance (mS)", range(440, 616, 35), range(0, 36, 7))
    text(
        68,
        437,
        f"Sampling moves the zero up {zeros['coated'][1] - curves['coated'].zero():.1f} MHz.",
        17,
        weight=700,
    )
    gap = max(m for p, _, m in rows if p.name == "bare")
    text(585, 437, f"The highest mark still misses by {gap:.2f} mS.", 17, weight=700)
    parts.append("</g></svg>")
    return "\n".join(parts) + "\n"
