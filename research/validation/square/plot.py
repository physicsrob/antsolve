"""Draw each measured frequency once, with height as the horizontal coordinate."""

from .check import HERE, rows

INK, GREEN, ORANGE = "#142e42", "#007b76", "#bf4b1c"


def figure():
    rods = rows(HERE.parent / "york/table.csv")
    measured = {int(r["height_mm"]): float(r["measured_image_R_ohm"]) for r in rods}
    image = {
        int(r["x"]): float(r["real"])
        for r in rows(HERE.parent / "expanded/rods-default.csv")
        if r["case"] == "york" and r["solver"] == "default" and r["level"] == "2"
    }
    square = {int(r["height_mm"]): r for r in rows(HERE / "predictions.csv")}
    heights = sorted(measured)
    out = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="960" height="520" viewBox="0 0 960 520">',
        "<title>Measured and calculated resistance of Mann’s twelve rods</title>",
        "<desc>The square predicts the resistance fall above 346 mm. The power radiated "
        "below the sheet approaches half the input on the longest rods.</desc>",
        '<rect width="960" height="520" fill="white"/>',
        f'<g font-family="DejaVu Sans, sans-serif" fill="{INK}">',
    ]

    def label(x, y, text, *, big=False, align="start"):
        out.append(
            f'<text x="{x}" y="{y}" text-anchor="{align}" font-size="{17 if big else 14}" '
            f'font-weight="{700 if big else 400}">{text}</text>'
        )

    def line(points, color, width=1, dash="none"):
        xy = " ".join(f"{x:.1f},{y:.1f}" for x, y in points)
        out.append(
            f'<polyline points="{xy}" fill="none" stroke="{color}" stroke-width="{width}" '
            f'stroke-linejoin="round" stroke-dasharray="{dash}"/>'
        )

    def dot(x, y, color):
        out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4.4" fill="{color}" stroke="white"/>')

    def x(h):
        return 75 + 1.13 * (h - 50)

    label(28, 36, "Equivalent dipole resistance (Ω)", big=True)
    dot(421, 31, INK)
    label(433, 36, "Measured")
    line([(538, 31), (569, 31)], GREEN, 3)
    label(580, 36, "1.22 m square")
    line([(738, 31), (770, 31)], ORANGE, 2.5, "7 4")
    label(781, 36, "Infinite plane")
    label(28, 330, "Power radiated below the square (% of accepted power)", big=True)
    for scale, floor, ticks in [(4, 278, range(30, 81, 10)), (2, 458, (0, 25, 50))]:
        for v in ticks:
            y = floor - scale * (v - min(ticks))
            line([(75, y), (928, y)], "#d5dfe6")
            label(60, y + 5, v, align="end")
    line([(x(h), 398 - 4 * image[h]) for h in heights], ORANGE, 2.5, "7 4")
    line([(x(h), 398 - 4 * float(square[h]["image_R_ohm"])) for h in heights], GREEN, 3)
    for h in heights:
        dot(x(h), 398 - 4 * measured[h], INK)
        y = 458 - 200 * float(square[h]["below"])
        line([(x(h), 458), (x(h), y)], GREEN, 2.5)
        dot(x(h), y, GREEN)
        label(round(x(h)), 481, h, align="middle")
    label(501, 507, "Rod height (mm), each at its measured resonance", align="middle")
    return "\n".join([*out, "</g></svg>", ""])


if __name__ == "__main__":
    (HERE / "comparison.svg").write_text(figure())
