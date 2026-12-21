"""Plot signed changes from the matched image at the simulated frequencies."""

from .assess import HERE, read, tracks
from .curve import GRID


def figure():
    curves = tracks(read(HERE / "sweep.csv"))
    colors = {457.2: "#b44917", 609.6: "#164e9a", 762.0: "#087567"}
    out = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="940" height="560" viewBox="0 0 940 560">',
        "<title>Change in coated monopole admittance from a finite counterpoise</title>",
        "<desc>Each radius gives a different ripple. At x=0.42 the two-foot radius increases "
        "susceptance while the other two decrease it.</desc>",
        '<rect width="940" height="560" fill="#fff"/>',
        '<g font-family="DejaVu Sans" fill="#173348">',
    ]

    def label(x, y, text, size=15, align="start", weight=400):
        out.append(
            f'<text x="{x}" y="{y}" font-size="{size}" text-anchor="{align}" '
            f'font-weight="{weight}">{text}</text>'
        )

    def line(x, y, x2, y2, color, width=1):
        out.append(
            f'<path d="M{x},{y} L{x2},{y2}" fill="none" stroke="{color}" stroke-width="{width}"/>'
        )

    label(36, 36, "Disk minus infinite plane", 24, weight=700)
    label(385, 35, "Radius", 16, weight=700)
    for j, (r, color) in enumerate(colors.items()):
        left = 458 + j * 151
        line(left, 29, left + 27, 29, color, 4)
        label(left + 34, 35, f"{r:g} mm")
    for center, part, title in [(166, "real", "ΔG   ·   mS"), (398, "imag", "ΔB   ·   mS")]:
        label(36, center - 86, title, 16, weight=700)
        for n in (-2, -1, 0, 1, 2):
            y = center - n * 36
            label(72, y + 5, str(n), 14, "end")
            line(83, y, 893, y, "#97a8b7" if n == 0 else "#e0e6ec", 1.6 if n == 0 else 1)
        for i, x in enumerate(GRID):
            if i % 3 == 0:
                u = 83 + 54 * i
                line(u, center - 76, u, center + 94, "#e0e6ec")
                if part == "imag":
                    label(u, center + 116, f"{x:.2f}", 14, "middle")
        for r, color in colors.items():
            points = []
            for i, x in enumerate(GRID):
                dy = curves[r, "disk"](x) - curves[r, "image"](x)
                points.append((83 + 54 * i, center - 36 * getattr(dy, part)))
            path = " ".join(f"{x},{y:.2f}" for x, y in points)
            out.append(
                f'<polyline points="{path}" fill="none" stroke="{color}" '
                'stroke-width="2.7" stroke-linejoin="round"/>'
            )
            for x, y in points:
                out.append(f'<circle cx="{x}" cy="{y:.2f}" r="3.6" fill="{color}"/>')
    label(488, 545, "Twice monopole height / free-space wavelength", 16, "middle")
    return "\n".join([*out, "</g></svg>", ""])


if __name__ == "__main__":
    (HERE / "edge.svg").write_text(figure())
