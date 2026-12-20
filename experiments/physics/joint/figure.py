"""Plot the measured motion response and the corresponding physical setup."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
import numpy as np

from .evidence import HERE, read

INK, MUTED, PALE = "#153349", "#466176", "#D8E4EB"
COPPER, TEAL = "#AC490E", "#007564"


def setup(ax):
    """Oblique parallel projection with x and z at the same scale, mm."""

    def project(x, y, z):
        return x + 0.32 * y, z + 0.14 * y

    def face(coords, fill, edge, lw=1):
        ax.add_patch(
            Polygon(
                [project(*p) for p in coords], closed=True, facecolor=fill, edgecolor=edge, lw=lw
            )
        )

    def line(a, b, color, width):
        x, y = zip(project(*a), project(*b))
        ax.plot(x, y, c=color, lw=width, solid_capstyle="round")

    face(
        [(-150, -250, -250), (-150, -250, 250), (-150, 250, 250), (-150, 250, -250)],
        "#EBF1F5",
        "#728C9F",
        1.3,
    )
    ax.text(-325, 271, "PEC plate", color=MUTED, size=11, weight="bold")
    ax.text(-325, 253, "500 mm square", color=MUTED, size=9)
    # Visible faces of the 80 mm cube. Centre is (-75,25,155).
    face([(-115, -15, 195), (-115, 65, 195), (-35, 65, 195), (-35, -15, 195)], "#B6E6D7", TEAL)
    face([(-35, -15, 115), (-35, 65, 115), (-35, 65, 195), (-35, -15, 195)], "#249D8C", TEAL)
    face([(-115, -15, 115), (-115, -15, 195), (-35, -15, 195), (-35, -15, 115)], "#6CC4AF", TEAL)
    line((0, 0, -250), (0, 0, 250), INK, 3)
    line((0, 0, -250 / 21), (0, 0, 250 / 21), COPPER, 5)
    ax.annotate(
        "80 mm cube",
        xy=(-82, 177),
        xytext=(-317, 147),
        color=TEAL,
        size=11,
        weight="bold",
        arrowprops=dict(arrowstyle="-", color=TEAL, lw=1),
    )
    ax.annotate(
        "", xy=(-15, 85), xytext=(-132, 85), arrowprops=dict(arrowstyle="<->", color=TEAL, lw=1.6)
    )
    ax.text(19, 225, "Dipole", color=INK, weight="bold", size=11)
    ax.text(19, 196, "500 mm", color=MUTED, size=9)
    ax.text(19, -7, "1 V drive", color=COPPER, size=10, weight="bold")
    ax.plot([-150, -150], [-255, -322], c=MUTED, lw=0.8)
    ax.plot([0, 0], [-260, -322], c=MUTED, lw=0.8)
    ax.annotate(
        "", xy=(0, -310), xytext=(-150, -310), arrowprops=dict(arrowstyle="<->", color=MUTED, lw=1)
    )
    ax.text(-75, -303, "150 mm", ha="center", va="bottom", size=10, color=INK)
    ax.set(xlim=(-328, 147), ylim=(-337, 308))
    ax.axis("off")
    ax.set_aspect("equal")


def curves(ax):
    rows = read(HERE / "motion.csv")
    ax.set_xlim(-10.65, 15)
    ax.set_ylim(1, 5.35)
    ax.set_xticks([-10, -5, 0, 5, 10], ["−10", "−5", "0", "+5", "+10"])
    ax.set_yticks(range(1, 6))
    ax.tick_params(length=0, pad=8, colors=MUTED, labelsize=10)
    ax.spines[:].set_visible(False)
    ax.axvline(0, color="#91A6B5", lw=1, ls=(0, (3, 3)))
    for y in range(1, 6):
        ax.plot([-10.5, 10.5], [y, y], c=PALE, lw=0.9)
    for series, name, shade in (("plate", "With plate", TEAL), ("bare", "Without plate", INK)):
        for n in ("12", "20"):
            x, y = np.asarray(
                [
                    (int(r["shift_mm"]), float(r["dZ_im"]))
                    for r in rows
                    if r["metal"] == series and r["voxel"] == n
                ]
            ).T
            if n == "12":
                ax.plot(x, y, color=shade, lw=2.4, marker="o", markersize=4)
            else:
                ax.scatter(x, y, s=53, facecolors="white", edgecolors=shade, lw=2, zorder=3)
        ax.text(10.78, y[-1], name, va="center", weight="bold", color=shade, size=10)
        ax.text(
            -0.36, y[1] + 0.235, f"{y[1]:.2f} Ω", color=shade, size=11, ha="right", weight="bold"
        )
    ax.text(-10, 0.46, "Toward plate", ha="left", color=MUTED, size=9)
    ax.text(10, 0.46, "Toward dipole", ha="right", color=MUTED, size=9)
    ax.text(0, 0.46, "Shift (mm)", ha="center", size=10, color=INK, weight="bold")


def draw():
    fig = plt.figure(figsize=(11.7, 4.85), facecolor="white")
    fig.text(
        0.034, 0.922, "Slide a dielectric between two conductors", color=INK, weight="bold", size=16
    )
    fig.text(
        0.035,
        0.854,
        "A lossless cube with relative permittivity 2 at 300 MHz",
        color=MUTED,
        size=11,
    )
    fig.text(0.398, 0.77, "Reactance added by the cube (Ω)", color=INK, size=12, weight="bold")
    setup(fig.add_axes([0.006, 0.045, 0.358, 0.756]))
    curves(fig.add_axes([0.416, 0.19, 0.515, 0.53]))
    fig.savefig(HERE / "motion.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    draw()
