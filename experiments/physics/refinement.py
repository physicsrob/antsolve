"""Render the surface cuts and measured responses from the two close-wire controls."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np

from .check import HERE, one

INK = "#153349"
MUTED = "#466176"
GRID = "#93ACBD"
COPPER = "#AC490E"
TEAL = "#007564"


def panel(fig, center, wire, base, vertical, horizontal, label, result, *, focused):
    """Front view in units of the half-width. Wire diameter is exaggerated."""
    w = 0.177
    ax = fig.add_axes([center - w / 2, 0.296, w, 2 * w])
    ax.axis("off")
    ax.set(xlim=(-1.035, 1.035), ylim=(-1.035, 1.035), aspect="equal")
    ax.add_patch(Rectangle((-1, -1), 2, 2, facecolor="#F2F7FA", edgecolor=MUTED, lw=1.1))
    ax.vlines(base, -1, 1, color=GRID, lw=0.55)
    ax.hlines(base, -1, 1, color=GRID, lw=0.55)
    ax.vlines(vertical, -1, 1, color=TEAL, lw=(1.2 if focused else 0.8))
    ax.hlines(horizontal, -1, 1, color=TEAL, lw=1.9)
    ax.plot([0, 0], [-1, 1], color="white", lw=wire + 2)
    ax.plot([0, 0], [-1, 1], color=COPPER, lw=wire, solid_capstyle="round")
    fig.text(center, 0.243, label, ha="center", color=MUTED, fontsize=10.5)
    fig.text(
        center,
        0.174,
        result,
        ha="center",
        color=TEAL if focused else INK,
        fontsize=14,
        fontweight="bold",
    )


def figure():
    fig = plt.figure(figsize=(12, 6), facecolor="white")
    fig.text(
        0.035, 0.916, "Where should the extra mesh lines go?", color=INK, fontsize=18, weight="bold"
    )
    fig.text(
        0.036,
        0.853,
        "In each pair, the two models have the same number of unknowns.",
        color=MUTED,
        fontsize=11,
    )
    for x, label, color in (
        (0.055, "Wire in front", COPPER),
        (0.218, "Original mesh", GRID),
        (0.393, "Added lines", TEAL),
    ):
        fig.add_artist(
            Line2D(
                (x - 0.018, x + 0.009),
                (0.793, 0.793),
                transform=fig.transFigure,
                color=color,
                lw=2.6,
                solid_capstyle="round",
            )
        )
        fig.text(x + 0.016, 0.784, label, color=INK, size=10)
    for x, headline, detail in (
        (0.266, "Metal reflector", "Reactance slope at 15 mm from the wire axis"),
        (0.734, "Dielectric cube", "Conductance change at 10 mm from the wire axis"),
    ):
        fig.text(x, 0.707, headline, ha="center", color=INK, weight="bold", size=13)
        fig.text(x, 0.661, detail, ha="center", color=MUTED, size=10.5)
    fig.add_artist(
        Line2D((0.5, 0.5), (0.066, 0.739), transform=fig.transFigure, color="#D8E4EB", lw=1.1)
    )

    # Same nonuniform grid as clearance.model.grid(16,16,focus=False).
    g = np.sin(np.arange(9) * np.pi / 16)
    base = np.r_[-g[1:-1], g[:-1]]
    for x, index, case, title in (
        (0.155, 7, "outer", "At the outer edges"),
        (0.377, 0, "under", "Under the wire"),
    ):
        y = np.linspace(g[index], g[index + 1], 6)[1:-1]
        row = one("clearance/local.csv", case=case)
        panel(
            fig,
            x,
            2.6,
            base,
            np.r_[-y, y],
            [],
            title,
            f"{float(row['dX']):+.1f} Ω/m",
            focused=not index,
        )

    # The uncut face is modelled on four quadrants. Show the front face only.
    pitch = float(one("peak/strip.csv", case="local-y")["first_y_mm"]) / 500
    for x, case, title in (
        (0.623, "uniform-z", "Halve cell height"),
        (0.845, "local-y", "Narrow central cells"),
    ):
        row = one("peak/results.csv", case=case, eps=2)
        near = case == "local-y"
        panel(
            fig,
            x,
            2.6,
            [0],
            [-pitch, pitch] if near else [],
            [] if near else [-0.5, 0.5],
            title,
            f"{float(row['dg_us']):+.2f} µS",
            focused=near,
        )
    clearance = float(one("clearance/ladder.csv", ny=64, nz=64, n=64, order=16)["dX"])
    cube = float(one("peak/results.csv", case="degree-finer", eps=2)["dg_us"])
    for x, result in ((0.266, f"{clearance:+.1f} Ω/m"), (0.734, f"{cube:+.2f} µS")):
        fig.text(x, 0.074, "Finer reference mesh    " + result, ha="center", size=11, color=INK)
    fig.savefig(HERE / "refinement.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    figure()
