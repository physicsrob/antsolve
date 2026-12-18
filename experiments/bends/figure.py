"""Plot two independent diagnostics from the archived sheet calculations."""

import argparse
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .tables import read

HERE = Path(__file__).resolve().parent
INK, GRAY = "#162D40", "#455F70"
BLUE, ORANGE, GREEN = "#235988", "#B44112", "#007665"


def frame(ax, title, subtitle):
    ax.set_title(title, loc="left", color=INK, size=14, weight="bold", pad=49)
    ax.text(0, 1.105, subtitle, transform=ax.transAxes, color=GRAY, size=10)
    ax.tick_params(length=0, pad=7, colors=GRAY)
    ax.spines[:].set_visible(False)
    ax.grid(axis="y", color="#DEE6ED", linewidth=0.85)
    ax.set_axisbelow(True)


def profiles(ax, directory):
    frame(
        ax,
        "Current crowds the inside of a bend",
        "Right angle  /  1 mm wire radius  /  vary bend radius",
    )
    rows = read(directory, "profiles")
    ax.axhline(1, color=GRAY, dashes=(4, 4), lw=1.1)
    for radius, color in zip((2, 5, 10, 20), (ORANGE, "#8654A1", BLUE, GREEN), strict=True):
        selected = [
            r
            for r in rows
            if int(r["radius_mm"]) == radius
            and int(r["level"]) == 4
            and int(r["m"]) == (6 if radius == 2 else 4)
        ]
        x, y = np.array([[float(r[k]) for k in ("phi_deg", "ratio_to_mean")] for r in selected]).T
        ax.plot(x, y, lw=2.4, color=color, label=f"{radius} mm")
    ax.set(xlim=(0, 180), ylim=(0.40, 2.00), yticks=np.arange(0.5, 2.1, 0.25))
    ax.set_xticks(
        np.arange(0, 181, 30), ["0°\nInside", "30°", "60°", "90°", "120°", "150°", "180°\nOutside"]
    )
    ax.set_xlabel("Angle around the wire at mid-bend", labelpad=5)
    ax.set_ylabel("Axial current magnitude / magnitude of mean", labelpad=9)
    ax.legend(
        ncol=4,
        bbox_to_anchor=(0, 1.063),
        loc="upper left",
        borderaxespad=0,
        columnspacing=1.2,
        handlelength=1.8,
    )


def boxes(ax, directory):
    frame(
        ax,
        "A small mesh change moves the deficit",
        "Doublet  /  196 panels  /  vary straight-arm spacing between cuts",
    )
    rows = read(directory, "transition_cuts")
    ax.axhline(0, color=GRAY, dashes=(4, 4), lw=1.1)
    for name, label, color, offset in (
        ("original", "Original", BLUE, (-26, -14)),
        ("one", "One cut per arm", ORANGE, (23, -2)),
        ("smooth", "Smooth spacing", GREEN, (9, -17)),
    ):
        selected = [r for r in rows if r["level"] == "2" and r["layout"] == name]
        x, y = np.array([[float(r["half_m"]), 1e6 * float(r["upper_w"])] for r in selected]).T
        ax.plot(x, y, lw=1.7, marker=".", ms=4.4, label=label, color=color)
        i = np.argmax(abs(y))
        ax.plot(x[i], y[i], "o", ms=6.5, color=color, mec="white", mew=0.9)
        ax.annotate(
            f"{y[i]:.2f}".replace("-", "−"),
            (x[i], y[i]),
            xytext=offset,
            textcoords="offset points",
            color=color,
            weight="bold",
            ha="center",
            va="center",
        )
    ax.set(
        xlim=(0.45, 1.55),
        ylim=(-2.55, 1),
        xticks=np.arange(0.5, 1.6, 0.2),
        yticks=np.arange(-2.5, 1.01, 0.5),
    )
    ax.set_xlabel("Half-width of the box around the upper bends (m)", labelpad=21)
    ax.set_ylabel("Net outward real power (µW)", labelpad=9)
    ax.legend(
        ncol=3,
        bbox_to_anchor=(0, 1.063),
        loc="upper left",
        borderaxespad=0,
        columnspacing=1.2,
        handlelength=1.8,
    )


def draw(directory, output):
    with plt.rc_context(
        {"font.size": 10, "axes.labelcolor": INK, "legend.frameon": False, "legend.labelcolor": INK}
    ):
        fig, (left, right) = plt.subplots(1, 2, figsize=(13.0, 5.35))
        fig.subplots_adjust(left=0.071, bottom=0.18, right=0.982, top=0.775, wspace=0.24)
        profiles(left, directory)
        boxes(right, directory)
        fig.savefig(output, dpi=145, facecolor="white")
        plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output", type=Path, nargs="?", default=HERE / "bends.png")
    ap.add_argument("--data", type=Path, default=HERE / "evidence")
    args = ap.parse_args()
    draw(args.data, args.output)
