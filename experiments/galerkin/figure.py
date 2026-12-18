"""Optional static figure made from the recorded comparison and flux measurements."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .compare import read, records, references, z

INK = "#12283e"
MUTED = "#42576c"
COLORS = ("#b84d19", "#00796e")
LABELS = ("Center testing", "Galerkin testing")
METHODS = ("center", "galerkin")


def draw(path):
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 11.5,
            "text.color": INK,
            "axes.labelcolor": MUTED,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "axes.edgecolor": "#bbc7ce",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
            "axes.axisbelow": True,
            "xtick.major.size": 0,
            "ytick.major.size": 0,
            "xtick.major.pad": 7,
            "ytick.major.pad": 6,
        }
    )
    fig, (a, b) = plt.subplots(1, 2, figsize=(13.5, 5.8))
    fig.subplots_adjust(left=0.071, right=0.979, top=0.748, bottom=0.233, wspace=0.232)
    for ax in (a, b):
        ax.grid(axis="y", color="#dde5ea", lw=0.8)
    for ax, title, subtitle in (
        (
            a,
            "Reactance drifts as the mesh changes",
            "0.5 m dipole at 299.792458 MHz   ·   Three drive segments",
        ),
        (
            b,
            "Local power discrepancies can cancel",
            "5 cm feeder spacing at 7.1 MHz   ·   25 segments",
        ),
    ):
        ax.text(0, 1.32, title, fontsize=15.3, weight="bold", transform=ax.transAxes)
        ax.text(0, 1.2, subtitle, fontsize=11, color=MUTED, transform=ax.transAxes)

    hz = 299_792_458
    table = records("primary")
    counts = (8, 10, 16, 24, 32, 37, 48, 64, 80, 96, 128)
    a.set_xscale("log", base=2)
    a.set_xticks([8, 16, 24, 32, 48, 64, 96, 128], labels=[8, 16, 24, 32, 48, 64, 96, 128])
    a.set_ylim(42.8, 54.2)
    a.set_yticks(range(44, 55, 2))
    a.set_xlabel("Passive segments per arm", labelpad=9)
    a.set_ylabel("Reactance (Ω)", labelpad=9)
    target = z(references()["single", hz]).imag
    baseline = a.axhline(target, color=INK, lw=1.4, ls=(0, (4, 3)))
    lines = []
    for method, color, marker in zip(METHODS, COLORS, ("o", "s"), strict=True):
        y = [z(table["dipole", hz, n, 3, "uniform", method]).imag for n in counts]
        (line,) = a.plot(counts, y, color=color, lw=2.5, marker=marker, ms=6, mec="white", mew=0.9)
        lines.append(line)

    rows = {
        r["method"]: r
        for r in read("flux")
        if r["segments"] == "25" and r["half_side_m"] == "0.5" and r["surface_order"] == "24"
    }
    x = np.arange(4)
    b.axhline(0, color="#91a3b2", lw=1)
    b.axvline(2.5, color="#c3cfd9", lw=1, ls="--")
    for i, (method, color) in enumerate(zip(METHODS, COLORS, strict=True)):
        y = [float(rows[method][key + "_uW"]) for key in ("upper", "drive", "remainder", "global")]
        bars = b.bar(x + 0.19 * (2 * i - 1), y, color=color, width=0.34)
        labels = [
            f"{v:+.1f}" if abs(v) >= 0.05 else ("≈0" if abs(v) < 0.001 else f"{v:+.2f}") for v in y
        ]
        b.bar_label(bars, labels=labels, padding=5, fontsize=10.5, color=color)
    b.set_xticks(x, labels=["Upper bends", "Drive", "Rest", "Total"])
    b.set_ylim(-81, 95)
    b.set_yticks(range(-75, 76, 25))
    b.set_ylabel("Power discrepancy (µW)", labelpad=8)
    b.tick_params(axis="x", labelsize=11)
    b.text(
        0.5,
        -0.192,
        "Rest is inferred by subtraction.",
        ha="center",
        transform=b.transAxes,
        fontsize=10.5,
        color=MUTED,
    )
    fig.legend(
        [*lines, baseline],
        [*LABELS, "Independent cylinder reference (dipole)"],
        frameon=False,
        ncol=3,
        bbox_to_anchor=(0.51, 0.013),
        loc="lower center",
        handlelength=2.8,
        columnspacing=2.9,
    )
    fig.savefig(path, dpi=160, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    draw(parser.parse_args().output)
