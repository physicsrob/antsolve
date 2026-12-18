"""Show actual triangle vertices around the elbow, drive and three-way seam."""

import argparse
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import to_rgb

from . import faceted_line, facets

X, Y, Z = np.eye(3)
INK = "#162D40"
SLATE = "#455F70"


def unit(x):
    return x / np.linalg.norm(x)


def scene(ax, mesh, center, horizontal, gaze, width, bar, label, title, subtitle):
    """Local orthographic view in millimeters. Discard back-facing triangles."""
    n = unit(gaze)
    ex = unit(horizontal - horizontal.dot(n) * n)
    ey = np.cross(n, ex)
    xyz = mesh.points[mesh.triangles]
    p = 1000 * (xyz - center)
    normal = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    normal = normal / np.linalg.norm(normal, axis=1, keepdims=True)
    uv = p @ np.stack((ex, ey), axis=-1)
    visible = normal @ n > 0
    depth = p.mean(axis=1) @ n
    keep = np.flatnonzero(visible)
    order = keep[np.argsort(depth[keep])]
    lit = np.maximum(0, normal @ unit(n + ey - ex * 0.48))
    highlight = mesh.drive.any(axis=1)

    def shade(shadow, bright):
        a = np.array(to_rgb(shadow))
        b = np.array(to_rgb(bright))
        return a + (b - a) * (lit[:, None] ** 0.75)

    colors = np.where(highlight[:, None], shade("#CA5320", "#FFD58A"), shade("#32678B", "#B8E5EF"))
    edge = np.where(highlight[:, None], to_rgb("#A64319"), to_rgb("#244F68"))
    faces = PolyCollection(
        uv[order],
        facecolors=colors[order],
        edgecolors=edge[order],
        linewidths=0.30,
        antialiased=True,
        joinstyle="round",
    )
    ax.add_collection(faces)
    height = width * 0.67
    ax.set(
        xlim=(-width / 2, width / 2),
        ylim=(-height / 2, height / 2),
        aspect="equal",
        facecolor="#F2F7FA",
    )
    ax.set_xticks([])
    ax.set_yticks([])
    ax.spines[:].set_visible(False)
    ax.set_title(title, loc="left", fontsize=13, color=INK, pad=29, weight="bold")
    ax.text(0, 1.048, subtitle, transform=ax.transAxes, fontsize=9.5, color=SLATE)
    start = width * 0.44 - bar
    y = -0.415 * height
    ax.plot([start, width * 0.44], [y, y], c=INK, lw=2, solid_capstyle="butt")
    ax.text(
        start + bar * 0.5,
        y + 0.035 * height,
        label,
        fontsize=9,
        color=INK,
        ha="center",
        va="bottom",
    )


def draw(output):
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.85))
    fig.subplots_adjust(left=0.022, right=0.985, top=0.792, bottom=0.058, wspace=0.073)
    scene(
        axes[0],
        facets.bend(2, 12),
        0.010 * X - 0.005 * Z,
        X,
        0.35 * X - Y + 0.35 * Z,
        26,
        5,
        "5 mm",
        "Right-angle bend",
        "10 mm bend radius, 1 mm wire radius",
    )
    scene(
        axes[1],
        faceted_line.mesh(1, 12),
        1.010 * Z,
        Y,
        X + 0.20 * Y + 0.42 * Z,
        66,
        10,
        "10 mm",
        "Feeder and source",
        "50 mm spacing, 40 mm driven span in orange",
    )
    scene(
        axes[2],
        facets.fan(2, 12),
        0.0103 * X + 0.00048 * Z,
        X,
        0.37 * X - Y + 0.38 * Z,
        4.8,
        1,
        "1 mm",
        "Three-way junction",
        "60° fan, 0.5 mm wire radius",
    )
    fig.savefig(output, dpi=145, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "output", type=Path, nargs="?", default=Path(__file__).with_name("shapes.png")
    )
    draw(parser.parse_args().output)
