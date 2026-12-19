"""Compare the objective seen by a tuner as one wire slides past the other."""

from argparse import ArgumentParser
import csv
from pathlib import Path

import numpy as np


def sweep(solver):
    import torch
    from .models import offset_pair

    rows = []
    for shift in range(700, 801):
        x = torch.tensor(float(shift), dtype=torch.float64, requires_grad=True)
        z = offset_pair(solver, x)
        slope = torch.autograd.grad(z.imag, x)[0]
        rows.append((shift, z.imag.item(), slope.item()))
    return np.array(rows).T


def plot(folder):
    import matplotlib.pyplot as plt

    with (folder / "evidence" / "ports.csv").open() as file:
        rows = [
            r
            for r in csv.DictReader(file)
            if r["method"] == "hybrid" and r["dimension"] == "offset"
        ]
    check = np.array(
        [
            (
                float(r["case"].split("-")[1]),
                float(r["reference_x_ohm"]),
                float(r["reference_dx_ohm_per_unit"]),
            )
            for r in rows
        ]
    ).T
    samples = np.loadtxt(folder / "evidence" / "offset.csv", delimiter=",", skiprows=1).T
    installed, hybrid = samples[:3], samples[[0, 3, 4]]
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 3.8))
    fig.subplots_adjust(left=0.065, bottom=0.28, right=0.975, top=0.86, wspace=0.23)
    ink = "#1f323b"
    for i, (ax, title) in enumerate(zip(axes, ("Reactance (Ω)", "Reactance slope (Ω/mm)")), 1):
        ax.set_title(title, loc="left", fontsize=13, color=ink, pad=12, weight="bold")
        ax.spines[:].set_visible(False)
        ax.tick_params(axis="both", length=0, labelsize=10, labelcolor=ink, pad=6)
        ax.set_xlim(697, 803)
        ax.set_xticks([700, 725, 750, 775, 800])
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dbe4e6", linewidth=0.8)
        ax.set_xlabel("Axial offset (mm)", color=ink, fontsize=10, labelpad=6)
        ax.plot(
            installed[0], installed[i], color="#be5020", lw=2, ls="--", label="Installed Galerkin"
        )
        ax.plot(hybrid[0], hybrid[i], color="#006b79", lw=2.5, label="Hybrid integration")
        ax.plot(
            check[0],
            check[i],
            color=ink,
            marker="o",
            ls="none",
            ms=5.5,
            markerfacecolor="white",
            markeredgewidth=1.6,
            label="Independent calculation",
        )
    axes[0].set_yticks([-330, -325, -320, -315, -310])
    axes[0].set_ylim(-331, -307)
    axes[1].set_yticks([-0.6, -0.3, 0, 0.3, 0.6])
    axes[1].set_ylim(-0.73, 0.68)
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        ncol=3,
        loc="lower center",
        frameon=False,
        fontsize=10,
        labelcolor=ink,
        bbox_to_anchor=(0.5, 0.02),
    )
    fig.savefig(folder / "offset.png", dpi=150, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    folder = Path(__file__).parent
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--measure", action="store_true")
    if parser.parse_args().measure:
        from necneo import Galerkin
        from .study import Study

        data = np.vstack((sweep(Galerkin()), sweep(Study())[1:])).T
        np.savetxt(
            folder / "evidence" / "offset.csv",
            data,
            delimiter=",",
            fmt="%.12g",
            comments="",
            header="offset_mm,installed_x_ohm,installed_dx_ohm_mm,hybrid_x_ohm,hybrid_dx_ohm_mm",
        )
    else:
        plot(folder)
