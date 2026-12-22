"""Regenerate the two comparison plots from the saved CSVs. Requires Matplotlib."""

import csv
from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
INK, TEAL, AMBER, GUIDE = "#142e42", "#007b76", "#c0461a", "#d5dfe6"


def table(path):
    with (HERE / path).open() as src:
        return list(csv.DictReader(src))


def new(title, labels, handles):
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.65), sharey=False)
    fig.subplots_adjust(left=0.082, right=0.974, bottom=0.17, top=0.68, wspace=0.19)
    fig.text(0.035, 0.906, title, fontsize=16, weight="bold", color=INK)
    fig.legend(
        handles=handles,
        loc="upper left",
        bbox_to_anchor=(0.026, 0.889),
        ncol=len(handles),
        frameon=False,
        columnspacing=2.1,
    )
    for ax, label in zip(axes, labels):
        ax.set_title(label, loc="left", weight="bold", fontsize=11, pad=8)
        ax.tick_params(length=0, pad=5)
        ax.spines[:].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=GUIDE, linewidth=0.6)
    return fig, axes


def site():
    data = table("nbs/scan.csv")
    frequencies = sorted({int(row["mhz"]) for row in data})
    fig, axes = new(
        "How far did the predicted path loss miss the NBS reading?",
        ("Horizontal dipoles", "Vertical dipoles"),
        [
            Line2D([], [], marker=shape, c=c, lw=0, label=f"{d} m")
            for shape, c, d in zip("os^", (TEAL, INK, AMBER), (3, 10, 30))
        ]
        + [
            mpl.patches.Patch(
                color="#e8f1f4", label="NBS worst-case measurement budget (±1.47 dB)"
            )
        ],
    )
    for ax, pol in zip(axes, "hv"):
        ax.axhspan(-1.47, 1.47, facecolor="#e8f1f4", zorder=-1)
        ax.axhline(0, linewidth=1.0, color="#64798d")
        for row in data:
            if row["pol"] != pol:
                continue
            j = (3, 10, 30).index(int(row["separation_m"]))
            x = frequencies.index(int(row["mhz"])) + (j - 1) * 0.17
            y = float(row["error_db"])
            ax.scatter(
                [x],
                [y],
                s=42,
                color=(TEAL, INK, AMBER)[j],
                marker="os^"[j],
                edgecolor="white",
                linewidth=0.65,
                zorder=3,
            )
            if abs(y) > 1.47:
                ax.annotate(
                    f"{y:+.2f}",
                    (x, y),
                    (8, -3),
                    textcoords="offset points",
                    size=9,
                    color=AMBER,
                    weight="bold",
                )
        ax.set(
            xticks=range(len(frequencies)),
            xticklabels=frequencies,
            xlim=(-0.57, 5.57),
            yticks=range(-2, 3),
            ylim=(-2.05, 2.05),
        )
        ax.set_xlabel("Frequency (MHz)", labelpad=7)
    axes[0].set_ylabel("Prediction minus measurement (dB)", labelpad=9)
    fig.savefig(HERE / "nbs" / "error.png", dpi=160)
    plt.close(fig)


def dipole():
    measured = table("dipole/measured.csv")
    calc = [
        r
        for r in table("dipole/predicted.csv")
        if r["pins"] == "1" and r["factor"] == "1"
    ]
    x = [int(r["MHz"]) / 1000 for r in calc]
    fig, axes = new(
        "The same dipole, before and after feed mismatch",
        ("Broadside gain", "Realized gain with a 100 Ω reference"),
        [
            Line2D([], [], c=INK, ls="--", lw=1.9, label="Hertel’s measured curve"),
            Line2D([], [], c=TEAL, lw=2.0, label="Antsolve, isolated dipole"),
            Line2D([], [], c=AMBER, lw=1.6, label="Antsolve, two dipoles 1.19 m apart"),
        ],
    )

    def series(rows, key):
        return [float(r[key]) for r in rows]

    for i, ax in enumerate(axes):
        if i == 1:
            ax.plot(x, series(calc, "Gr_pair"), c=AMBER, lw=1.6)
        ax.plot(x, series(calc, ("G_y", "Gr_y")[i]), c=TEAL, lw=2)
        ax.plot(x, series(measured, ("G", "Gr")[i]), c=INK, lw=1.9, ls=(0, (3, 2)))
        ax.set(
            xlim=(0.46, 3.81),
            xticks=[0.5, 1, 1.5, 2, 2.5, 3, 3.5],
            ylim=(0, 3.5 if i == 0 else 1.75),
            yticks=[j * (0.5 if i == 0 else 0.25) for j in range(8)],
        )
        ax.set_xlabel("Frequency (GHz)", labelpad=7)
    axes[0].set_ylabel("Linear gain", labelpad=9)
    fig.savefig(HERE / "dipole" / "gain.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    with mpl.rc_context(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": INK,
            "ytick.color": INK,
        }
    ):
        site()
        dipole()
