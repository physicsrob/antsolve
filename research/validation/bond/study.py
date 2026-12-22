"""Measured monopole on a cube. Hold every physical input fixed across refinements."""

from argparse import ArgumentParser
import csv
from math import sqrt
from pathlib import Path

import numpy as np
from scipy import linalg

from antsolve import DefaultSolver
from antsolve.solvers.joint import metal
from antsolve.solvers.joint.bond import bonded_rod
from antsolve.solvers.joint.types import K_PER_HZ

from ..square import sector

CASES = ("center", "corner")
MHZ = (1060, 1120, 1140, 1160, 1180, 1200, 1280, 1340)
LANDMARK = {"center": 1140, "corner": 1180}


def geometry(position, control):
    offset = (0.0, 0.0) if position == "center" else (0.0515 / sqrt(2),) * 2
    return bonded_rod(
        0.1,
        0.1,
        0.06,
        0.0008,
        0.0075,
        height=0.1,
        offset=offset,
        grounded=control == "image",
        screen=None if control == "image" else 0.780,
        screen_cells=12 if control == "margin" else 8,
        rings=24 if control == "rings" else 12,
        axial=32 if control == "rod" else 16,
        divisions=6 if control == "box" else 4,
        vertical=6 if control == "box" else 4,
    )


def drives(p):
    return (p, p.with_drive(0.0225, 0.0075), p.with_drive(0.0375, 0.0075))


def reduced(p, hz, diagonal, order):
    """Project only in the vertical mirrors preserved by this mounting."""
    q = sector.diagonal(p) if diagonal else sector.eighth(p)
    copies = 2 if diagonal else 8
    d = np.column_stack([metal.drive(port) for port in drives(q)])
    z = sector.matrix(q.surface, hz * K_PER_HZ, order=order, diagonal=diagonal)
    j = linalg.solve(z, d, assume_a="sym")
    y = copies * (d.T @ j)
    residual = np.linalg.norm(z @ j - d, axis=0) / np.linalg.norm(d, axis=0)
    return y, q.surface.n, residual.max(), None


def full(p, hz, order):
    """Exercise the public solve and integrate radiation independently."""
    system = DefaultSolver().prepare_surfaces(drives(p), frequency_hz=hz, order=order)
    tx = system.solve_drives(np.eye(3))
    y = np.column_stack([s.current.numpy() for s in tx])
    ratio = (tx[0].radiated_power(order=24) / tx[0].accepted_power).item()
    return y, system.unknowns, tx[0].relative_residual, ratio


def predict(position, mhz, control):
    p = geometry(position, control)
    hz = mhz * 1e6
    order = 12 if control == "order" else 8
    if control in ("full", "image"):
        y, n, residual, ratio = full(p, hz, order)
    else:
        y, n, residual, ratio = reduced(p, hz, position == "corner", order)
    g = (y + y.conj().T) / 2
    minimum = np.linalg.eigvalsh(g)[0]
    defect = np.max(abs(y - y.T))
    return dict(
        position=position,
        mhz=mhz,
        case=control,
        full_edges=p.surface.n,
        unknowns=n,
        G_mS=1e3 * y[0, 0].real,
        B_mS=1e3 * y[0, 0].imag,
        raised_G_mS=1e3 * y[1, 1].real,
        raised_B_mS=1e3 * y[1, 1].imag,
        min_G_pS=1e12 * minimum,
        exchange_S=defect,
        residual=residual,
        radiation_ratio=ratio,
    )


def cases(mode):
    for position in CASES:
        f = LANDMARK[position]
        if mode == "sweep":
            for mhz in (f, *(m for m in MHZ if m != f)):
                yield position, mhz, "finite"
        elif mode == "public":
            for control in ("full", "image"):
                yield position, f, control
        else:
            for control in ("margin", "rings", "rod", "box", "order"):
                yield position, f, control


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("sweep", "public", "controls"))
    parser.add_argument("path", type=Path)
    options = parser.parse_args()
    with options.path.open("x") as out:
        writer = None
        for key in cases(options.mode):
            result = predict(*key)
            if writer is None:
                writer = csv.DictWriter(out, tuple(result), lineterminator="\n")
                writer.writeheader()
            writer.writerow(
                {k: f"{v:.12g}" if isinstance(v, float) else v for k, v in result.items()}
            )
            out.flush()
            print(*key, result["G_mS"], result["B_mS"], result["min_G_pS"], flush=True)


if __name__ == "__main__":
    main()
