"""Evaluate the projected and volume reactions on identical driven currents."""

import csv
from argparse import ArgumentParser
from pathlib import Path

import torch

from antsolve.solvers._conventions import ETA

from .current import solve
from .helmholtz import evaluate


# Tube mesh, vector element degree, cells on half a wall, cells per wavelength.
RUNS = (("edge", 2, 6, 14), ("edge", 3, 9, 18), ("close", 2, 9, 18))


def study(path):
    previous = None
    with path.open("w", newline="") as stream:
        writer = None
        for grid, degree, radial, spacing in RUNS:
            if grid != previous:
                c = solve(grid)
                previous = grid
            near, wave, cosine_error, axial_error, radial_error, residual = evaluate(
                c, degree, radial, spacing
            )
            values = dict(
                grid=grid,
                degree=degree,
                radial=radial,
                spacing=spacing,
                cosine_check=cosine_error,
                axial_check=axial_error,
                radial_check=radial_error,
                power_check=residual,
            )
            for key, value in zip(
                (
                    "bare",
                    "routed",
                    "static",
                    "local_z",
                    "local_r",
                    "profile_z",
                    "range_z",
                    "self_z",
                    "profile_r",
                    "range_r",
                    "outgoing",
                ),
                (c.bare, c.z, c.electrostatic, *(1j * ETA * c.k * c.local), *near, wave),
                strict=True,
            ):
                values[key + "_R"] = value.real
                values[key + "_X"] = value.imag
            if writer is None:
                writer = csv.DictWriter(stream, fieldnames=values.keys(), lineterminator="\n")
                writer.writeheader()
            writer.writerow(values)
            stream.flush()


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    torch.set_num_threads(1)
    study(parser.parse_args().output)
