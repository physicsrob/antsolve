"""Compare the isolated oblique tube to two axial references at fixed drive width."""

import csv
from pathlib import Path
import sys

import numpy as np
import torch

from antsolve.solvers.joint import metal, tube
from antsolve.solvers.joint.types import K_PER_HZ

HERE = Path(__file__).resolve().parent
FREQUENCY = 299_792_458


def _record(file, **matching):
    with file.open(newline="") as rows:
        (row,) = [
            r for r in csv.DictReader(rows) if all(r[k] == str(v) for k, v in matching.items())
        ]
        return row


def _impedance(level, around):
    center = np.array([0.0, 0.18, 0.0])
    arm = np.array([0.0, 0.15, 0.2])
    port = tube.dipole(center - arm, center + arm, 0.001, 0.5 / 21, level=level, around=around)
    b = torch.from_numpy(metal.drive(port)).to(torch.complex128)
    z = torch.from_numpy(metal.matrix(port.surface, K_PER_HZ * FREQUENCY))
    solution = torch.linalg.solve(z, b)
    return len(b), (1 / (b @ solution)).item()


def study():
    reference = _record(
        HERE.parents[1] / "physics/cube/bare.csv",
        method="tube",
        modes_or_cuts=1024,
        gap_mm=34,
        center_z_mm=155,
        f_hz=FREQUENCY,
    )
    cylinder = complex(float(reference["Z_ohm_real"]), float(reference["Z_ohm_imag"]))
    for level, around in ((1, 8), (1, 12), (2, 8), (2, 12)):
        edges, z = _impedance(level, around)
        row = _record(
            HERE.parents[1] / "bends/evidence/rwg_straight.csv",
            case="straight",
            level=level,
            sides=around,
            diagonal="plain",
            order=12,
            degree=5,
        )
        if edges != int(row["edges"]):
            raise AssertionError("edge count changed")
        polygon = complex(float(row["r_ohm"]), float(row["x_ohm"]))
        yield dict(
            level=level,
            around=around,
            edges=edges,
            r_ohm=z.real,
            x_ohm=z.imag,
            polygon_difference_ohm=abs(z - polygon),
            cylinder_difference_pct=100 * abs(z / cylinder - 1),
        )


def main():
    writer = None
    for row in study():
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
        sys.stdout.flush()
        if not (row["polygon_difference_ohm"] < 0.001 and row["cylinder_difference_pct"] < 1):
            raise AssertionError("compare the uniform drive and isolated tube references")


if __name__ == "__main__":
    main()
