"""Generate the zero-contrast wire and dielectric cube reference tables."""

import argparse
import csv
import sys

import numpy as np

from .check_fields import cartesian
from .reference import CENTER_M, Cylinder, Dipole
from .rim import rim

MODES = 1024
PLACEMENTS = [(34, 155), (10, 155), (4, 155), (1, 155), (1, 210)]


def center(gap_mm, z_mm):
    return (-(41 + gap_mm) / 1000, 0.025, z_mm / 1000)


def result(label, model, count, order, gap=34, z=155, values=None, **options):
    d = model.dipole
    if values is None:
        values = model.slopes(center(gap, z), order=order, **options)
    data = dict(
        method=label,
        modes_or_cuts=count,
        gap_mm=gap,
        center_z_mm=z,
        order=order,
        f_hz=d.frequency_hz,
        feed_mm=1000 * d.drive_width_m,
    )
    for name, v in zip(("Z_ohm", "S_ohm", "Tx_ohm_m", "Tz_ohm_m"), (model.impedance, *values)):
        data[name + "_real"] = v.real
        data[name + "_imag"] = v.imag
    return data


def displaced_slopes(model, step_mm, order):
    """Central difference of volume integrals, with rigid translation in metres."""
    slopes = [model.slopes(order=order)[0]]
    delta = step_mm / 1000
    for direction in np.eye(3)[[0, 2]]:
        plus = model.slopes(CENTER_M + delta * direction, order=order)[0]
        minus = model.slopes(CENTER_M - delta * direction, order=order)[0]
        slopes.append((plus - minus) / (2 * delta))
    return slopes


def cylinder():
    for n in (128, 256, 512, MODES):
        model = Cylinder(n, matrix_modes=MODES)
        for gap, z in PLACEMENTS:
            order = 12 if gap >= 10 else 24
            yield result("tube", model, n, order, gap, z)
            if n == MODES:
                yield result("axis_emitter", model, n, order, gap, z, axial=True)
                yield result("cubature", model, n, order + 8, gap, z)

    for gap, z, order in [(34, 155, 12), (1, 210, 24)]:
        yield result("tail_28", model, n, order, gap, z, tail=28)
        yield result("spectral_20", model, n, order, gap, z, spectral_order=20)

    shorter = Cylinder(MODES, cutoff=8192)
    for gap, z, order in [(34, 155, 12), (1, 210, 24)]:
        yield result("operator_8192", shorter, n, order, gap, z)

    yield result("cartesian", model, n, 16, values=cartesian(model, order=16))
    for step in (1, 0.5, 0.25, 0.125, 0.0625, 0.03125):
        yield result(f"fd_{step}_mm", model, n, 12, values=displaced_slopes(model, step, 12))


def default():
    from .wire import BareWire

    for scale in (1, 2, 4, 8):
        model = BareWire(10 * scale, scale)
        for gap, z in PLACEMENTS:
            order = 12 if gap >= 10 else 20
            if z == 210:
                order = 10  # Additional panels clustered around the rim.
            yield result("default", model, 21 * scale, order, gap, z)
            if scale == 4:
                yield result("default_cubature", model, 21 * scale, order + 6, gap, z)


def ilic():
    # Illustrative axis-to-face distance and two alternative distributed drives.
    for frequency in (150_000_000, 275_000_000):
        for feed_m in (0.01, 1 / 21):
            d = Dipole(0.5, 0.0005, feed_m, frequency)
            for size, order in ((512, 24), (1024, 24), (1024, 32)):
                model = Cylinder(size, d, matrix_modes=MODES)
                values = model.slopes((-0.51, 0.0, 0.0), 1.0, order=order)
                yield result("ilic_geometry", model, size, order, 9.5, 0, values)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", choices=("bare", "cylinder", "default", "ilic", "rim"))
    table = parser.parse_args().table
    methods = {
        "bare": [cylinder, default],
        "cylinder": [cylinder],
        "default": [default],
        "ilic": [ilic],
        "rim": [rim],
    }
    writer = None
    for method in methods[table]:
        for row in method():
            if writer is None:
                writer = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            sys.stdout.flush()


if __name__ == "__main__":
    main()
