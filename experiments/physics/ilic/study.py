"""Representative Fig. 6 solutions. Write the selected CSV to stdout."""

import argparse
import csv
import sys
from dataclasses import replace
from pathlib import Path

from ..cube.reference import Cylinder
from .gaussian import Kernel
from .radiation import radiated
from .solve import mesh, solve
from .wire import coupling, geometry


def sample(
    n,
    level,
    drives=("p6",),
    *,
    modes=256,
    coupled=80,
    cutoff=8192,
    material_order=8,
    gap=0.01,
    rtol=1e-8,
    projected=False,
    point_cutoff=32768,
    **quadrature,
):
    mhz = 10 + n * 590 / 60
    dipole = geometry(mhz)
    grid = mesh(level, gap=gap)
    kernel = Kernel(grid, dipole.k, material_order)
    point_degrees = [int(d[1:]) for d in drives if d.startswith("p")]
    if point_degrees and not projected:
        point_fields = coupling(dipole, grid, max(point_degrees), point=True, **quadrature)
    if projected or len(point_degrees) < len(drives):
        tube_fields = coupling(dipole, grid, coupled, **quadrature)
    for drive in drives:
        degree = int(drive[1:]) if drive.startswith("p") else None
        if degree is None:
            width = {"10mm": 0.01, "47.62mm": 1 / 21}[drive]
            wire = replace(dipole, drive_width_m=width)
        else:
            wire = dipole
        point = degree is not None and not projected
        c = point_fields[..., :degree] if point else tube_fields
        a = solve(
            wire,
            kernel,
            c,
            modes=modes,
            degree=degree,
            point=point,
            cutoff=point_cutoff if point else cutoff,
            rtol=rtol,
        )
        delta = a.loaded - a.bare
        dy = 1e6 * (1 / a.loaded - 1 / a.bare)
        accepted = (0.5 / a.loaded).real
        output = radiated(dipole, grid, a, order=20)
        yield dict(
            n=n,
            mhz=mhz,
            drive=drive,
            level=level,
            bare_r=a.bare.real,
            bare_x=a.bare.imag,
            loaded_r=a.loaded.real,
            loaded_x=a.loaded.imag,
            delta_r=delta.real,
            delta_x=delta.imag,
            delta_g_us=dy.real,
            delta_b_us=dy.imag,
            slope_r=a.slope.real,
            slope_x=a.slope.imag,
            accepted_mw=1000 * accepted,
            radiated_mw=1000 * output,
            power_relative=abs(1 - output / accepted),
            iterations=a.iterations,
            residual=a.residual,
        )


def write(rows, stream=sys.stdout):
    writer = None
    for row in rows:
        if writer is None:
            writer = csv.DictWriter(stream, fieldnames=row, lineterminator="\n")
            writer.writeheader()
        writer.writerow(
            {k: format(v, ".11g") if isinstance(v, float) else v for k, v in row.items()}
        )
        stream.flush()


def loaded(samples):
    for n in samples:
        levels = [4, 6, 8] if n == 26 else [6, 8]
        if n in (25, 26, 27):
            levels.append(10)
        for level in levels:
            drives = ["p6"]
            if level == 8 and n in (14, 26):
                drives += ["10mm", "47.62mm"]
                if n == 26:
                    drives += ["p4", "p8"]
            yield from sample(n, level, drives)


def controls():
    for label, opts in (
        ("basis256", dict(projected=True)),
        ("basis512", dict(projected=True, modes=512, cutoff=16384)),
        ("projection", dict(projected=True, coupled=128, order=14, tail=36, spectral_order=16)),
        ("volume", dict(projected=True, material_order=11, rtol=1e-11)),
        ("clearance", dict(projected=True, gap=0.0105)),
        (
            "direct",
            dict(
                point_cutoff=65536,
                order=14,
                tail=36,
                spectral_order=16,
                material_order=11,
                rtol=1e-11,
            ),
        ),
    ):
        for row in sample(26, 6, **opts):
            yield dict(control=label, **row)


def slopes():
    """No loaded solves here. Use the bare currents from the separate tube study."""
    with (Path(__file__).parents[1] / "cube" / "ilic.csv").open() as stream:
        references = [
            row
            for row in csv.DictReader(stream)
            if row["modes_or_cuts"] == "512" and row["f_hz"] == "275000000"
        ]
    dipole = geometry(275)
    for level in (4, 6, 8, 10, 12):
        grid = mesh(level)
        c = coupling(dipole, grid, 128).reshape(-1, 128)
        for row in references:
            width = float(row["feed_mm"]) / 1000
            wire = replace(dipole, drive_width_m=width)
            model = Cylinder(512, wire)
            ref = complex(float(row["S_ohm_real"]), float(row["S_ohm_imag"]))
            z_ref = complex(float(row["Z_ohm_real"]), float(row["Z_ohm_imag"]))
            if abs(model.impedance - z_ref) > 1e-5:
                raise ArithmeticError("reference impedance mismatch")
            for count in (80, 128):
                field = c[:, :count] @ model.c[:count]
                slope = wire.factor * (field @ field)
                yield dict(
                    mhz=275,
                    feed_mm=width * 1000,
                    level=level,
                    coupled=count,
                    slope_r=slope.real,
                    slope_x=slope.imag,
                    ref_r=ref.real,
                    ref_x=ref.imag,
                    relative=abs(slope / ref - 1),
                )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", choices=("loaded", "controls", "slopes"))
    parser.add_argument("--n", type=int, nargs="+", default=[14, 19, 25, 26, 27, 40])
    args = parser.parse_args()
    if args.table == "loaded":
        write(loaded(args.n))
    elif args.table == "controls":
        write(controls())
    else:
        write(slopes())
