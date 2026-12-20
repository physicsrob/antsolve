"""Centered box, independent directional tests and a displaced second port."""

from argparse import ArgumentParser
from csv import DictWriter
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy import linalg

from .model import Case, mesh, radiation, solve

REFERENCE = Case(4, 8, rings=6, axial=32, sides=16, order=10, degree=5)
SMALL = Case(2, 4, rings=3, axial=16, order=8, degree=5, audit=True)


def centered():
    c = REFERENCE
    yield "reference", c
    yield "box4", replace(c, half_width=2, height=4)
    yield "box12", replace(c, half_width=6, height=12)
    yield "height4", replace(c, height=4)
    yield "height12", replace(c, height=12)
    yield "rings3", replace(c, rings=3)
    yield "rings9", replace(c, rings=9)
    yield "axial16", replace(c, axial=16)
    yield "axial64", replace(c, axial=64)
    yield "sides8", replace(c, sides=8)
    yield "sides24", replace(c, sides=24)
    yield "diagonal", replace(c, flip=True)
    yield "quadrature", replace(c, order=14, degree=6)
    yield "fine", replace(c, half_width=6, height=12, axial=64, sides=24)


def exchange():
    c = replace(SMALL, dipole=True)
    yield "bonded8", c
    yield "bonded12", replace(c, order=12)
    yield "lifted12", replace(c, lift_mm=10, order=12)
    yield "refined", replace(c, half_width=3, height=6, rings=5, axial=32, audit=False)


def _defect(z):
    a, b = z[0, 1], z[1, 0]
    return 2 * abs(a - b) / (abs(a) + abs(b))


def measure(name, c):
    m = mesh(c)
    y, x = solve(c, m)
    g = (y + y.conj().T) / 2
    d, u = np.linalg.eigh(g)
    assert d[0] > 0
    gram = radiation(c, m, x)
    ratio = gram.diagonal().real / g.diagonal().real
    # Form the nearly cancelling current before the far-field integration.
    weak = radiation(c, m, x @ u[:, :1])[0, 0].real
    worst = np.max(abs(linalg.eigvalsh(gram, g) - 1))
    control = ""
    if name in ("reference", "bonded12", "fine"):
        fine = radiation(c, m, x, polar=16, azimuth=48, order=6)
        control = np.max(abs((gram - fine).diagonal() / g.diagonal()))
    # Outward RWG flux from roof triangles enters the rod along the shared rim.
    shared = m.inc[np.repeat(m.part == 0, 3)][:, m.rim]
    rim = len(m.copies) * (shared @ x[m.rim]).sum(axis=0)
    assert len(m.rim) * len(m.copies) == (0 if c.lift_mm else c.sides)
    fields = dict(
        case=name,
        width=2 * c.half_width,
        height=c.height,
        rings=c.rings,
        axial=c.axial,
        sides=c.sides,
        flip=int(c.flip),
        lift_mm=c.lift_mm,
        order=c.order,
        degree=c.degree,
        directional=int(c.audit),
        unknowns=len(x),
        base_G_mS=1e3 * y[0, 0].real,
        base_B_mS=1e3 * y[0, 0].imag,
        raised_G_mS=1e3 * y[1, 1].real,
        raised_B_mS=1e3 * y[1, 1].imag,
        raised_rim_real_mA=1e3 * rim[1].real,
        raised_rim_imag_mA=1e3 * rim[1].imag,
        base_raised_exchange=_defect(y),
        min_G_pS=1e12 * d[0],
        min_accepted_pW=0.5e12 * d[0],
        min_mode_radiation_pW=0.5e12 * weak,
        passive_min_G_uS=1e6 * np.linalg.eigvalsh(g[1:, 1:])[0],
        base_ratio=ratio[0],
        raised_ratio=ratio[1],
        max_port_defect=max(abs(ratio - 1)),
        worst_mixture_defect=worst,
        radiation_control=control,
    )
    if c.dipole:
        fields["dipole_ratio"] = ratio[-1]
        for i, key in enumerate(("base", "raised")):
            # Other impressed voltages are zero, then invert only this pair.
            p = np.ix_([i, 3], [i, 3])
            z = np.linalg.inv(y[p])
            for suffix, value in (("12", z[0, 1]), ("21", z[1, 0])):
                fields[f"{key}_R{suffix}_ohm"] = value.real
                fields[f"{key}_X{suffix}_ohm"] = value.imag
            fields[f"{key}_exchange"] = _defect(z)
    return fields


def write(directory, label, cases, evaluate=measure):
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / f"{label}.csv").open("w", newline="") as stream:
        for i, (name, c) in enumerate(cases):
            row = evaluate(name, c)
            if i == 0:
                writer = DictWriter(stream, tuple(row), lineterminator="\n")
                writer.writeheader()
            writer.writerow({k: f"{v:.13g}" if isinstance(v, float) else v for k, v in row.items()})
            stream.flush()
            print(label, name, flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--only", choices=("center", "exchange"))
    opts = parser.parse_args()
    if opts.only != "exchange":
        write(opts.directory, "center", centered())
    if opts.only != "center":
        write(opts.directory, "exchange", exchange())
