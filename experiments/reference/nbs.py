"""Yagi Antenna Design by Peter P. Viezbicke, NBS TN 688 (1976).

https://doi.org/10.6028/NBS.TN.688

These are reconstructions of six measured antennas. Table 1 supplies the
parasitic elements. See benchmarks/nbs/README.md for explicit assumptions.
"""

import csv
from collections import namedtuple
from dataclasses import dataclass, replace
from math import pi

import numpy as np

from ..tensor.wire import C0, ETA, Plan
from .engine import prepare
from .models import ROOT, Model, Wire

Yagi = namedtuple("Yagi", "length reflector step directors gain")
ARRAYS = (
    Yagi(0.4, 482, 0.200, [424], 7.1),
    Yagi(0.8, 482, 0.200, [428, 424, 428], 9.2),
    Yagi(1.2, 482, 0.250, [428, 420, 420, 428], 10.2),
    Yagi(2.2, 482, 0.200, [432, 415, 407, 398, 390, 390, 390, 390, 398, 407], 12.25),
    Yagi(3.2, 482, 0.200, [428, 420, 407, 398, 394, 390] + [386] * 9, 13.4),
    Yagi(4.2, 475, 0.308, [424, 424, 420, 407, 403, 398, 394] + [390] * 6, 14.2),
)
BEAMS = {0.4: (57, 72, 8), 0.8: (48, 56, 15)}
WAVE = C0 / 400e6
PREFIX = ROOT / "benchmarks/nbs"


@dataclass(frozen=True)
class Setup:
    n: int = 21
    length: float = 0.5
    gap: float = 0.025
    ground: int = -1
    elevation: float = 0.0
    ek: bool = False
    loss: bool = False


def model(array, setup=Setup()):
    wires = []
    s = setup
    h = 3.0

    def add(p, q, n):
        def scale(a):
            return tuple(x * WAVE for x in a)

        wires.append(Wire(len(wires) + 1, n, scale(p), scale(q), WAVE * 0.00425))

    a = 0.5 * s.length
    v = h - s.gap / 2
    u = h + s.gap / 2
    add((0, -a, v), (0, a, v), s.n)
    if s.gap:
        add((0, a, v), (0, a, u), 1)
        add((0, a, u), (0, -a, u), s.n)
        add((0, -a, u), (0, -a, v), 1)

    if array is not None:
        for i, length in enumerate([array.reflector, *array.directors]):
            x = -0.2 if not i else array.step * i
            add((x, -length / 2000, h), (x, length / 2000, h), s.n)
    loads = ((5, 0, 0, 0, 3.72e7, 0, 0),) if s.loss else ()
    return Model(tuple(wires), ((1, (s.n + 1) // 2, 1.0),), 400.0, s.ground, loads, s.ek)


def variants():
    base = Setup()
    yield "nominal", base
    for count in (11, 15, 31, 41):
        yield "mesh_" + str(count), replace(base, n=count)
    for gap in (0.0, 0.015, 0.04):
        yield "gap_" + str(gap), replace(base, gap=gap)
    yield "shorter_feed", replace(base, length=0.47)
    yield "extended", replace(base, ek=True)
    yield "conductor", replace(base, loss=True)
    for ground in (1, 2):
        for elevation in (1, 5, 8):
            yield f"g{ground}_{elevation}", replace(base, ground=ground, elevation=elevation)


def reference(job, elevation):
    import PyNEC

    c = prepare(PyNEC, job)
    c.rp_card(0, 1, 1, 0, 0, 0, 0, 90.0 - elevation, 0.0, 0, 0, 0, 0)
    return float(c.get_radiation_pattern(0).get_gain()[0, 0]), c.get_input_parameters(
        0
    ).get_impedance()[0]


def pattern(job):
    p = Plan(job)
    g = p.geometry()
    z, b, x, abc = p.solve(g, order="legacy", tile=48)
    port = (abc[0] + abc[2])[p.feeds[0]]
    power = 0.5 * port.real
    angles = np.arange(-90, 90.01, 0.25)
    az = np.r_[angles, angles * 0, 180.0]
    el = np.r_[angles * 0, angles, 0.0]
    et, ep = p.field(g, abc, np.deg2rad(90 - el), np.deg2rad(az))
    db = 10 * np.log10(np.maximum(2 * pi * (abs(et) ** 2 + abs(ep) ** 2) / (ETA * power), 1e-100))
    e, h = np.split(db[:-1], 2)
    k = len(angles) // 2
    front = e[k]

    def width(cut):
        def half(values):
            level = front - 3
            indices = np.flatnonzero(values < level)
            if not indices.size:
                return np.nan
            j = indices[0]
            return 0.25 * (j - 1 + (values[j - 1] - level) / (values[j - 1] - values[j]))

        return half(cut[k:]) + half(cut[k::-1])

    return front, 1 / port, width(e), width(h), front - db[-1]


def rows():
    for scenario, setup in variants():
        ref = model(None, setup)
        ref_db, _ = reference(ref, setup.elevation)
        if scenario == "nominal":
            tensor_ref = pattern(ref)[0]
        for a in ARRAYS:
            job = model(a, setup)
            gain, zin = reference(job, setup.elevation)
            relative = gain - ref_db
            extra = dict(
                tensor_dBd="",
                gain_delta_db="",
                port_rel="",
                E_deg="",
                H_deg="",
                front_back_db="",
                NBS_E_deg="",
                NBS_H_deg="",
                NBS_front_back_db="",
            )
            if scenario == "nominal":
                db, z, e, h, fb = pattern(job)
                eg, hg, bg = BEAMS.get(a.length, ("", "", ""))
                extra.update(
                    tensor_dBd=db - tensor_ref,
                    gain_delta_db=db - tensor_ref - relative,
                    port_rel=abs(z / zin - 1),
                    E_deg=e,
                    H_deg=h,
                    front_back_db=fb,
                    NBS_E_deg=eg,
                    NBS_H_deg=hg,
                    NBS_front_back_db=bg,
                )
            yield dict(
                scenario=scenario,
                boom=a.length,
                elements=2 + len(a.directors),
                segments=job.n,
                ground=setup.ground,
                elevation=setup.elevation,
                reference_dBi=ref_db,
                antenna_dBi=gain,
                relative_dBd=relative,
                NBS_dBd=a.gain,
                difference_db=relative - a.gain,
                R=zin.real,
                X=zin.imag,
                **extra,
            )


def decks():
    yield "reference", model(None)
    for a in ARRAYS:
        yield f"yagi_{2 + len(a.directors):02d}", model(a)


def generate():
    for name, job in decks():
        for style in ("free", "fixed"):
            folder = PREFIX / style
            folder.mkdir(parents=True, exist_ok=True)
            (folder / (name + ".nec")).write_text(job.deck("NBS_688_" + name, style))


if __name__ == "__main__":
    generate()
    with open(PREFIX / "nbs.csv", "w") as f:
        for i, row in enumerate(rows()):
            if not i:
                w = csv.DictWriter(f, row.keys())
                w.writeheader()
            w.writerow(row)
            if row["scenario"] == "nominal":
                print(row, flush=True)
