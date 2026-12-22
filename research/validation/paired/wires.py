"""NEC2DX on the wire geometry and frequencies of the published comparisons."""

import argparse
from itertools import pairwise
import math
from pathlib import Path
import re

from experiments.check_reports import input_rows

from .native import HERE, ROOT, emit, rows, run, verify, wire


def leg(tag, count, a, b, radius, step=None):
    """From junction to end, distribute lengths as step*r, step*r², …"""
    if step is None:
        return [wire(tag, count, a, b, radius)]
    length = math.dist(a, b)
    low, high = 0.0, 2.0
    for _ in range(60):
        ratio = (low + high) / 2
        lengths = [step * ratio**k for k in range(1, count + 1)]
        if sum(lengths) < length:
            low = ratio
        else:
            high = ratio
    if not (0.6 < ratio < 1.6 and math.isclose(sum(lengths), length)):
        raise ValueError("expected gradual grading")
    points = [a]
    for k in range(1, count):
        frac = sum(lengths[:k]) / length
        points.append(tuple(x + frac * (y - x) for x, y in zip(a, b, strict=True)))
    points.append(b)
    if tag == 1:  # Reverse the left dipole arm to point toward the source.
        points.reverse()
    return [wire(tag, 1, u, v, radius) for u, v in pairwise(points)]


def pattern(report, angles):
    """Ordinary RP 0 total power gain, rounded to hundredths of a dB."""
    blocks = report.split("RADIATION PATTERNS")[1:]
    readings = {}
    for block in blocks:
        if "POWER GAINS" not in block:
            raise ValueError("expected power gain")
        for line in block.split("\n ***** DATA CARD NO.")[0].splitlines():
            if not re.match(r"^\s*\d+\.\d+\s+-?\d+\.", line):
                continue
            key = float(line[1:8]), float(line[8:17])
            db = float(line[36:44])
            if not math.isfinite(db) or readings.setdefault(key, db) != db:
                raise ValueError(f"inconsistent gain at {key}")
    if set(readings) != set(angles):
        raise ValueError("unexpected far field angles")
    return readings


def impedance(report, sources):
    """One volt across the whole span. Use the same weights on current."""
    current = 0j
    for row, expected in zip(input_rows(report), sources, strict=True):
        if row[:3] != expected:
            raise ValueError(f"unexpected source {row}")
        current += row[2].conjugate() * row[3]
    if current.real <= 0:
        raise ValueError("passive feed")
    return 1 / current


def program(cards):
    return "\n".join(["CE", *cards, "EN"]) + "\n"


def dipole(mhz):
    # Hertel Fig. 7.28, mirrored about x = 0. The 8 mm drive has two cuts.
    a = [(0.004, 0, 0), (0.004, 0, 0.0032), (0.0754, 0, 0.0032)]
    pts = [(-x, y, z) for x, y, z in reversed(a)] + a
    wires = [
        wire(i, count, start, end, 0.0005)
        for i, ((start, end), count) in enumerate(
            zip(pairwise(pts), (18, 1, 2, 1, 18), strict=True), 1
        )
    ]
    return program(
        [
            *wires,
            "GE 0",
            f"FR 0 1 0 0 {mhz}",
            "EX 0 3 1 0 .5",
            "EX 0 3 2 0 .5",
            "PT -1",
            "RP 0 1 1 0 90 90",
        ]
    )


def hertel(build, smoke, *, runner=run):
    for mhz in [950] if smoke else range(500, 3751, 50):
        r = runner(build, [dipole(mhz)])
        z = impedance(r, [(3, 20, 0.5), (3, 21, 0.5)])
        db = pattern(r, [(90, 90)])[90, 90]
        yield dict(MHz=mhz, R_ohm=z.real, X_ohm=z.imag, G_y_dBi=db)


def soil(row, height, gap, half, radius, segments, *, mesh="original"):
    """Calibration dipole above the homogeneous liquid. Use the reported properties."""
    if mesh == "equal":
        gap = 2 * half / (2 * segments + 1)
    x = [-half, -gap / 2, gap / 2, half]
    ends = [(s, 0, height) for s in x]
    wires = [
        wire(i, n, a, b, radius)
        for i, (n, (a, b)) in enumerate(
            zip((segments, 1, segments), pairwise(ends), strict=True), 1
        )
    ]
    if mesh == "graded":
        a, b, c, d = ends
        wires = [
            *leg(1, segments, b, a, radius, gap),
            wires[1],
            *leg(3, segments, c, d, radius, gap),
        ]
    eps, sigma, mhz = row["permittivity"], row["conductivity_S_m"], row["MHz"]
    return program(
        [
            *wires,
            "GE 1",
            f"FR 0 1 0 0 {mhz}",
            f"GN 2 0 0 0 {eps} {sigma}",
            "EX 0 2 1 0 1",
            "XQ",
        ]
    )


def liquid(build, smoke):
    for row in rows(HERE.parent / "liquid/measurements.csv"):
        deck = soil(
            row,
            float(row["axis_to_liquid_mm"]) / 1000,
            0.002,
            float(row["length_mm"]) / 2000,
            0.0018,
            12,
        )
        z = impedance(run(build, [deck]), [(2, 13, 1)])
        yield dict(MHz=row["MHz"], liquid=row["liquid"], R_ohm=z.real, X_ohm=z.imag)
        if smoke:
            break


def vertical(height, mesh="original"):
    foot = 0.3048
    z = height * foot / 12
    r = foot / 24
    gap = 33.5 * foot / 17 if mesh == "equal" else 0.1
    step = gap if mesh == "graded" else None
    base, pin = (0, 0, z), (0, 0, z + gap)
    tubes = [
        wire(1, 1, base, pin, r),
        *leg(2, 16, pin, (0, 0, z + 33.5 * foot), r, step),
    ]
    for i, (x, y) in enumerate(((1, 0), (0, 1), (-1, 0), (0, -1)), 3):
        tubes.extend(
            leg(i, 16, base, (33 * foot * x, 33 * foot * y, z), 0.000512, step)
        )
    return program(
        [*tubes, "GE 1", "FR 0 1 0 0 7.2", "GN 2 0 0 0 30 .015", "EX 0 1 1 0 1", "XQ"]
    )


def radials(build, smoke):
    for height in (6, 12, 48):
        z = impedance(run(build, [vertical(height)]), [(1, 1, 1)])
        yield dict(height_in=height, R_ohm=z.real, X_ohm=z.imag)
        if smoke:
            break


def yagi(build, smoke, *, runner=run):
    folder = ROOT / "benchmarks/nbs/free"
    ref = (folder / "reference.nec").read_text().splitlines()
    ref[-2] = "RP 0 1 1 0 90 0"
    base = pattern(runner(build, ["\n".join(ref) + "\n"]), [(90, 0)])[90, 0]
    for n in (3, 5, 6, 12, 17, 15):
        cards = (folder / f"yagi_{n:02}.nec").read_text().splitlines()
        # Both cuts include the back direction.
        cards[-2:-1] = ["RP 0 1 271 0 90 0 0 1", "RP 0 181 1 0 0 180 1 0"]
        report = runner(build, ["\n".join(cards) + "\n"])
        e = [(90, p) for p in range(271)]
        h = [(t, 180) for t in range(181)]
        data = pattern(report, e + h)
        f = data[90, 0]
        yield dict(
            elements=n,
            reference_dBi=base,
            forward_dBi=f,
            relative_dB=f"{f - base:.2f}",
            front_back_dB=f"{f - data[90, 180]:.2f}",
            E_dB=f"{f - max(data[k] for k in e[90:]):.2f}",
            H_dB=f"{f - max(data[k] for k in h):.2f}",
        )
        if smoke:
            break


CASES = {f.__name__: f for f in (yagi, hertel, radials, liquid)}

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("build", type=Path)
    p.add_argument("case", choices=CASES)
    p.add_argument("--smoke", action="store_true")
    args = p.parse_args()
    verify(args.build)
    emit(CASES[args.case](args.build, args.smoke))
