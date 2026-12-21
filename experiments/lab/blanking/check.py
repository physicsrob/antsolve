"""Replay the dimensionless-frequency probes without NumPy or a solver."""

import cmath
import csv
from dataclasses import replace
from math import degrees, isfinite, log, sqrt, tau
from pathlib import Path
import sys

from experiments.lab.fixture.check import read, zero, MHZ_PER_UNIT
from .metrics import ANCHORS, GRID, XS, at, crossing

HERE = Path(__file__).resolve().parent
PLOT = read(HERE.parent / "fixture" / "trace.csv")
TARGET, LOW, HIGH = zero(PLOT)
PEAK = max((p for p in PLOT if p.part == "G"), key=lambda p: p.y)
PROBES = ("metal", "quarter", "middle", "jacket", "twice")


def rows(folder, name):
    with (folder / f"{name}.csv").open(newline="") as file:
        return list(csv.DictReader(file))


def require(test, message):
    if not test:
        raise ValueError(message)


def add(records, key, row, label=""):
    x = float(row["x"])
    value = complex(float(row[f"G{label}_mS"]), float(row[f"B{label}_mS"]))
    c = records.setdefault(key, {})
    require(x not in c and cmath.isfinite(value), f"bad or duplicate sample for {key}")
    c[x] = value


def envelope(curve, sample):
    """Range of the real or imaginary piecewise cubic on one reading interval."""

    def value(x):
        y = at(curve, x)
        return y.real if sample.part == "G" else y.imag

    lo, hi = sample.x - sample.dx, sample.x + sample.dx
    split = sorted([lo, *(x for x in curve if lo < x < hi), hi])
    values = [value(x) for x in split]
    for a, b in zip(split, split[1:]):
        # Interpolate the cubic in t, where the local interval is [0,3].
        h = (b - a) / 3
        y0, y1, y2, y3 = [value(a + t * h) for t in range(4)]
        d1 = y1 - y0
        d2 = y2 - 2 * y1 + y0
        d3 = y3 - 3 * y2 + 3 * y1 - y0
        # Its derivative is A*t² + B*t + C.
        qa, qb, qc = d3 / 2, d2 - d3, d1 - d2 / 2 + d3 / 3
        disc = qb * qb - 4 * qa * qc
        if disc < 0:
            continue
        if qa:
            roots = [(-qb + s * sqrt(disc)) / (2 * qa) for s in (1, -1)]
        elif qb:
            roots = [-qc / qb]
        else:
            roots = []
        values.extend(value(a + t * h) for t in roots if 0 < t < 3)
    return min(values), max(values)


def compare(name, curve, *, show=True):
    require(sorted(curve) == GRID, name)
    x = crossing(curve)
    require(x is not None, f"no local crossing for {name}")
    gaps = []
    for sample in PLOT:
        a, b = envelope(curve, sample)
        gaps.append(max(0, sample.y - sample.dy - b, a - sample.y - sample.dy))
    hit = sum(gap == 0 for gap in gaps)
    if show:
        print(
            f"{name:20s} {x * MHZ_PER_UNIT:7.2f} {at(curve, x).real:7.3f} "
            f"{hit:2d}/11 {max(gaps):7.3f}"
        )
    require(hit < 11, f"{name} meets all readings. Reassess mechanism")
    return x


def source(folder):
    samples = {}
    for row in rows(folder, "source"):
        key = row["model"], float(row["span_mm"]), row["probe"]
        p = int(row["degree"])
        for part in ["", "0", "edge"] if key[0] == "solid" else [""]:
            add(samples, (*key, part, p), row, part)
    print("curve                    MHz G@zero    hit max miss (mS)")
    rods = []
    sources = []
    step = 0
    for g in (2, 10.16):
        label = f"{g:g} mm "
        opening = samples["open", g, "jump", "", 3]
        sources.append(opening)
        compare(label + "open", opening)
        for probe in PROBES:
            for part in ("", "0", "edge"):
                low = samples["solid", g, probe, part, 2]
                high = samples["solid", g, probe, part, 3]
                step = max(step, *(abs(high[x] - low[x]) for x in ANCHORS))
                rods.append(
                    compare(
                        label + probe + part,
                        high,
                        show=part == "" and probe in ("metal", "jacket", "twice"),
                    )
                )
                sources.append(high)
    shell = []
    for mode in ("linear1", "linear2", "linear4", "outer1", "outer2", "outer4", "inner2", "inner4"):
        low = samples[mode, 2, "metal", "", 2]
        high = samples[mode, 2, "metal", "", 3]
        sources.append(low)
        step = max(step, *(abs(high[x] - low[x]) for x in ANCHORS))
        x = compare(mode, low)
        if LOW <= x <= HIGH:
            shell.append(mode)
            low_g, high_g = envelope(low, PEAK)
            print(mode, "near-peak G interval", low_g, high_g, "mS")
            require(low_g > PEAK.y + PEAK.dy, "revisit dielectric assignment")
    print("Shell variants in crossing interval", shell)
    print("All solid H readings (MHz)", min(rods) * MHZ_PER_UNIT, max(rods) * MHZ_PER_UNIT)
    print("Maximum degree step (mS)", step)
    require(max(rods) < LOW and step < 0.05, "recheck magnetic pickup or mesh resolution")
    require(shell == ["outer2"], "recheck shell positions")
    direct = samples["open", 2, "jump", "", 3]
    require(abs(crossing(direct) - 0.42257809) < 1e-6, "check open reference")
    laplace = {d: samples[f"laplace{d}", 2, "jump", "", 3] for d in (5, 10, 20)}
    return direct, laplace, sources


def windows(folder, direct, laplace, sources):
    data = {}
    for row in rows(folder, "window"):
        key = row["band"], float(row["stop"]), int(row["decay"])
        add(data, key, row)
    for band, period in (("pilot", 128), ("fine", 96)):
        spectrum = rows(folder, band)
        require(len(spectrum) == 1 + int(1.375 * period), band)
        require(
            all(
                float(r["x"]) == i / period
                and isfinite(float(r["G_mS"]))
                and isfinite(float(r["B_mS"]))
                for i, r in enumerate(spectrum)
            ),
            band,
        )
    require(len(data) == 18, "window count")
    for s in (5, 10, 15, 20, 30, 40):
        compare(f"stop {s}", data["fine", s, 0])
    for d in laplace:
        compare(f"decay {d}", data["fine", 40, d])
    refine = max(abs(c[x] - data["pilot", s, d][x]) for (_, s, d), c in data.items() for x in GRID)
    end = max(abs(v - data["fine", 40, 0][x]) for x, v in direct.items())
    check = max(abs(v - data["fine", 40, d][x]) for d, c in laplace.items() for x, v in c.items())
    interp = max(
        abs(at({x: c[x] for x in XS}, a) - c[a])
        for c in [*sources, *data.values()]
        for a in ANCHORS
    )
    print("Maximum steps in mS for mesh/period, long vs direct, damped vs complex, interpolation")
    print(refine, end, check, interp)
    require(refine < 0.03 and end < 0.03 and check < 0.003 and interp < 0.02, "recheck resolution")
    stops = rows(folder, "stops")
    for name in ("pilot", "fine"):
        seq = [r for r in stops if r["band"] == name]
        require([float(r["stop"]) for r in seq] == [n / 8 for n in range(40, 321)], "stop grid")
        require(max(abs(float(r["interpolation_step"])) for r in seq) < 1e-6, "Fourier zero")
        selected = [r for r in seq if LOW <= float(r["x"]) <= HIGH]
        high = max(float(r["G_upper_mS"]) for r in selected)
        print(name, len(selected), "eligible of", len(seq), "maximum G bound", high, "mS")
        require(high < PEAK.y - PEAK.dy, "revisit a finite record")
    return data


def shape(line):
    # Any multiplicative horizontal rescaling aligning the two zeros
    # sends the near-peak reading into this interval on the ideal curve.
    x = crossing(line)
    a = x * (PEAK.x - PEAK.dx) / HIGH
    b = x * (PEAK.x + PEAK.dx) / LOW
    interval = replace(PEAK, x=(a + b) / 2, dx=(b - a) / 2)
    low, high = envelope(line, interval)
    print("Scaled peak reading maps to", a, b, "with G range", low, high, "mS")
    require(low > PEAK.y + PEAK.dy, "revisit a pure frequency rescaling")
    target = next(p for p in PLOT if p.part == "G" and p.x == 0.46097)
    _, high = envelope(line, target)
    print(
        "Ideal maximum G for upper-shoulder reading", high, "required", target.y - target.dy, "mS"
    )
    require(high < target.y - target.dy, "revisit pure shunt susceptance")


def timing(line):
    y = at(line, TARGET)
    f = TARGET * MHZ_PER_UNIT * 1e6
    angle = -cmath.phase(y)
    print(
        "Apparent phase and timing required",
        degrees(angle),
        "degrees",
        1e12 * angle / (tau * f),
        "ps",
    )
    print("Positive susceptance equivalent", -1e9 * y.imag / (tau * f), "pF")
    print(
        "Step ceilings (ps) at 40 per wavelength and one cell through jacket",
        1e12 / (120 * f),
        1e12 * 0.001535 / (3 * 299792458),
    )
    # Apply equations (14)-(15) to a positive-speed characteristic, then
    # the second-order RK polynomial. No scatterer enters this calculation.
    for n in (20, 40, 80):
        theta = tau / n
        wave = cmath.exp(-1j * theta)
        for p, d in [(1, 1 - wave), (2, (3 - 4 * wave + wave**2) / 2)]:
            z = -d / 3
            amplification = 1 + z + z * z / 2
            phase = -3 * cmath.phase(amplification) / theta - 1
            loss = -3 * n * log(abs(amplification))
            print(n, p, "fractional phase speed bias", phase, "Np per wavelength", loss)


def main(folder):
    direct, laplace, sources = source(folder)
    windows(folder, direct, laplace, sources)
    shape(direct)
    timing(direct)


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else HERE)
