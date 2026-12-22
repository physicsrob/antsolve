"""Compare calibrated magnetic pickup with the ring-integrated current, offline."""

from __future__ import annotations

import csv
from math import isfinite

from . import rods
from .pickup import ORIENTATIONS, RUNS, SAVED
from .rod_check import modes, records

SIGNALS = ("feed", "first", "second", "probe1", "probe2")


def read_trials(stream):
    rows = {}
    for row in csv.DictReader(stream):
        key = row["case"], row["run"], row["orientation"], float(row["beta_z_rad"])
        if key in rows:
            raise ValueError(f"duplicate pickup signal {key}")
        signals = {}
        for field in SIGNALS:
            re, im = row[field + "_real_mA_V"], row[field + "_imag_mA_V"]
            if key[-1] == 0 and field in ("first", "second"):
                if re or im:
                    raise ValueError("no sampled rod currents at the feed")
                continue
            signals[field] = x = complex(float(re), float(im))
            if not isfinite(abs(x)):
                raise ValueError("nonfinite pickup signal")
        rows[key] = signals
    expected = {
        (c, r, a, b)
        for c in rods.HEIGHT
        for r in RUNS
        for a in ORIENTATIONS
        for b in [0.0] + [x for x, _ in rods.cuts(c)]
    }
    if set(rows) != expected:
        raise ValueError("incomplete or unexpected pickup grid")
    for (case, run, orientation, beta), data in rows.items():
        for name in ("feed", "first", "second"):
            if data.get(name) != rows[case, run, "side", beta].get(name):
                raise ValueError("currents changed with probe orientation")
        if data["feed"] != rows[case, run, orientation, 0.0]["feed"]:
            raise ValueError("feed changed with height")
        if run == "rule":
            for name in ("feed", "first", "second"):
                if data.get(name) != rows[case, "refined", orientation, beta].get(name):
                    raise ValueError("changing pickup integration changed the solve")
    return rows


def response(rows, case, run, beta, orientation=None, *, calibrate=True):
    """Return common and differential phasors in mA/V.

    With no orientation supplied, return the true ring integrals of the
    two solved currents. Otherwise, treat the samples as instrument signals.
    """
    if orientation is None:
        r = rows[case, run, "side", beta]
        return modes(r["first"], r["second"])
    r = rows[case, run, orientation, beta]
    base = rows[case, run, orientation, 0.0]
    factor = base["feed"] / base["probe1"] if calibrate else 1
    return modes(factor * r["probe1"], factor * r["probe2"])


def comparison(rows):
    for case in rods.HEIGHT:
        for beta, z in rods.cuts(case):
            for run in RUNS:
                baseline = response(rows, case, run, beta)
                for angle in ORIENTATIONS:
                    calibrated = response(rows, case, run, beta, angle)
                    isolated = response(rows, case, run, beta, angle, calibrate=False)
                    result = dict(case=case, beta_z_rad=beta, z_mm=z * 1000, run=run, facing=angle)
                    for index, mode in enumerate(("common", "differential")):
                        for name, signals in (
                            ("ring", baseline),
                            ("loop", calibrated),
                            ("isolated", isolated),
                        ):
                            result[f"{mode}_{name}_mA_V"] = abs(signals[index])
                    yield result


def deltas(rows, before, after):
    for case in rods.HEIGHT:
        for beta, _ in rods.cuts(case):
            for angle in ORIENTATIONS:
                old = response(rows, case, before, beta, angle)
                new = response(rows, case, after, beta, angle)
                yield max(abs(a - b) for a, b in zip(old, new, strict=True))


def check_nominal(rows):
    """The nominal pickup exercise must retain the solution in the experiment."""
    values, ports = records(SAVED.with_name("rods.csv"))
    for case in rods.HEIGHT:
        z = complex(*ports["default", "nominal", case][:2])
        if abs(rows[case, "nominal", "side", 0.0]["feed"] * z - 1000) > 1e-7:
            raise ValueError("different drive in the two experiments")
        for beta, _ in rods.cuts(case):
            direct = response(rows, case, "nominal", beta)
            recorded = values["default", "nominal", case, beta]
            if any(abs(a - b) > 1e-7 for a, b in zip(direct, recorded, strict=True)):
                raise ValueError("different currents in the two experiments")


def main():
    with SAVED.open() as f:
        rows = read_trials(f)
    check_nominal(rows)
    names = ("ring", *ORIENTATIONS)
    print("Common current magnitudes per wire, mA/V")
    print("Case    βz  ", *names)
    for case in rods.HEIGHT:
        for beta, _ in rods.cuts(case):
            vals = [response(rows, case, "refined", beta, a)[0] for a in (None, *ORIENTATIONS)]
            print(case, beta, *(f"{abs(z):.4f}" for z in vals))
    for other in ("nominal", "rule", "angular", "axial"):
        print(
            f"Max calibrated phasor change refined vs {other}: {max(deltas(rows, 'refined', other)):.6g} mA/V"
        )


if __name__ == "__main__":
    main()
