"""Compare two installed solvers with the six nominal NBS TN 688 Yagis."""

import argparse
import csv
from itertools import pairwise
import math
from pathlib import Path
import sys

import numpy as np

from antsolve import NEC2, Galerkin

HERE = Path(__file__).resolve().parent
INPUTS = HERE.parents[1] / "benchmarks" / "nbs"
EVIDENCE = HERE / "evidence" / "nbs.csv"
# Azimuth through +x (E plane), then polar angle through +x (H plane).
CUTS = "RP 0 1 721 0 90 -90 0 .25\nRP 0 721 1 0 0 0 .25 0\n"


def cases():
    # Ignore all earlier simulated quantities and all sensitivity scenarios.
    keys = (
        "boom",
        "elements",
        "segments",
        "NBS_dBd",
        "NBS_E_deg",
        "NBS_H_deg",
        "NBS_front_back_db",
    )
    with (INPUTS / "nbs.csv").open(newline="", encoding="ascii") as source:
        rows = [
            {k: row[k] for k in keys}
            for row in csv.DictReader(source)
            if row["scenario"] == "nominal"
        ]
    rows.sort(key=lambda row: float(row["boom"]))
    if [int(row["elements"]) for row in rows] != [3, 5, 6, 12, 17, 15]:
        raise ValueError("expected the six nominal NBS arrays in boom-length order")
    return rows


def beamwidth(angles, db):
    """First crossings of forward gain minus 3 dB on either side of zero."""
    (center,) = np.flatnonzero(angles == 0)
    threshold = db[center] - 3.0

    def crossing(indices):
        for i, j in pairwise(indices):
            if db[j] <= threshold:
                fraction = (db[i] - threshold) / (db[i] - db[j])
                return angles[i] + fraction * (angles[j] - angles[i])
        raise ValueError("cut does not cross the 3 dB level on both sides")

    return float(crossing(range(center, len(db))) - crossing(range(center, -1, -1)))


def _solve(method, name, segments, cuts=False):
    deck = (INPUTS / "free" / name).read_text(encoding="ascii")
    if cuts:
        # Keep the original sphere. Both extra RP cards reuse the same currents.
        deck = deck.replace("\nEN\n", "\n" + CUTS + "EN\n")
    result, *extra = method.simulate(deck).results
    model = result.execution.model
    if model.f != 400 or model.ground != -1 or model.n != segments:
        raise ValueError(f"{name} differs from the nominal 400 MHz free-space model")
    if result.solver != method.name or result.subdivisions != 1:
        raise ValueError(f"{name} changed method or mesh")
    (sphere,) = result.observations
    if sphere.grid.directive or sphere.grid.mode != 0:
        raise ValueError(f"{name} requires RP 0 power gain")

    def gain(phi):
        (index,) = np.flatnonzero((sphere.points == (90, phi)).all(axis=1))
        return float(sphere.pattern.total_db[index])

    forward = gain(0)
    if not cuts:
        return forward, ("", "", "")
    (e,), (h,) = (r.observations for r in extra)
    return forward, (
        beamwidth(e.points[:, 1], e.pattern.total_db),
        beamwidth(h.points[:, 0] - 90, h.pattern.total_db),
        forward - gain(180),
    )


def calculate(method):
    """One folded-dipole reference per method. Each antenna gets one solve."""
    reference, _ = _solve(method, "reference.nec", 44)
    for row in cases():
        n = int(row["elements"])
        forward, (e, h, fb) = _solve(method, f"yagi_{n:02}.nec", int(row["segments"]), n in (3, 5))
        relative = forward - reference
        yield dict(
            solver=method.name,
            scenario="nominal",
            **row,
            reference_dBi=reference,
            antenna_dBi=forward,
            relative_dBd=relative,
            difference_db=relative - float(row["NBS_dBd"]),
            E_deg=e,
            H_deg=h,
            front_back_db=fb,
        )


def check(rows, stored):
    """A numerical replay check, separate from the experimental discrepancies."""
    for row, previous in zip(rows, stored, strict=True):
        for key, value in row.items():
            expected = previous[key]
            if isinstance(value, float):
                same = math.isclose(value, float(expected), abs_tol=1e-4, rel_tol=0)
            else:
                same = value == expected
            if not same:
                raise ValueError(
                    f"{row['solver']} {row['elements']} elements {key} "
                    f"changed from {expected} to {value}"
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare with the recorded CSV")
    args = parser.parse_args()
    methods = (NEC2(), Galerkin())
    rows = [row for method in methods for row in calculate(method)]
    if args.check:
        with EVIDENCE.open(newline="", encoding="ascii") as source:
            check(rows, csv.DictReader(source))
        for method in methods:
            errors = [abs(r["difference_db"]) for r in rows if r["solver"] == method.name]
            print(
                f"{method.name} matched six recorded calculations. Absolute gain differences "
                f"from NBS averaged {np.mean(errors):.3f} dB with a maximum of {max(errors):.3f} dB."
            )
        return
    writer = csv.DictWriter(sys.stdout, rows[0].keys(), lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({k: f"{v:.6f}" if isinstance(v, float) else v for k, v in row.items()})


if __name__ == "__main__":
    main()
