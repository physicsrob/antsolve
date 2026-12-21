"""Replay the projection comparison without loading the surface solver."""

import csv
from math import isclose, isfinite
from pathlib import Path

HERE = Path(__file__).resolve().parent
LOCAL = {"site": ("leg", "bend", "tip"), "wide": ("arm", "drive", "tip")}
GAPS = {0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 40.0}


def check(path=HERE / "results.csv"):
    # These are regression thresholds for the sampled points.
    expected = {
        ("site", "far", "E"): (24, 4e-9),
        ("wide", "far", "E"): (4, 8e-5),
        ("site", "wall", "E"): (9, 7e-7),
        ("site", "wall", "H"): (9, 5e-8),
    }
    for case, locations in LOCAL.items():
        for station in locations:
            for field in "EH":
                expected[case, station, field] = (len(GAPS), 0.06)
    groups = {key: {} for key in expected}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            key = tuple(row[k] for k in ("case", "station", "field"))
            x, y, z = point = tuple(float(row[k]) for k in "xyz")
            gap = float(row["gap_over_b"] or 0)
            result, jacket, error, ratio, change = stats = tuple(
                float(row[k]) for k in ("magnitude", "jacket", "delta", "relative", "quadrature")
            )
            if not all(map(isfinite, (*point, *stats, gap))) or min(result, jacket) <= 0:
                raise ValueError(f"{key} invalid measurement")
            if not 0 <= change < 1e-10 or not isclose(error / result, ratio, rel_tol=1e-10):
                raise ValueError(f"{key} quadrature or relative normalization")
            if not 0 <= ratio < expected[key][1] or point in groups[key]:
                raise ValueError(f"{key} projection difference or duplicate")
            if key[1] == "far" and not isclose(x**2 + y**2 + z**2, 1.0, abs_tol=1e-13):
                raise ValueError("expected a far-field unit vector")
            if key[1] == "wall" and y != 0.226:
                raise ValueError("expected a probe on the near face")
            groups[key][point] = gap, ratio
    for key, samples in groups.items():
        gaps = {gap for gap, _ in samples.values()}
        if len(samples) != expected[key][0] or gaps != ({0} if key[1] in ("far", "wall") else GAPS):
            raise ValueError(f"{key} missing samples")
        if key[2] == "H" and samples.keys() != groups[key[:2] + ("E",)].keys():
            raise ValueError(f"{key} E and H measured at different points")
    for gap, ceiling in ((0.5, 0.06), (5, 0.00422), (20, 0.00033)):
        peak = max(r for samples in groups.values() for g, r in samples.values() if g >= gap)
        if not peak < ceiling:
            raise ValueError(f"unexpected difference at gap >= {gap}b")
        print(f"Sampled gaps ≥ {gap:g}b, maximum field difference {100 * peak:.6f}%")


if __name__ == "__main__":
    check()
