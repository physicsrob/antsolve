"""Offline checks on the sphere controls, using the same six cuts throughout."""

from itertools import product
from math import log10
from pathlib import Path
from statistics import mean
import unittest

from ..expanded.beam import db, models, traces
from ..paired.native import rows
from .sphere import ANGLES, EPSILON, FREQUENCIES, GAPS, LOSSES, SHIFTS

HERE = Path(__file__).resolve().parent
EXPANDED = HERE.parent / "expanded"


def contrast(r):
    return (
        (int(r["rear_bin"]) - int(r["front_bin"]))
        * (12 if r["case"] == "bare" else 15)
        / 64
    )


def forward_back(fields):
    return 20 * log10(fields[0] / fields[-1])


class Sphere(unittest.TestCase):
    def test_bare_reference(self):
        raw = rows(HERE / "axial.csv")
        self.assertEqual(len(raw), 2 * 4 * 2 * 3)
        previous = {
            (r["MHz"], r["gap_mm"], r["angle"]): r["measurement_bin"]
            for r in rows(EXPANDED / "map.csv")
        }
        for f in map(str, FREQUENCIES):
            panel = {
                (r["case"], int(r["inward"]), int(r["offset"])): r
                for r in raw
                if r["MHz"] == f
            }
            bare = contrast(panel["bare", 0, 0])
            self.assertEqual(bare, 1.5 if f == "8700" else -0.375)
            for gap in map(str, GAPS):
                r = panel[gap, 0, 0]
                self.assertEqual(r["front_bin"], previous[f, gap, "0"])
                self.assertEqual(r["rear_bin"], previous[f, gap, "180"])
                loaded = contrast(r)
                clipped = r["rear_bin"] == "63"
                # A clipped rear level can only give a lower bound on the change.
                change = loaded - bare - ((12 + 15) / 64 if clipped else 0)
                print(
                    f,
                    gap,
                    "bare, loaded bin centers and change",
                    bare,
                    loaded,
                    ">=" if clipped else "=",
                    change,
                )
                if f == "8700" and gap == "20":
                    self.assertLess(abs(loaded - bare), (12 + 15) / 64)
                    self.assertEqual(
                        min(
                            contrast(panel[gap, x, y])
                            for x, y in product((0, 1), (-1, 0, 1))
                        ),
                        45 / 64,
                    )

    def test_spectral_reference(self):
        raw = rows(HERE / "sphere.csv")
        self.assertEqual(len(raw), 6 * 46)
        modern = models()
        data = rows(EXPANDED / "sphere-map.csv")
        error = []
        for f, gap in product(FREQUENCIES, GAPS):
            series = {}
            for r in raw:
                if (int(r["MHz"]), int(r["gap_mm"])) != (f, gap):
                    continue
                key = (
                    float(r["epsilon"]),
                    float(r["loss"]),
                    float(r["shift_mm"]),
                    int(r["modes"]),
                )
                self.assertEqual(int(r["order"]), {16: 20, 32: 32}[key[-1]])
                e = [float(r[f"E{a}"]) for a in ANGLES]
                self.assertTrue(
                    0 <= min(e) <= max(e) <= 1 and 0 <= int(r["peak_deg"]) <= 180
                )
                self.assertNotIn(key, series)
                series[key] = e
            fine = series.pop((6, 0, 0, 32))
            self.assertEqual(set(series), set(product(EPSILON, LOSSES, SHIFTS, [16])))
            coarse = series[6, 0, 0, 16]
            name = "fine" if gap == 10 else f"gap{gap}-8"
            full = [modern[f, a, name] for a in ANGLES]
            delta = max(abs(x - y) for x, y in zip(coarse, fine, strict=True))
            mismatch = max(abs(x - y) for x, y in zip(full, fine, strict=True))
            self.assertLess(delta, 1e-5)
            self.assertLess(mismatch, 0.01)
            truth = [
                float(r["measured_dB"])
                for r in data
                if (int(r["MHz"]), int(r["gap_mm"])) == (f, gap)
            ]
            error.extend(abs(db(x) - y) for x, y in zip(fine, truth, strict=True))
            grid = [forward_back(e) for e in series.values()]
            signs = sum(x > 0 for x in grid)
            print(
                f,
                gap,
                "field change and Modern difference",
                f"{delta:.2g}",
                f"{mismatch:.4g}",
                "F/B, range and positive count",
                *(round(x, 3) for x in (forward_back(fine), min(grid), max(grid))),
                signs,
            )
            if f == 8700 and gap == 20:
                self.assertEqual(signs, 0)
        self.assertEqual(len(error), 114)
        self.assertAlmostEqual(mean(error), 2.318, places=3)
        print("Displayed mean absolute difference", round(mean(error), 3))

    def test_distance(self):
        reference = {
            (r["MHz"], r["gap_mm"]): forward_back([float(r["E0"]), float(r["E180"])])
            for r in rows(HERE / "sphere.csv")
            if r["modes"] == "32"
        }
        for row in rows(HERE / "receivers.csv"):
            key = row["MHz"], row["gap_mm"]
            far = reference.pop(key)
            distant = float(row["dB_2km"])
            measured_range = float(row["dB_2m"])
            print(*key, "finite-range change", round(measured_range - far, 4))
            self.assertLess(abs(distant - far), 0.001)
            self.assertGreater(measured_range * far, 0)
        self.assertFalse(reference)

    def test_reflection(self):
        both = list(traces())
        for f in FREQUENCIES:
            polar = {a: y for mhz, a, y, theory in both if mhz == f}
            self.assertEqual(len(polar), 36)
            differences = {a: abs(polar[a] - polar[360 - a]) for a in ANGLES[1:-1]}
            bound = sum(differences.values()) / 36
            self.assertAlmostEqual(bound, {8700: 0.02044, 9740: 0.04728}[f], places=5)
            self.assertEqual(
                max(differences, key=differences.get), 10 if f == 8700 else 140
            )
            print(
                f,
                "symmetric power MAE floor",
                round(bound, 5),
                "largest pair",
                max(differences.items(), key=lambda p: p[1]),
            )
            # Keep individual mast orientations. Asymmetry remains within a single sweep.
            records = rows(EXPANDED / "polar.csv")
            for sweep in ("blue_a", "blue_b"):
                trace = {
                    int(r["angle"]): float(r[sweep])
                    for r in records
                    if int(r["MHz"]) == f and r[sweep]
                }
                pairs = [
                    (abs(trace[a] - trace[360 - a]), a)
                    for a in ANGLES[1:-1]
                    if a in trace and 360 - a in trace
                ]
                self.assertGreater(max(pairs)[0], 0.08)
                print(
                    f,
                    sweep,
                    "single sweep number of pairs and largest split",
                    len(pairs),
                    max(pairs),
                )
