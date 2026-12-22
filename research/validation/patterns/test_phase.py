"""Independent checks of the drawn complex Eyraud fields, including the null."""

from cmath import rect
from math import log10
from pathlib import Path
import unittest

from ..expanded.polyethylene import ANGLES as COARSE
from ..paired.native import rows
from .phases import ANGLES, FLOOR, amplitude, measurements

HERE = Path(__file__).resolve().parent
EXPANDED = HERE.parent / "expanded"
LIMIT = amplitude(FLOOR)


def published():
    """Reconstruct phasors with a common scale. Leave clipped samples unknown."""
    data = {}
    for level in rows(HERE / "phases.csv"):
        for trace in ("measured", "CDM"):
            db, arg = level[trace + "_dBsm"], level[trace + "_rad"]
            if db.startswith("<") != (arg == ""):
                raise ValueError("off-scale sample needs a bound")
            key = trace, int(level["figure"]), int(level["angle"])
            data[key] = rect(amplitude(float(db)), float(arg)) if arg else None
    return data


def power(v, side):
    """At a clipped point, use the lower (−1) or upper (+1) power limit."""
    return abs(v) ** 2 if v is not None else LIMIT**2 * (side > 0)


def mismatch(v, w, side):
    if v is None and w is None:
        return 4 * LIMIT**2 * (side > 0)
    if v is None or w is None:
        return max(0, abs(v if w is None else w) + side * LIMIT) ** 2
    return abs(v - w) ** 2


def bounds(data, fig, angles, center=0):
    """Eq. 2 and its symmetry floor. Leave any unpaired edge samples free."""
    m = {a: data["measured", fig, a] for a in angles}
    d = {a: data["CDM", fig, a] for a in angles}
    for side in (-1, 1):

        def norm(column):
            return sum(power(v, -side) for v in column.values())

        score = sum(mismatch(m[a], d[a], side) for a in angles) / norm(d)
        opposite = power(m[center], side) if fig == 8 else 0
        for a in angles:
            b = 2 * center - a
            if b < a and b in m:
                mirror = -m[b] if fig == 8 and m[b] is not None else m[b]
                opposite += mismatch(m[a], mirror, side) / 2
        yield score, opposite / norm(m)


class Phase(unittest.TestCase):
    def test_reading(self):
        data = published()
        self.assertEqual(len(data), 2 * 3 * 261)
        self.assertEqual(
            {key for key, value in data.items() if value is None},
            {
                ("CDM", 8, 0),
                ("CDM", 8, 1),
                ("CDM", 8, 2),
                ("measured", 8, -11),
                ("measured", 8, -10),
            },
        )
        for level in rows(EXPANDED / "eyraud.csv"):
            for trace in ("measured", "CDM"):
                value = data[trace, int(level["figure"]), int(level["angle"])]
                db = level[trace + "_dBsm"]
                if value is None:
                    self.assertEqual(db, "<-50")
                else:
                    self.assertLess(abs(20 * log10(abs(value)) - float(db)), 0.0051)

    def test_complex_floor(self):
        data = published()
        for fig in (6, 7, 8):
            coarse, full = (list(bounds(data, fig, grid)) for grid in (COARSE, ANGLES))
            print(fig, "27 and 261 samples, Eq2 and parity floor", coarse, full)
            for (lo, floor_lo), (hi, floor_hi) in (coarse, full):
                self.assertTrue(0 < floor_lo <= floor_hi < lo <= hi < 1)
            if fig == 8:
                self.assertGreater(full[0][0], 0.093)
                self.assertGreater(full[0][1], 0.0407)
                self.assertLess(full[1][1], 0.0414)
            for center in (-10, 10):
                lo, hi = bounds(data, fig, ANGLES, center=center)
                print(fig, "axis", center, "parity floor", lo[1], hi[1])
                self.assertGreater(lo[1], full[1][1])

    def test_magnitudes(self):
        m = measurements()
        self.assertEqual(len(m), 81)
        self.assertEqual(m[8, -10], FLOOR)
        for fig in (6, 7, 8):
            splits = [abs(m[fig, a] - m[fig, -a]) for a in COARSE if a > 0]
            center = m[fig, 0] - FLOOR if fig == 8 else 0
            floor = (sum(splits) + center) / len(COARSE)
            print(
                fig, "symmetric MAE floor, largest split", round(floor, 3), max(splits)
            )
            self.assertAlmostEqual(floor, {6: 0.394, 7: 0.544, 8: 2.529}[fig], places=3)
        total = {
            a: 10 * log10(sum(amplitude(m[fig, a]) ** 2 for fig in (7, 8)))
            for a in COARSE
        }
        split = {a: abs(total[a] - total[-a]) for a in COARSE if a > 0}
        print("total power mirror splits in dB", [round(x, 2) for x in split.values()])
        self.assertEqual(max(split, key=split.get), 70)
        self.assertAlmostEqual(split[70], 2.48, places=2)

    def test_constant_mixing(self):
        data = published()

        def even(fig, a):
            return (data["measured", fig, a] + data["measured", fig, -a]) / 2

        for a in COARSE:
            if a >= 0 and data["measured", 8, -a] is not None:
                q = even(8, a) / even(7, a)
                print(
                    a,
                    "cross/co of even components",
                    round(abs(q), 3),
                    round(q.real, 3),
                    round(q.imag, 3),
                )
                if a == 0:
                    self.assertLess(q.real, -0.18)
                if a == 70:
                    self.assertGreater(q.real, 0.25)
