"""Cross-polarization controls using both incident polarizations and complex fields."""

from math import log10, pi, sqrt
from pathlib import Path
from statistics import mean
import unittest

from ..expanded.polyethylene import ANGLES
from ..paired.native import rows
from .phases import FLOOR, amplitude, even_ratios, measurements

HERE = Path(__file__).resolve().parent
SCALE = sqrt(4 * pi)
CHANNELS = ("tt", "tp", "pt", "pp")
LEAK = 0.1


def responses(n):
    return {
        int(r["angle"]): tuple(
            complex(float(r[c + "_re"]), float(r[c + "_im"])) for c in CHANNELS
        )
        for r in rows(HERE / "cube.csv")
        if int(r["divisions"]) == n
    }


def rcs(field):
    return 20 * log10(max(amplitude(FLOOR), SCALE * abs(field)))


def rotate(matrix, source, receiver):
    """Mix real polarizations coherently. Inputs are tangents of the two rolls."""
    tt, tp, pt, pp = matrix
    norm = sqrt((1 + source**2) * (1 + receiver**2))
    co, cross = tt + source * pt, tp + source * pp
    return (co - receiver * cross) / norm, (cross + receiver * co) / norm


def change_bound(first, second):
    """For Q(z)=(p z + q)/(1+h p z), |p|,|q|,|h| bounded by LEAK."""
    denom = 1
    for z in (first, second):
        margin = 1 - LEAK**2 * abs(z)
        if margin <= 0:
            return float("inf")
        denom *= margin
    return LEAK * (1 + LEAK**2) * abs(first - second) / denom


class Cube(unittest.TestCase):
    def test_geometry(self):
        original = rows(HERE.parent / "expanded" / "polyethylene.csv")
        self.assertEqual(len(rows(HERE / "cube.csv")), 58)
        for n in (4, 6):
            data = responses(n)
            self.assertEqual(set(data), set(range(-140, 141, 10)))
            for a, row in data.items():
                for c, v, w in zip(CHANNELS, row, data[-a], strict=True):
                    self.assertLess(abs(v - w if c[0] == c[1] else v + w), 1e-9)
                co, cross = rotate(row, 0, LEAK)
                self.assertAlmostEqual(
                    abs(co) ** 2 + abs(cross) ** 2, abs(row[0]) ** 2 + abs(row[1]) ** 2
                )
            nominal = [
                r
                for r in original
                if int(r["divisions"]) == n
                and float(r["epsilon"]) == 2.3
                and int(r["figure"]) in (7, 8)
            ]
            self.assertEqual(len(nominal), 54)
            for r in nominal:
                v = complex(float(r["amplitude_re"]), float(r["amplitude_im"]))
                self.assertLess(
                    abs(v - data[int(r["angle"])][int(r["figure"]) - 7]), 1e-9
                )

    def test_roll_and_registration(self):
        m = measurements()
        controls = {}
        for n in (4, 6):
            data = responses(n)
            for offset, p, q in (
                (0, 0, 0),
                (-10, 0, 0),
                (10, 0, 0),
                (0, -LEAK, 0),
                (0, LEAK, 0),
                (0, 0, -LEAK),
                (0, 0, LEAK),
            ):
                fields = {a: rotate(data[a + offset], p, q) for a in ANGLES}
                mae = [
                    mean(abs(rcs(fields[a][i]) - m[7 + i, a]) for a in ANGLES)
                    for i in (0, 1)
                ]
                near = [rcs(fields[a][1]) for a in (-10, 0, 10)]
                controls[n, offset, p, q] = mae
                if n == 6:
                    coarse = controls[4, offset, p, q]
                    self.assertLess(
                        max(abs(x - y) for x, y in zip(coarse, mae, strict=True)), 0.03
                    )
                print(
                    n,
                    offset,
                    p,
                    q,
                    "co and cross MAE then cross RCS around zero",
                    *(round(x, 3) for x in mae + near),
                )
                if not p and not q:
                    self.assertEqual(near[1 - offset // 10], FLOOR)
            nominal = controls[n, 0, 0, 0]
            shifted = controls[n, 10, 0, 0]
            self.assertGreater(shifted[0] - nominal[0], 1)
            self.assertGreater(nominal[1] - shifted[1], 1)

    def test_combined_leakage(self):
        q = even_ratios(ANGLES)
        self.assertEqual(len(q), 13)
        for n in (4, 6):
            data = responses(n)
            z = {a: data[a][3] / data[a][0] for a in q}

            # Check the parity reduction against a complex incident mixture
            # and a real receive roll, both at the chosen magnitude.
            def mixed(a):
                tt, tp, pt, pp = data[a]
                co, cross = tt + 1j * LEAK * pt, tp + 1j * LEAK * pp
                return co - LEAK * cross, cross + LEAK * co

            exceeded = []
            for a in q:
                co, cross = (x + y for x, y in zip(mixed(a), mixed(-a), strict=True))
                expected = (1j * LEAK * z[a] + LEAK) / (1 - 1j * LEAK**2 * z[a])
                self.assertLess(abs(cross / co - expected), 1e-8)
                observed = abs(q[a] - q[0])
                bound = change_bound(z[a], z[0])
                if observed > bound:
                    exceeded.append(a)
                print(
                    n,
                    a,
                    "source only |p|, change, upper bound",
                    round(abs(q[a] / z[a]), 4),
                    round(observed, 4),
                    round(bound, 4),
                )
            self.assertEqual(len(exceeded), 11)
            self.assertGreater(abs(q[30] - q[0]), 0.19)
            self.assertLess(change_bound(z[30], z[0]), 0.012)
            print("Measured changes above the bound", exceeded)
