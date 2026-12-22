"""Offline checks on the two possible TN 688 reconstructions."""

import cmath
import math
from statistics import mean
import unittest

from ..paired.native import rows
from ..yagi.sector import ORDER, measurements
from .yagi import CASES, FREE, HERE, ROOT, WAVE, deck, designs, read_length


def h_field(row, distance=None):
    """H cut of three coplanar y moments at the nominal x positions."""
    r, d = (complex(float(row[k + "_re"]), float(row[k + "_im"])) for k in "RD")

    def amplitude(angle):
        c = math.cos(math.radians(angle))
        if distance is None:
            phase = cmath.exp(0.4j * math.pi * c)
            return abs(1 + r / phase + d * phase)

        def field(x):
            # Each electric moment is transverse to its own ray. Distances in λ.
            s = math.sqrt(distance**2 + x**2 - 2 * distance * x * c)
            u = 1 / (2 * math.pi * s)
            return (
                distance
                / s
                * cmath.exp(2j * math.pi * (distance - s))
                * (1 - 1j * u - u * u)
            )

        return abs(field(0) + r * field(-0.2) + d * field(0.2))

    return amplitude


def array_factor(row, distance=None):
    amplitude = h_field(row, distance)
    front, back = amplitude(0), amplitude(180)
    target = front * 10**-0.15
    high = next(i for i in range(1, 91) if amplitude(i) < target)
    low = high - 1
    for _ in range(24):
        mid = (high + low) / 2
        if amplitude(mid) < target:
            high = mid
        else:
            low = mid
    return 20 * math.log10(front / back), low + high


class Yagi(unittest.TestCase):
    def test_h14(self):
        readings = rows(HERE / "h14.csv")
        self.assertEqual([int(r["angle"]) for r in readings], list(range(30, 181, 30)))
        measured = []
        for r in readings:
            for side, sign in (("left", -1), ("right", 1)):
                a = sign * int(r["angle"])
                self.assertAlmostEqual(
                    float(r[side + "_x"]), 659 + a * 395 / 180, delta=1
                )
                measured.append((abs(a), (int(r[side + "_y"]) - 886) * 20 / 198))
        errors = {}
        for row in rows(HERE / "controls.csv"):
            if (
                row["D_re"]
                and row["driver"] == "original"
                and not float(row["rod_shift"])
            ):
                h = h_field(row)
                key = row["source"], float(row["read_shift"])
                e = [abs(20 * math.log10(h(0) / h(a)) - obs) for a, obs in measured]
                errors[key] = (mean(e), mean(e[:-2]))
                print(
                    key,
                    "H error, all and omitting both 180° readings",
                    *(round(v, 3) for v in errors[key]),
                )
        # A 1 dB reading change could move each MAE by up to 1 dB.
        for shift in (-0.001, 0, 0.001):
            for baseline, alternate in zip(
                errors["table", 0], errors["figure", shift], strict=True
            ):
                self.assertGreater(baseline - alternate, 2)

    def test_range(self):
        distance = 320 / WAVE
        # Tangent-plane path remainder is bounded by s²/(2R) for any direction.
        for n, source, first in designs():
            cards, _ = deck(n, first)
            s = (
                max(
                    math.dist(
                        (0, 0, 3 * WAVE), tuple(map(float, card.split()[i : i + 3]))
                    )
                    for card in cards
                    if card.startswith("GW ")
                    for i in (3, 6)
                )
                / WAVE
            )
            print(n, source, "path phase bound (deg)", round(180 * s * s / distance, 4))
            if n <= 5:
                self.assertLess(180 * s * s / distance, 0.18)
        for row in rows(HERE / "controls.csv"):
            if not row["D_re"]:
                continue
            ratio, width = array_factor(row)
            near_ratio, near_width = array_factor(row, distance)
            self.assertLess(abs(near_ratio - ratio), 0.02)
            self.assertLess(abs(near_width - width), 0.1)
            if row["driver"] == "original" and not any(
                float(row[k]) for k in ("read_shift", "rod_shift")
            ):
                print(
                    row["source"],
                    "320 m F/B and H width changes",
                    round(near_ratio - ratio, 5),
                    round(near_width - width, 5),
                )

    def test_fig9_and_decks(self):
        audit = rows(HERE / "figure9.csv")
        self.assertEqual(tuple(int(r["elements"]) for r in audit), ORDER)
        self.assertEqual("".join(r["table_label"] for r in audit), "ABBCBD")
        self.assertEqual("".join(r["figure_label"] for r in audit), "ACCBCD")
        for r, fig in zip(audit, range(14, 20), strict=True):
            n = int(r["elements"])
            self.assertEqual(int(r["pattern_figure"]), fig)
            cards, _ = deck(n, float(r["first_lambda"]))
            original = (FREE / f"yagi_{n:02}.nec").read_text().splitlines()
            self.assertEqual(cards[:-2], original[:-2])
            span = float(cards[4 + n].split()[3]) - float(cards[6].split()[3])
            self.assertAlmostEqual(span / WAVE, float(r["boom"]), delta=0.005)
            for i, key in enumerate(("reflector", "first"), 6):
                length = float(r[key + "_lambda"])
                self.assertAlmostEqual(
                    2 * float(cards[i].split()[7]) / WAVE, length, places=6
                )
                graph = read_length(int(r[key + "_x"]))
                self.assertEqual(abs(length - graph) > 0.001, n == 3 and key == "first")
        self.assertEqual(
            [(n, d) for n, src, d in designs() if src == "figure"], [(3, 0.442)]
        )
        original = deck(3, 0.424)[0]
        changed = deck(3, 0.442)[0]
        self.assertEqual(changed[:7] + changed[8:], original[:7] + original[8:])
        before, after = original[7].split(), changed[7].split()
        self.assertEqual([i for i in range(10) if before[i] != after[i]], [4, 7])
        self.assertAlmostEqual(float(after[7]), -float(after[4]))
        self.assertAlmostEqual(2 * float(after[7]) / WAVE, 0.442, places=6)

    def test_six_arrays(self):
        records = rows(HERE / "yagi.csv")
        solvers = ("modern", "nec2", "opennec")
        self.assertEqual(
            [
                (r["solver"], int(r["elements"]), r["source"], float(r["D1_lambda"]))
                for r in records
            ],
            [(s, *case) for s in solvers for case in designs()],
        )
        audit = rows(HERE / "figure9.csv")
        nominal = rows(ROOT / "compatibility/validation/evidence/nbs.csv")
        gains = [float(r["NBS_dBd"]) for r in nominal if r["solver"] == "modern"]
        peaks = [min(pair) for key, pair in measurements()]
        for solver in solvers:
            source = {
                "modern": "../yagi/sector.csv",
                "opennec": "../expanded/onec-yagi.csv",
                "nec2": "../paired/yagi.csv",
            }[solver]
            raw = rows(HERE / source)
            for version in ("table", "figure"):
                data = [
                    r
                    for r in records
                    if r["solver"] == solver
                    and (r["elements"] != "3" or r["source"] == version)
                ]
                if version == "table":
                    for i, r in enumerate(data):
                        if solver == "modern":
                            e, h = raw[2 * i : 2 * i + 2]
                            self.assertAlmostEqual(
                                float(r["rear_E_dB"]), float(e["fine_dB"]), places=6
                            )
                            self.assertAlmostEqual(
                                float(r["rear_H_dB"]), float(h["fine_dB"]), places=6
                            )
                            self.assertAlmostEqual(
                                float(r["gain_dBd"]),
                                float(nominal[i + 6]["relative_dBd"]),
                                places=6,
                            )
                        else:
                            self.assertEqual(
                                float(r["gain_dBd"]), float(raw[i]["relative_dB"])
                            )
                            self.assertEqual(
                                float(r["FB_dB"]), float(raw[i]["front_back_dB"])
                            )

                def error(values, targets):
                    return mean(
                        abs(float(a) - float(b))
                        for a, b in zip(values, targets, strict=True)
                    )

                stats = [
                    error([r["gain_dBd"] for r in data], gains),
                    *(
                        error([r[k] for r in data], [r[k] for r in audit])
                        for k in ("E_deg", "H_deg")
                    ),
                    error(
                        [r[k] for r in data for k in ("rear_E_dB", "rear_H_dB")], peaks
                    ),
                ]
                self.assertTrue(all(map(math.isfinite, stats)))
                print(
                    solver, version, "MAE gain/E/H/rear", *(f"{v:.3f}" for v in stats)
                )
                for key in ("FB_dB", "rear_E_dB", "rear_H_dB"):
                    self.assertEqual(
                        float(data[1][key]) > float(data[0][key]), version == "figure"
                    )

    def test_controls(self):
        data = rows(HERE / "controls.csv")
        self.assertEqual(len(data), 26)
        nominal = {
            (r["elements"], r["source"]): r
            for r in rows(HERE / "yagi.csv")
            if r["solver"] == "modern"
        }
        baseline = {
            (r["elements"], r["case"]): r for r in rows(HERE.parent / "yagi/change.csv")
        }
        conditions = {}
        for r in data:
            n, source = r["elements"], r["source"]
            key = (
                r["driver"],
                float(r["read_shift"]),
                float(r["rod_shift"]),
                r["ground"],
            )
            self.assertNotIn((n, source, key), conditions)
            conditions[n, source, key] = r
            if r["ground"] == "pec":
                self.assertEqual(r["FB_0_dB"], "")
                continue
            fb = float(r["FB_0_dB"])
            if source == "table" and not any(key[1:3]):
                self.assertAlmostEqual(
                    fb, float(baseline[n, key[0]]["front_back_db"]), places=8
                )
            if r["D_re"]:
                ratio, width = array_factor(r)
                self.assertAlmostEqual(ratio, fb, delta=0.03)
                if key == ("original", 0, 0, "free"):
                    self.assertAlmostEqual(
                        width, float(nominal[n, source]["H_deg"]), delta=0.15
                    )
                    print(
                        source,
                        "three moments, F/B and H width",
                        round(ratio, 2),
                        round(width, 2),
                    )
        for driver in CASES:
            key = (driver, 0, 0, "free")
            a, b, c = [
                float(conditions[n, src, key]["FB_0_dB"])
                for n, src in (("3", "table"), ("5", "table"), ("3", "figure"))
            ]
            self.assertTrue(a > b > c)
        for ground in ("pec", "free"):
            for angle in (1, 5, 8):
                key = ("original", 0, 0, ground)
                a, b, c = [
                    float(conditions[n, src, key][f"FB_{angle}_dB"])
                    for n, src in (("3", "table"), ("5", "table"), ("3", "figure"))
                ]
                self.assertTrue(b > c)
                self.assertGreater(a - c, 5)
