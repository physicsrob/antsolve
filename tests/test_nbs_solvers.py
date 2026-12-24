"""Compare two installed solvers with the six nominal NBS TN 688 Yagis."""

import unittest
import csv
from itertools import pairwise
import math

import numpy as np

from antsolve import NEC2, Galerkin

from tests.fixtures import FIXTURES

INPUTS = FIXTURES / "nbs"
# Azimuth through +x (E plane), then polar angle through +x (H plane).
CUTS = "RP 0 1 721 0 90 -90 0 .25\nRP 0 721 1 0 0 0 .25 0\n"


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
    deck = (INPUTS / name).read_text(encoding="ascii")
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


def calculate(method, cases):
    """One folded-dipole reference per method. Each antenna gets one solve."""
    reference, _ = _solve(method, "reference.nec", 44)
    for row in cases:
        n = int(row["elements"])
        forward, (e, h, fb) = _solve(method, f"yagi_{n:02}.nec", int(row["segments"]), n in (3, 5))
        relative = forward - reference
        yield dict(
            solver=method.name,
            scenario="nominal",
            **{
                k: v
                for k, v in row.items()
                if k.startswith("NBS_") or k in ("boom", "elements", "segments")
            },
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


class RangeComparison(unittest.TestCase):
    """Viezbicke, NBS TN 688 (1976). See tests/fixtures/README.md for assumptions."""

    def test_width_uses_first_crossings_around_forward_and_interpolates_in_db(self):
        # The sidelobes exceed the forward gain. The first crossings are
        # -4/3 and +3/2 degrees, so neither side can stand in for the other.
        db = np.array([13, 3, 9, 10, 8, 6, 14])
        self.assertAlmostEqual(beamwidth(np.arange(-3, 4), db), 17 / 6)
        with self.assertRaisesRegex(ValueError, "3 dB"):
            beamwidth(np.arange(-1, 2), np.array([5, 10, 9]))

    def test_six_arrays_against_recorded_gain_and_measured_residuals(self):
        with (INPUTS / "measurements.csv").open(newline="", encoding="ascii") as stream:
            stored = list(csv.DictReader(stream))
        self.assertEqual(len(stored), 12)
        for method in (NEC2(), Galerkin()):
            with self.subTest(solver=method.name):
                rows = [r for r in stored if r["solver"] == method.name]
                self.assertEqual([int(r["elements"]) for r in rows], [3, 5, 6, 12, 17, 15])
                self.assertEqual(
                    [float(r["NBS_dBd"]) for r in rows], [7.1, 9.2, 10.2, 12.25, 13.4, 14.2]
                )
                check(calculate(method, rows), rows)
