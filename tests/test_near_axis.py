"""NEFLD and NHFLD convention at a wire, joint, tip and axis extension."""

import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from compatibility.acceptance import compare
from compatibility.fortran import driver
from compatibility.fortran.build import digest, sha
from antsolve import Unsupported
from antsolve.compat import simulate

NATIVE = os.environ.get("ANTSOLVE_NATIVE")
WIRE = "GW  1    9        0.        0.      -.25        0.        0.       .25      .001"
ARM = "GW  2    5        0.        0.       .25       .17        0.       .25      .002"
HIGH = "GW  1    9      -.25        0.       .25       .25        0.       .25      .001"
SLOPE = "GW  1    9        0.        0.        .1       .24        0.       .42      .001"
AT_JOINT = "  0    1    1    1        0.        0.       .25"
BEYOND = "  0    1    1    1        0.        0.       .35"
ACROSS = "  0    1    4    1      .037        0.       .25        0.     .0004"
GROUND_INPUT = {
    "free": b"13. 0.005 299.8 0\n",
    "fixed-bz": b"       13.     0.005     299.8    0\n",
}


def _deck(grid, wires=(WIRE,), controls=(), requests=("NE", "NH")):
    # All records are valid in both profiles without conversion.
    cards = ["CE Wire observation radius", *wires, "GE", "FR  0    1    0    0     299.8"]
    cards.extend((*controls, "EX  0    1    5    0        1."))
    cards.extend(key + grid for key in requests)
    return ("\n".join(cards) + "\nEN\n").encode("ascii")


CASES = {
    "feed": _deck("  0    1    1    1        0.        0.        0."),
    "beyond": _deck(BEYOND),
    "radial_limit": _deck("  0    2    1    1   .000948        0.      .037   .000001"),
    "tip_limit": _deck(
        "  0    1    1    2        0.        0.   .250005        0.        0.   .000001"
    ),
    "thin_first": _deck(AT_JOINT, (WIRE, ARM)),
    "thick_first": _deck(AT_JOINT, (ARM, WIRE)),
    "extended": _deck(
        "  0    9    1    1        0.        0.      .037   .000125", controls=("EK",)
    ),
    "bent_h": _deck(BEYOND, (WIRE, ARM), ("EK",), ("NH",)),
    "image": _deck("  0    1    1    1      -.15        0.        .1", (SLOPE,), ("GN  1",)),
    "simple": _deck(ACROSS, (HIGH,), ("GN  0    0    0    0       13.      .005",)),
    "perfect": _deck(ACROSS, (HIGH,), ("GN  1",)),
    "sommerfeld": _deck(ACROSS, (HIGH,), ("GN  2    0    0    0       13.      .005",)),
}


def values(name, dialect="free"):
    run = simulate(CASES[name], dialect=dialect)
    return tuple(obs.values for r in run.results for obs in r.observations)


class AxisFields(unittest.TestCase):
    def test_on_wire_and_axis_beyond_end(self):
        for name, magnitude, phase in (("feed", 18, -180), ("beyond", 2.9363, -158.06)):
            e, h = values(name)
            np.testing.assert_array_equal(h, np.zeros((1, 3)))
            np.testing.assert_array_equal(e[:, :2], np.zeros((1, 2)))
            expected = magnitude * np.exp(1j * np.deg2rad(phase))
            np.testing.assert_allclose(e[0, 2], expected, rtol=1e-4)

    def test_two_sides_of_each_historical_cutoff(self):
        # These pairs round to identical four-place coordinates. Compare
        # the unrounded samples in input order using the printed magnitudes.
        e, h = values("radial_limit")
        np.testing.assert_allclose(abs(e[:, 0]), [60.525, 127.78], rtol=5e-5)
        np.testing.assert_allclose(abs(h[:, 1]), [0.82246, 1.7358], rtol=5e-5)
        e, _ = values("tip_limit")
        np.testing.assert_allclose(abs(e[:, 2]), [414.53, 5.9349e6], rtol=5e-5)

    def test_first_matching_segment_supplies_radius_to_all_sources(self):
        for name, magnitudes in (
            ("thin_first", [43.641, 38.671]),
            ("thick_first", [21.585, 19.446]),
        ):
            e, h = values(name)
            np.testing.assert_allclose(abs(e[0, [0, 2]]), magnitudes, rtol=5e-5)
            np.testing.assert_array_equal(h, np.zeros((1, 3)))

    def test_extended_kernel_and_nonfinite_bend(self):
        e, _ = values("extended")
        np.testing.assert_allclose(abs(e[0, 2]), 2.1300, rtol=5e-5)
        # Both builds print NaN for this electric field. HSFLD remains finite.
        with self.assertRaisesRegex(Unsupported, "singular on-axis EK"):
            simulate(_deck(BEYOND, (WIRE, ARM), ("EK",), ("NE",)))
        (h,) = values("bent_h")
        np.testing.assert_allclose(abs(h[0, 1]), 0.0019595, rtol=5e-5)

    def test_image_and_ground_specific_magnetic_fields(self):
        e, h = values("image")
        np.testing.assert_allclose(abs(e[0, [0, 2]]), [0.95810, 0.98830], rtol=5e-5)
        np.testing.assert_array_equal(h, np.zeros((1, 3)))
        for name, dialect, magnitude in (
            ("simple", "free", 0.0016693),
            ("perfect", "free", 0.0026579),
            ("sommerfeld", "free", 0.0017300),
            ("sommerfeld", "fixed-bz", 0.0016895),
        ):
            with self.subTest(name=name, dialect=dialect):
                _, h = values(name, dialect)
                np.testing.assert_allclose(abs(h[0, 1]), magnitude, rtol=5e-5)

    @unittest.skipUnless(NATIVE, "requires both pinned solver and SOMNEC builds")
    def test_native_listings(self):
        key = sha(b"".join((*CASES.values(), *GROUND_INPUT.values())))
        if key != "61276fdc015fb0c42e0db1f44132a48579fa1d243c149df91c657530b9aee50b":
            raise driver.Guarded("review wire-axis decks before invoking Fortran")
        for dialect, build, profile, solver, generator in (
            ("free", "reference", "fortran", "nec2dx", "somnec2d"),
            ("fixed-bz", "printed", "printed", "nec", "somnec"),
        ):
            root = (Path(NATIVE) / build).resolve()
            manifest = Path(driver.__file__).parents[1] / profile / "build.json"
            pins = json.loads(manifest.read_text("ascii"))["executables"]
            for binary in (solver, generator):
                if digest(root / binary) != pins[binary]["sha256"]:
                    raise driver.Guarded(f"unexpected executable {binary}")
            fixed = dialect == "fixed-bz"
            count = 0
            for name, data in CASES.items():
                with self.subTest(dialect=dialect, case=name), TemporaryDirectory() as temp:
                    work = Path(temp)
                    if name == "sommerfeld":
                        driver.invoke(root / generator, GROUND_INPUT[dialect], work, timeout=5)
                        log = (work / f"{generator}.stdout").read_bytes()
                        self.assertNotIn(b"NO CONVERGENCE", log)
                        self.assertNotIn(b"STEP SIZE LIMITED", log)
                        self.assertIn(
                            (work / f"{generator}.stderr").read_bytes(),
                            (
                                b"",
                                b"Note: The following floating-point exceptions are signalling: "
                                b"IEEE_UNDERFLOW_FLAG IEEE_DENORMAL\n",
                            ),
                        )
                    (work / "case.nec").write_bytes(data)
                    driver.invoke(root / solver, data if fixed else driver.INPUT, work, timeout=5)
                    self.assertEqual((work / f"{solver}.stderr").read_bytes(), b"")
                    ref = (work / ("nec.stdout" if fixed else "case.out")).read_text("ascii")
                    run = simulate(data, dialect=dialect)
                    score = compare(ref, run.listing, deck=data)
                    self.assertTrue(score.passed, score.note)
                    self.assertEqual(score.different_fields, 0)
                    count += score.printed_fields
            self.assertEqual(count, 3475)
