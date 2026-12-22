"""Independent geometry checks and previously measured wire probes."""

import csv
from math import dist
import os
from pathlib import Path
import unittest

import numpy as np

from compatibility.acceptance import compare
from compatibility.contracts import probes
from antsolve import DeckError, Unsupported, parse_program
from antsolve.compat import simulate
from antsolve.geometry import endpoints
from tests.test_wire_shapes_reference import cases

CONTROLS = {case.name: case.deck() for case in cases()}
STUDY = os.environ.get("ANTSOLVE_STUDY")


def first_model(geometry):
    data = f"CE Wire\n{geometry}\nGE\nEX 0 0 1 0 1\nXQ\nEN\n"
    return parse_program(data).executions[0].model


class GeneratedWires(unittest.TestCase):
    def test_arc_starts_at_positive_x_reverses_and_closes_only_when_requested(self):
        forward = first_model("GA 1 4 .1 0 180 .001")
        reverse = first_model("GA 1 4 .1 180 0 .001")
        points = [forward.wires[0].a, *(w.b for w in forward.wires)]
        np.testing.assert_allclose(
            points[::2], [(0.1, 0, 0), (0, 0, 0.1), (-0.1, 0, 0)], atol=1e-11
        )
        np.testing.assert_allclose([w.a for w in reverse.wires], points[:0:-1], atol=1e-11)
        self.assertEqual(endpoints(forward)[0][0, -1], 0)
        loop = first_model("GA 3 24 .1 0 360 .001")
        self.assertEqual((loop.n, loop.cell_n, loop.symmetry), (24, 24, 0))
        self.assertEqual(loop.wires[0].a, loop.wires[-1].b)
        links, junctions = endpoints(loop)
        self.assertEqual((links[0, -1], links[23, 1], junctions), (24, 1, ()))

    def test_arc_above_ground_snaps_both_ends(self):
        program = parse_program(CONTROLS["arc_ground"])
        wire = program.executions[0].model.wires
        self.assertEqual(wire[0].a[2], 0)
        self.assertEqual(wire[-1].b[2], 0)
        self.assertTrue(all(w.b[2] > 0 for w in wire[:-1]))

    def test_unused_arc_and_taper_fields_do_not_change_expansion(self):
        ordinary = CONTROLS["arc_taper"]
        extra = CONTROLS["unused_fields"]
        for dialect in ("free", "fixed-bz"):
            with self.subTest(dialect=dialect):
                a, b = (
                    parse_program(deck, dialect=dialect).executions[0].model
                    for deck in (ordinary, extra)
                )
                self.assertEqual(a.wires, b.wires)

    def test_gc_length_and_radius_progress_independently(self):
        for ratio in (0.8, 1.0, 1.0000005, 1.25):
            with self.subTest(ratio=ratio):
                m = first_model(f"GW 7 5 -.01 .02 .03 .29 .32 .33\nGC 0 0 {ratio} .001 .016")
                self.assertEqual(m.wires[-1].b, (0.29, 0.32, 0.33))
                radii = [w.radius for w in m.wires]
                np.testing.assert_allclose(radii, [0.001, 0.002, 0.004, 0.008, 0.016])
                lengths = np.array([dist(w.a, w.b) for w in m.wires])
                expected = 1 if abs(ratio - 1) < 1e-6 else ratio
                np.testing.assert_allclose(lengths[1:] / lengths[:-1], expected)
                self.assertEqual([w.tag for w in m.wires], [7] * 5)
                self.assertEqual([w.generated for w in m.wires], [False] + [True] * 4)

    def test_input_numbering_survives_taper_copy_and_scaling(self):
        cards = (
            "CE\nGW 3 3 0 0 -.1 0 0 .1 0\nGC 0 0 1 .001 .004\n"
            "GM 2 1 0 0 0 .3 0 0\nGA 7 12 .15 0 180 .001\nGS 0 0 .5\n"
            "GE 0 1\nEX 0 7 6 0 1\nXQ\nEN\n"
        )
        run = simulate(cards)
        execution = run.results[0].execution
        self.assertEqual(execution.feeds, ((7, 12),))
        self.assertEqual(execution.model.n, 18)
        self.assertEqual(execution.model.wires[4].radius, 0.001)
        self.assertIn("     2  ARC RADIUS =  0.15000", run.listing)
        self.assertIn("0.00100     12        7    18       7", run.listing)
        self.assertEqual(run.listing.count("ABOVE WIRE IS TAPERED."), 1)
        self.assertIn("RADIUS FROM  0.00100 TO  0.00400", run.listing)
        lines = run.artifacts["fort.8"].splitlines()
        self.assertEqual(len(lines), 18)
        self.assertAlmostEqual(float(lines[6].split()[6]), 0.0005)

    def test_helix_reverses_handedness_but_stays_above_xy_plane(self):
        wires = [
            parse_program(CONTROLS[key]).executions[0].model.wires
            for key in ("helix", "helix_reversed", "helix_default")
        ]
        for a, b, c in zip(*wires, strict=True):
            self.assertEqual(a, c)
            x, y, z = a.b
            self.assertEqual(b.b, (y, x, z))
            self.assertGreater(z, 0)
        self.assertAlmostEqual(wires[0][-1].b[2], 0.2)
        # The DX HELIX approximation to pi leaves a small residual.
        self.assertAlmostEqual(wires[0][-1].b[1], -8.5743669e-9, delta=1e-15)

    def test_helix_listing_and_historical_defaults(self):
        for name, note in (
            ("helix_default", "THE PITCH ANGLE IS   21.6970"),
            ("helix_ellipse", "THE LENGTH OF WIRE/TURN IS    0.1257"),
            ("helix_ellipse_y", "THE PITCH ANGLE IS   42.0200"),
            ("helix_cone", "THE CONE ANGLE OF THE SPIRAL IS    0.0997"),
            ("helix_cone_reversed", "THE CONE ANGLE OF THE SPIRAL IS   -0.0997"),
        ):
            with self.subTest(name=name):
                self.assertIn(note, simulate(CONTROLS[name]).listing)
        zero = parse_program(CONTROLS["helix_cone_zero"]).executions[0].model
        regular = parse_program(CONTROLS["helix_cone"]).executions[0].model
        self.assertLess(zero.wires[0].b[1], regular.wires[0].b[1] / 10)
        with self.assertRaises(Unsupported):
            parse_program(CONTROLS["helix"], dialect="fixed-bz")

    def test_invalid_declarations_have_source_locations(self):
        gw = "GW 1 7 0 0 -.25 0 0 .25 0"
        gc = "GC 0 0 1 .001 .002"
        for geometry, line in (
            (gc, 2),
            (gw, 3),
            (gw + "\nGS 0 0 1\n" + gc, 3),
            (gw + "\n" + gc + "\n" + gc, 4),
            (gw + "\nGC 0 0 0 .001 .002", 3),
            (gw + "\nGC 0 0 1 .001 0", 3),
            (gw.replace("1 7", "1 1") + "\n" + gc, 2),
            (gw + "\nGC 0 0 1e99 .001 .002", 3),
            ("GA 1 12 .1 0 420 .001", 2),
            ("GA 1 12 .1 0 0 .001", 2),
            ("GA 1 2 .1 0 360 .001", 2),
            ("GA -1 12 .1 0 90 .001", 2),
            ("GA 1 400000 .1 0 180 .001", 2),
            ("GH 1 20 0 .2 .04 0 .04 0 .001", 2),
            ("GH 1 20 .1 0 .04 0 .04 0 .001", 2),
            ("GH 1 20 .1 .2 .04 0 .04 0 -.001", 2),
        ):
            with self.subTest(geometry=geometry), self.assertRaises(DeckError) as error:
                first_model(geometry)
            self.assertEqual(error.exception.line, line)
        with self.assertRaisesRegex(DeckError, "GW requires GC"):
            parse_program("CE\n" + gw + "\n")

    def test_printed_and_dx_impedances(self):
        for name, impedance in (
            ("arc", 57.288 + 43.0975j),
            ("loop", 123.734 - 93.3283j),
            ("taper", 90.2653 + 46.857j),
            ("taper_ek", 90.2585 + 46.8355j),
            ("arc_taper", 116.907 - 455.738j),
        ):
            for dialect in ("fixed-bz", "free"):
                with self.subTest(name=name, dialect=dialect):
                    result = simulate(CONTROLS[name], dialect=dialect).results[0]
                    self.assertAlmostEqual(result.impedances[0], impedance, delta=0.0008)
        self.assertAlmostEqual(
            simulate(CONTROLS["coils"]).results[0].impedances[0], 28.1942 + 257.916j, delta=0.0008
        )

    @unittest.skipUnless(STUDY, "archived NEC2DX reports not supplied")
    def test_archived_probes(self):
        with Path(probes.__file__).with_name("probes.tsv").open() as records:
            selected = {
                r["case"]: r
                for r in csv.DictReader(records, delimiter="\t")
                if r["profile"] == "nec2dx"
            }
        for name in ("arc", "loop", "helix", "taper"):
            with self.subTest(name=name):
                root = Path(STUDY) / "contracts" / "nec2dx" / name
                deck = (root / "case.nec").read_bytes()
                listing = (root / "case.out").read_text("ascii")
                self.assertEqual(probes.sha(deck), selected[name]["input_sha256"])
                self.assertEqual(
                    probes.sha(probes.normalized(listing)), selected[name]["listing_sha256"]
                )
                result = compare(listing, simulate(deck).listing)
                self.assertTrue(result.passed, result.note)
