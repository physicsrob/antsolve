"""Surface construction is testable before allocating a mixed matrix."""

import math
import unittest
from pathlib import Path

import numpy as np

from compatibility.patch_join import CASES, deck
from compatibility.patch_join.replay import faces
from antsolve.cards import Card, DeckError, Unsupported, _fixed_fields, _free_fields
from antsolve.listing.geometry import (
    patch_currents,
    patch_data,
    patch_records,
    patch_total,
)
from antsolve.model import Wire
from antsolve.surfaces import build_surfaces

MODELS = Path(__file__).resolve().parents[1] / "compatibility/models/free"


def geometry(text, fields=_free_fields):
    """Read just the geometry, including cases with an unsupported excitation."""
    cards, wires = [], []
    for i, line in enumerate(text.splitlines(), 1):
        if line.startswith(("CM", "CE")):
            continue
        if line.startswith("GE"):
            break
        c = Card(i, line[:2], line, *fields(line, 2))
        cards.append(c)
        if c.code == "GW":
            wires.append(Wire(*c.ints, c.reals[:3], c.reals[3:6], c.reals[6]))
        if c.code == "GS":
            s = c.reals[0]
            wires = [
                Wire(w.tag, w.n, tuple(s * x for x in w.a), tuple(s * x for x in w.b), s * w.radius)
                for w in wires
            ]
    return cards, build_surfaces(cards, wires)


class SurfaceGeometryTests(unittest.TestCase):
    def test_ten_delaware_examples_are_closed(self):
        # The first three are geometry-only checks on plane-wave inputs.
        for i, count in enumerate((54, 8, 17, 54, 96, 24, 6, 20, 70, 48), 1):
            name = f"udel-patch{i:02}.nec"
            with self.subTest(model=name):
                _, g = geometry((MODELS / name).read_text("ascii"))
                self.assertEqual(len(g.patches), count)
                self.assertFalse(g.connections)
                frames = np.array([(p.t1, p.t2, p.normal) for p in g.patches])
                np.testing.assert_allclose(np.linalg.det(frames), 1, atol=1e-12)
                areas = np.array([p.area for p in g.patches])
                self.assertTrue(np.all(areas > 0))
                np.testing.assert_allclose(areas @ frames[:, 2], 0, atol=1e-12)

    def test_grid_order_and_scaling(self):
        cards, g = geometry("SM 2 3 0 0 0 4 0 0\nSC 0 0 4 6 0\nGS 0 0 .5\nSP 0 0 9 8 7 0 0 3")
        *grid, tail = g.patches
        self.assertEqual(
            [p.center for p in grid], [(x, y, 0) for y in (0.5, 1.5, 2.5) for x in (0.5, 1.5)]
        )
        self.assertTrue(all(p.area == 1 and p.normal == (0, 0, 1) for p in grid))
        self.assertEqual((tail.center, tail.area), ((9, 8, 7), 3))
        self.assertEqual((tail.t1, tail.t2), ((0, 1, 0), (0, 0, 1)))
        records = patch_records(cards)
        self.assertEqual(records[1][0][-32:], "     SURFACE -   2 BY  3 PATCHES")
        self.assertEqual(
            records[2][0].split(),
            ["4.00000", "6.00000", "0.00000", "0.00000", "6.00000", "0.00000"],
        )
        self.assertTrue(records[4][0].startswith("     7P"))
        self.assertEqual(
            patch_total(g.patches),
            "   TOTAL PATCHES USED=    7      NO. PATCHES IN A SYMMETRIC CELL=    7",
        )

    def test_strip_triangle_and_area_weighted_quadrilateral(self):
        cards, g = geometry(
            "SP 0 1 0 0 0 2 0 0\nSC 0 1 2 1 0\nSC 0 1 2 2 0\n"
            "SC 0 3 1 3 0 0 3 0\nSP 0 2 0 0 1 3 0 1\nSC 0 2 0 2 1"
        )
        first, second, quad, tri = g.patches
        self.assertEqual((first.center, second.center), ((1, 0.5, 0), (1, 1.5, 0)))
        self.assertEqual((quad.area, tri.area), (1.5, 3))
        np.testing.assert_allclose(quad.center, (7 / 9, 2 + 4 / 9, 0))
        np.testing.assert_allclose(tri.center, (1, 2 / 3, 1))
        self.assertEqual((tri.t1, tri.t2), ((1, 0, 0), (0, 1, 0)))
        records = patch_records(cards)
        self.assertEqual(len(records[3]), 2)
        self.assertTrue(records[4][0].startswith("     3Q"))
        self.assertTrue(records[5][0].startswith("     4T"))

    def test_arbitrary_normal_and_printed_projection(self):
        _, g = geometry("SP 0 0 2 4 -1 90 60 4\nSP 0 0 0 0 0 30 45 1")
        top, tilted = g.patches
        self.assertEqual(top.t1, (1, 0, 0))
        np.testing.assert_allclose(top.normal, (0, 0, 1), atol=1e-10)
        np.testing.assert_allclose(tilted.normal, (math.sqrt(3 / 8), math.sqrt(3 / 8), 0.5))
        # Use the top patch for its axis-aligned tangents.
        patch_id, row = list(patch_currents((top,), [(3 + 4j, -2j, 0j)], 2))[-2:]
        self.assertEqual(patch_id, "    1")
        self.assertEqual(
            row,
            "   1.000  2.000 -0.500 5.0000E+00   53.13 2.0000E+00  -90.00"
            "  3.00E+00  4.00E+00 -0.00E+00 -2.00E+00  0.00E+00  0.00E+00",
        )

    def test_direct_cube_faces_before_and_after_contact(self):
        for name in CASES:
            for fields in (_free_fields, _fixed_fields):
                with self.subTest(case=name, reader=fields.__name__):
                    cards, g = geometry(deck(name, direct=True).decode("ascii"), fields)
                    expected = {"gap": (), "down": ((7, 1, 2),)}.get(name, ((1, -1, 2),))
                    self.assertEqual(g.connections, expected)
                    actual = [(*p.center, *p.normal, p.area, *p.t1, *p.t2) for p in g.patches]
                    self.assertEqual(actual, faces(name, direct=True))
                    # The first split shifts face 3 to patch 6 only in the data table.
                    self.assertTrue(patch_records(cards)[6][0].startswith("     3R"))
                    self.assertEqual(len(list(patch_data(g.patches))[-1]), 120)

    def test_wire_patch_tolerance_is_l1_at_both_ends_of_comparison(self):
        # Each segment displacement is (1, 0, 1). The threshold is .002 m.
        for offset, attached in ((0.0015, True), (0.0021, False)):
            _, g = geometry(f"GW 1 1 {offset} 0 0 {1+offset} 0 1 .01\nSP 0 0 0 0 0 90 0 4")
            self.assertEqual(g.connections, ((1, -1, 1),) if attached else ())
            self.assertEqual(len(g.patches), 4 if attached else 1)
        _, g = geometry("GW 1 1 .0011 .0011 0 1.0011 .0011 1 .01\nSP 0 0 0 0 0 90 0 4")
        self.assertFalse(g.connections)

    def test_two_contacts_are_numbered_in_patch_order(self):
        _, g = geometry(
            "GW 1 2 2 0 2 2 0 0 .01\nGW 2 2 0 0 0 0 0 2 .01\n" "SM 2 1 -1 -1 0 3 -1 0\nSC 0 0 3 1 0"
        )
        self.assertEqual(g.connections, ((3, -1, 1), (2, 1, 5)))
        self.assertEqual([p.center for p in g.patches[::4]], [(0.5, 0.5, 0), (2.5, 0.5, 0)])

    def test_nonsquare_uses_equal_area_square_for_children(self):
        _, g = geometry("GW 1 3 2 1 0 2 1 3 .01\nSP 0 1 0 0 0 4 0 0\nSC 0 1 4 2 0")
        self.assertEqual(g.connections, ((1, -1, 1),))
        self.assertEqual([p.area for p in g.patches], [2] * 4)
        d = math.sqrt(2) / 2
        self.assertEqual(g.patches[0].center, (2 + d, 1 + d, 0))

    def test_ambiguous_contacts_and_capacity(self):
        face = "SP 0 0 0 0 0 90 0 4"
        wire = "GW 1 2 0 0 0 0 0 2 .01"
        for cards, line in (
            ([face, "GW 1 2 0 0 -1 0 0 1 .01", "SP 0 0 1 2 3 90 0 1"], 1),
            ([face, wire, "GW 2 2 0 0 0 2 0 0 .01"], 1),
            ([face, wire, "GW 2 2 .5 .5 0 .5 .5 2 .01"], 1),
            ([wire, face, face], 3),
            ([face, "GW 1 4090 0 0 0 0 0 2 .01"], 1),
        ):
            with self.subTest(cards=cards), self.assertRaises(Unsupported) as caught:
                geometry("\n".join(cards))
            self.assertEqual(caught.exception.line, line)

    def test_bad_cards(self):
        for text in (
            "SP 0 1 0 0 0 1 0 0",
            "SC 0 1 0 0 0",
            "SP 0 0 0 0 0 90 0 0",
            "SP 0 5",
            "SP 0 2 0 0 0 1 0 0\nSC 0 2 2 0 0",
            "SP 0 3 0 0 0 1 0 0\nSC 0 3 1 1 0 0 1 .5",
            "SM 0 1 0 0 0 1 0 0\nSC 0 0 1 1 0",
            "SM 1 1 0 0 0 1 0 0\nSC 0 0 1 1 0\nSC 0 1 2 2 0",
            "SP 0 0 0 0 0 0 0 1\nGS 0 0 1.E200",
        ):
            with self.subTest(cards=text), self.assertRaises(DeckError):
                geometry(text)
        with self.assertRaises(Unsupported):
            geometry("SM 2000000 1 0 0 0 1 0 0\nSC 0 0 1 1 0")
