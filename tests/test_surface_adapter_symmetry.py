"""Patch transformations in the 1981 cylinder and sphere examples."""

import unittest

import numpy as np

from antsolve.cards import DeckError, Unsupported
from antsolve.listing.geometry import patch_data, patch_records, patch_total
from tests.fixtures import PRINTED, PUBLIC
from tests.fixtures.patch_join import geometry

FACE = "SP 0 0 1 2 3 10 20 .1\n"


class TransformTests(unittest.TestCase):
    def test_cylinder(self):
        cards, result = geometry((PUBLIC / "guide06.nec").read_text("ascii"))
        self.assertEqual((result.symmetry, result.cell_patches, len(result.patches)), (0, 56, 56))
        self.assertEqual(result.patch_connections, ((5, -1, 2), (1, -1, 52)))
        self.assertEqual(
            result, geometry((PRINTED / "guide06.nec").read_text("ascii"), "fixed-bz")[1]
        )
        # Address the geometry cards by occurrence. Source comments shift physical lines.
        patches = [card.line for card in cards if card.code == "SP"]
        rotation = next(card.line for card in cards if card.code == "GR")
        first = patch_records(cards)
        self.assertEqual(first[patches[3]][0][:7], "     7P")
        self.assertEqual(first[patches[5]][0][:7], "    49P")
        self.assertIn("LABLES", first[rotation][0])
        self.assertIn("LABELS", patch_records(cards, "nec2d")[rotation][0])
        for index, center in ((1, (0.1, 0, 0)), (51, (0, 0, 0.11))):
            children = result.patches[index : index + 4]
            np.testing.assert_allclose(
                np.mean([p.center for p in children], axis=0), center, atol=1e-15
            )

    def test_sphere(self):
        cards, result = geometry((PUBLIC / "guide09.nec").read_text("ascii"))
        self.assertEqual((result.symmetry, result.cell_patches, len(result.patches)), (2, 10, 80))
        self.assertEqual(
            result, geometry((PRINTED / "guide09.nec").read_text("ascii"), "fixed-bz")[1]
        )
        reflection = next(card.line for card in cards if card.code == "GX")
        self.assertEqual(
            patch_records(cards)[reflection],
            ("      STRUCTURE REFLECTED ALONG THE AXES X Y Z.  TAGS INCREMENTED BY    0",),
        )
        self.assertTrue(
            patch_total(result.patches, 10, 2).endswith("\n STRUCTURE HAS 3 PLANES OF SYMMETRY\n")
        )
        first = result.patches[0]
        for i, patch in enumerate(result.patches[::10]):
            signs = np.array([(-1) ** bool(i & bit) for bit in (4, 2, 1)])
            self.assertEqual(patch.sign, signs.prod())
            for attr in ("center", "normal", "t1", "t2"):
                np.testing.assert_array_equal(getattr(patch, attr), signs * getattr(first, attr))
            self.assertEqual(patch.area, first.area)

    def test_move_reuses_previous_generation_and_only_translates_positions(self):
        _, copied = geometry(FACE + "GM 5 2 10 20 30 3 4 5")
        _, moved = geometry(FACE + "GM 5 0 10 20 30 3 4 5")
        self.assertEqual(copied.patches[1:2], moved.patches)
        self.assertEqual((copied.symmetry, copied.cell_patches), (0, 3))
        # Last row of a two-copy MOVE probe from each native build.
        self.assertEqual(
            list(patch_data(copied.patches))[-1],
            "    3   6.47433  11.60147  11.81685   0.1831  0.9620 -0.2026   0.10000"
            "  -0.7563  0.2695  0.5962   0.6281  0.0441  0.7769",
        )

    def test_rotation_count_includes_original(self):
        cards, result = geometry(FACE + "GR 2 4")
        self.assertEqual((result.symmetry, result.cell_patches), (-1, 1))
        np.testing.assert_allclose(
            [p.center for p in result.patches],
            [(1, 2, 3), (-2, 1, 3), (-1, -2, 3), (2, -1, 3)],
            atol=2e-9,
        )
        self.assertEqual(
            patch_records(cards)[2],
            ("      STRUCTURE ROTATED ABOUT Z-AXIS  4 TIMES.  LABLES INCREMENTED BY    2",),
        )
        self.assertTrue(
            patch_total(result.patches, 1, -1).endswith(
                "\n STRUCTURE HAS   4 FOLD ROTATIONAL SYMMETRY\n"
            )
        )

    def test_rotation_repeats_wire_tags_and_patch_contacts_together(self):
        _, model = geometry("GW 1 3 1 0 0 1 0 1 .01\nSP 0 0 1 0 0 90 0 .04\nGR 10 4")
        self.assertEqual((model.symmetry, model.cell_n, model.cell_patches), (-1, 3, 4))
        self.assertEqual([w.tag for w in model.wires], [1, 11, 21, 31])
        self.assertEqual(
            model.patch_connections, ((1, -1, 1), (4, -1, 5), (7, -1, 9), (10, -1, 13))
        )
        np.testing.assert_allclose(
            [w.a for w in model.wires],
            [(1, 0, 0), (0, 1, 0), (-1, 0, 0), (0, -1, 0)],
            atol=2e-9,
        )

    def test_reflection_metadata_and_reset(self):
        for op, flag, count in (("GX 0 0", 0, 1), ("GX 0 10", 1, 2), ("GX 0 101", 2, 4)):
            with self.subTest(mask=op):
                cards, result = geometry(FACE + op)
                self.assertEqual(
                    (result.symmetry, result.cell_patches, len(result.patches)), (flag, 1, count)
                )
        self.assertIn("AXES X   Z.", patch_records(cards)[2][0])
        for extra, count in (("GW 1 3 0 0 4 0 0 6 .01", 4), ("SP 0 0 0 0 0 0 0 1", 5)):
            _, result = geometry(FACE + "GX 0 101\n" + extra)
            self.assertEqual(
                (result.symmetry, result.cell_patches, len(result.patches)), (0, count, count)
            )

    def test_invalid_or_unsupported_transformations(self):
        with self.assertRaisesRegex(DeckError, "wire in or crossing plane of symmetry"):
            geometry(FACE + "GW 1 3 0 0 4 0 0 6 .01\nGX 0 100")
        for cards in (
            "GR 0 6",
            FACE + "GR 0 0",
            FACE + "GM 0 -1",
            FACE + "GX 0 -1",
            "SP 0 0 1 1 0 0 0 .1\nGX 0 1",
        ):
            with self.subTest(cards=cards), self.assertRaises(DeckError):
                geometry(cards)
        for cards in (
            FACE + "GR 0 2000000",
            FACE + "GM 0 2000000",
            FACE + "GR 0 300\nGX 0 111",
            FACE + "GX 0 101\nGM 0 0 10 20 30 3 4 5",
        ):
            with self.subTest(cards=cards), self.assertRaises(Unsupported):
                geometry(cards)
