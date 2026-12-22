"""Patch transformations in the 1981 cylinder and sphere examples."""

import os
import unittest
from pathlib import Path

import numpy as np

from antsolve.cards import DeckError, Unsupported, _fixed_fields, _free_fields
from antsolve.listing.geometry import patch_data, patch_records, patch_total
from tests.test_surface_adapter import MODELS, geometry

PRINTED = MODELS.parents[1] / "lineage" / "printed"
FACE = "SP 0 0 1 2 3 10 20 .1\n"


class TransformTests(unittest.TestCase):
    def test_cylinder(self):
        cards, result = geometry((MODELS / "guide06.nec").read_text("ascii"))
        self.assertEqual((result.symmetry, result.cell_patches, len(result.patches)), (0, 56, 56))
        self.assertEqual(result.connections, ((5, -1, 2), (1, -1, 52)))
        self.assertEqual(
            result, geometry((PRINTED / "guide06.nec").read_text("ascii"), _fixed_fields)[1]
        )
        first = patch_records(cards)
        self.assertEqual(first[6][0][:7], "     7P")
        self.assertEqual(first[9][0][:7], "    49P")
        self.assertIn("LABLES", first[8][0])
        self.assertIn("LABELS", patch_records(cards, "nec2d")[8][0])
        for index, center in ((1, (0.1, 0, 0)), (51, (0, 0, 0.11))):
            children = result.patches[index : index + 4]
            np.testing.assert_allclose(
                np.mean([p.center for p in children], axis=0), center, atol=1e-15
            )

    def test_sphere(self):
        cards, result = geometry((MODELS / "guide09.nec").read_text("ascii"))
        self.assertEqual((result.symmetry, result.cell_patches, len(result.patches)), (2, 10, 80))
        self.assertEqual(
            result, geometry((PRINTED / "guide09.nec").read_text("ascii"), _fixed_fields)[1]
        )
        self.assertEqual(
            patch_records(cards)[12],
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
            FACE + "GW 1 3 0 0 4 0 0 6 .01\nGX 0 100",
        ):
            with self.subTest(cards=cards), self.assertRaises(Unsupported):
                geometry(cards)

    @unittest.skipUnless(os.environ.get("ANTSOLVE_STUDY"), "needs native guide listings")
    def test_native_guide_declarations_totals_and_all_data_rows(self):
        root = Path(os.environ["ANTSOLVE_STUDY"])
        for name in ("guide06", "guide09"):
            for layout, fields, inputs, reference in (
                (
                    "nec1981",
                    _fixed_fields,
                    PRINTED,
                    root / "printed-guide/runs/nec" / name / "nec.stdout",
                ),
                ("nec2d", _free_fields, MODELS, root / "public/nec2dx/dx" / name / "case.out"),
            ):
                with self.subTest(name=name, layout=layout):
                    cards, result = geometry((inputs / f"{name}.nec").read_text("ascii"), fields)
                    text = reference.read_text("ascii")
                    records = patch_records(cards, layout)
                    self.assertIn(
                        "\n".join(line for rows in records.values() for line in rows), text
                    )
                    total = patch_total(result.patches, result.cell_patches, result.symmetry)
                    self.assertIn(f"SYMMETRY FLAG={result.symmetry:3d}\n{total}", text)
                    self.assertIn("\n".join(patch_data(result.patches)), text)
