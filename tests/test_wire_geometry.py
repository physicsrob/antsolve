"""Transform, connect and report wire structures under both historical profiles."""

import os
import unittest
from dataclasses import FrozenInstanceError, replace
from pathlib import Path

import numpy as np

from compatibility import joins
from compatibility.acceptance import compare
from antsolve import DeckError, Unsupported, Wire, parse_program
from antsolve.compat import simulate
from antsolve.geometry import endpoints, segment_rows
from antsolve.kernels import Plan
from antsolve.listing.geometry import geometry_records
from antsolve.topology import vertices

ROOT = Path(__file__).resolve().parents[1]
COMPAT = ROOT / "compatibility"
STUDY = os.environ.get("ANTSOLVE_STUDY")


def wire_model(cards, commands=""):
    """Inspect the scheduled physical model without assembling a matrix."""
    deck = f"CE Geometry probe\n{cards}\n{commands}EX 0 0 1 0 1\nXQ\nEN\n"
    return parse_program(deck).executions[0].model


def geometry_case(case):
    # Some original cases stop at GE. Add a trigger only to access the
    # expanded geometry and never pass those cases to the numerical solver.
    source = case.deck()
    if not case.drive:
        ground = b"GN  1\n" if case.ge == 1 else b""
        source = (
            source[: source.rindex(b"EN")] + ground + b"EX  0    0    1    0        1.\nXQ\nEN\n"
        )
    return parse_program(source, dialect="fixed-bz")


class WireTransforms(unittest.TestCase):
    def test_transformed_wire_retains_one_uniform_solver_span(self):
        model = wire_model("GW 1 5 0 0 0 0 .3 0 .001\nGM 0 0 90 0 45 .12 .8 0\nGE")
        (wire,) = model.wires
        self.assertEqual((wire.n, Plan(model).starts.shape), (5, (1, 3)))
        plain = Wire(1, 5, wire.a, wire.b, 0.001)
        self.assertEqual(wire, plain)
        self.assertEqual(hash(wire), hash(plain))
        # Replacing the span starts a new WIRE, without old transformed steps.
        fresh = replace(wire, n=2, a=(0, 0, 0), b=(1, 0, 0))
        self.assertEqual(tuple(vertices(fresh)), ((0, 0, 0), (0.5, 0, 0), (1, 0, 0)))
        self.assertEqual(len(tuple(vertices(wire))), 6)
        with self.assertRaises(FrozenInstanceError):
            wire.n = 2

    def test_radial_screen_and_signed_junction(self):
        m = wire_model("GW 0 12 0 0 .01 30 0 .01 .003\nGR 0 6\nGE 1")
        self.assertEqual((m.n, m.cell_n, m.cell_unknowns, m.symmetry), (72, 12, 12, -1))
        self.assertEqual(endpoints(m)[1], ((-1, -13, -25, -37, -49, -61),))
        self.assertEqual([w.tag for w in m.wires], [0] * 6)
        np.testing.assert_allclose(m.wires[1].b, (15, 15 * 3**0.5, 0.01), atol=1e-8)

    def test_move_profile_changes_feed_without_changing_wire_coordinates(self):
        data = (COMPAT / "changes/gm-zero.nec").read_bytes()
        for dialect, tags, number, impedance in (
            ("fixed-bz", [0, 7, 7], 11, 110.789 + 46.7252j),
            ("free", [0, 0, 7], 18, 43.2299 - 149.792j),
        ):
            with self.subTest(dialect=dialect):
                run = simulate(data, dialect=dialect)
                (result,) = run.results
                self.assertEqual([w.tag for w in result.execution.model.wires], tags)
                self.assertEqual(result.execution.feeds, ((7, number),))
                self.assertAlmostEqual(result.impedances[0], impedance, delta=0.00051)
                self.assertIn("     7       15    21       7", run.listing)

    def test_move_subset_and_scale_of_previous_copies(self):
        m = wire_model(
            "GW 1 3 0 0 0 0 0 1 .001\nGW 2 3 1 0 0 1 0 1 .001\nGM 10 2 0 0 90 0 0 2 2\nGS 0 0 2\nGE"
        )
        self.assertEqual([w.tag for w in m.wires], [1, 2, 12, 22])
        self.assertEqual(m.cell_n, 12)
        np.testing.assert_allclose(
            [w.a for w in m.wires], [(0, 0, 0), (2, 0, 0), (0, 2, 4), (-2, 0, 8)], atol=1e-8
        )
        self.assertEqual([w.radius for w in m.wires], [0.002] * 4)

    def test_generated_tag_order_and_ground_cell_size(self):
        for ge, cell in [(0, 1), (-1, 2)]:
            m = wire_model(f"GW 1 1 1 0 1 1 0 2 .001\nGX 10 101\nGE {ge}")
            self.assertEqual((m.cell_n, m.symmetry), (cell, 2))
            self.assertEqual([w.tag for w in m.wires], [1, 11, 21, 31])
            self.assertEqual(
                [w.a for w in m.wires], [(1, 0, 1), (1, 0, -1), (-1, 0, 1), (-1, 0, -1)]
            )

    def test_scale_ignores_tags_and_scales_only_preceding_geometry(self):
        m = wire_model(
            "GW 1 3 1 0 0 1 0 1 .001\nGW 2 3 2 0 0 2 0 1 .001\n"
            "SP 0 0 1 1 1 0 0 .01\nGS 2 2 2 4\nGW 3 3 3 0 0 3 0 1 .001\nGE"
        )
        self.assertEqual([w.b[0] for w in m.wires], [2, 4, 3])
        self.assertEqual([w.radius for w in m.wires], [0.002, 0.002, 0.001])
        self.assertEqual(m.patches[0].center, (2, 2, 2))
        self.assertEqual(m.patches[0].area, 0.04)
        for scale in (0, -1):
            with self.subTest(scale=scale), self.assertRaises(DeckError):
                wire_model(f"GW 1 3 0 0 0 0 0 1 .001\nGS 2 2 {scale}\nGE")

    def test_reject_invalid_or_ambiguous_transform_before_allocation(self):
        for op in ("GX 1 100", "GR 1 0", "GR 1 50000", "GM 1 -1", "GM 1 1 0 0 0 0 0 1 8"):
            with self.subTest(op=op), self.assertRaises(DeckError):
                wire_model(f"GW 1 5 0 0 0 0 0 1 .001\n{op}\nGE")


class WireJoining(unittest.TestCase):
    def test_overlapping_support_is_only_replaced_during_matrix_fill(self):
        for duplicate in ("0 0 0 .08 0 0", ".08 0 0 0 0 0"):
            plan = Plan(
                wire_model(
                    "GW 1 1 0 0 0 .08 0 0 .001\n"
                    f"GW 2 1 {duplicate} .001\n"
                    "GW 3 3 0 0 0 0 .24 0 .001\nGW 4 2 .08 0 0 .12 0 .12 .001\nGE"
                )
            )
            recovery = plan.basis(plan.geometry())
            matrix = plan.matrix_basis(recovery)
            # SBF's final match for a source is its end-2 contribution.
            # TBF retains both distinct entries for current reconstruction.
            for i in (0, 1):
                positions = {
                    int(side[i]): k for k, (j, side, _) in enumerate(plan.conn, 1) if j[i] == 1 - i
                }
                left, right = positions[-1], positions[1]
                self.assertNotEqual(recovery[left][1][i], recovery[right][1][i])
                for k in (1, 2, 3):
                    self.assertEqual(matrix[left][k][i], recovery[right][k][i])
                    self.assertEqual(matrix[right][k][i], recovery[right][k][i])

    def test_subdivision_repeats_within_each_rotated_cell(self):
        m = wire_model(
            "GW 1 7 .18 .13 .1 .18 .13 .6 .001\n"
            "SP 0 0 .18 .13 .1 90 0 .008\nSP 0 0 .42 .04 .1 38 24 .008\n"
            "SP 0 0 .18 .13 .6 90 0 .008\nGR 10 3\nGE"
        )
        self.assertEqual((m.cell_n, m.cell_patches, m.cell_unknowns, m.unknowns), (7, 9, 25, 75))
        self.assertEqual(
            m.patch_connections,
            ((1, -1, 1), (7, 1, 6), (8, -1, 10), (14, 1, 15), (15, -1, 19), (21, 1, 24)),
        )

    def test_interior_tap_and_crossing_need_actual_nodes(self):
        m = wire_model("GW 1 2 -1 0 0 1 0 0 .002\nGW 2 1 0 0 0 0 1 0 .002\nGE")
        self.assertEqual((m.n, endpoints(m)[1]), (3, ((1, -2, -3),)))
        for n, expected in ((1, ()), (2, ((1, -2, 3, -4),))):
            m = wire_model(f"GW 1 {n} -1 0 0 1 0 0 .002\nGW 2 {n} 0 -1 0 0 1 0 .002\nGE")
            self.assertEqual(endpoints(m)[1], expected)
            self.assertEqual(m.n, 2 * n)

    def test_offset_contacts_use_l1_and_each_segment_end_votes(self):
        for y, z, joined in ((0.001, 0, True), (0.00054, 0.00072, False), (0.001001, 0, False)):
            m = wire_model(f"GW 1 1 -1 0 0 0 0 0 .002\nGW 2 1 0 {y} {z} 1 {y} {z} .002\nGE")
            self.assertEqual(bool(endpoints(m)[0][0, 1]), joined)
        m = wire_model("GW 1 2 -1 0 0 1 0 0 .002\nGW 2 1 0 .0009 0 0 1 0 .002\nGE")
        self.assertEqual(m.n, 3)
        for p in (m.wires[0].b, m.wires[1].a, m.wires[2].a):
            np.testing.assert_allclose(p, (0, 0.0003, 0), atol=1e-15)

    def test_ge_one_precedes_wire_contact_at_ground(self):
        for ge, links in ((0, ((0, 2), (1, 0))), (-1, ((0, 2), (1, 0))), (1, ((0, 1), (2, 0)))):
            m = wire_model(f"GW 1 1 0 0 1 0 0 0 .002\nGW 2 1 0 0 0 1 0 1 .002\nGE {ge}", "GN 1\n")
            self.assertEqual(tuple((r[7], r[9]) for r in segment_rows(m)), links)

    def test_snap_moves_only_affected_segment(self):
        m = wire_model("GW 1 5 0 0 .0006 0 0 5.0006 .002\nGE 1", "GN 1\n")
        self.assertEqual(m.n, 5)
        np.testing.assert_allclose([r[3] for r in segment_rows(m)], [1.0006, 1, 1, 1, 1])
        self.assertEqual(endpoints(m)[0][0, -1], 1)

    def test_ground_tolerance_uses_stepped_length(self):
        for z, expected in (
            (0.00099999, 40.1320 + 23.6986j),
            (0.001, 54.7348 - 2567.85j),
            (0.00100001, 54.7348 - 2567.85j),
        ):
            deck = (
                f"CE\nGW 1 5 0 0 {z} 0 0 {5+z} .002\nGE 1\nGN 1\nFR 0 1 0 0 15\nEX 0 1 1\nXQ\nEN\n"
            )
            z0 = simulate(deck).results[0].impedances[0]
            self.assertAlmostEqual(z0, expected, delta=0.0051)

    def test_ek_is_decided_at_each_end(self):
        for radius, extended in ((0.001, True), (0.001000002, False)):
            m = wire_model(f"GW 1 3 0 0 0 0 0 1 .001\nGW 2 3 0 0 1 0 0 2 {radius}\nGE", "EK\n")
            flags = Plan(m).ek_ends
            self.assertEqual(bool(flags[1][2]), extended)
            self.assertEqual(bool(flags[-1][3]), extended)
            self.assertTrue(bool(flags[-1][2] and flags[1][3]))

    def test_reject_one_way_and_nontransitive_contacts(self):
        for name in ("short-first", "long-first"):
            case = next(c for c in joins.cases() if c.name == name)
            with self.assertRaisesRegex(Unsupported, "asymmetric segment connection"):
                geometry_case(case)
        with self.assertRaisesRegex(Unsupported, "non-transitive"):
            wire_model(
                "GW 1 1 -1 0 0 0 0 0 .001\nGW 2 1 0 .0008 0 1 0 0 .001\nGW 3 1 0 .0016 0 0 1 0 .001\nGE"
            )

    def test_tonna_only_connects_the_two_boom_ends(self):
        raw = (COMPAT / "models/free/funet-tonna.nec").read_bytes()
        run = simulate(raw)
        sol = run.results[0]
        m = sol.execution.model
        self.assertEqual((m.n, endpoints(m)[1]), (361, ((5, -6, -192), (186, -187, 361))))
        self.assertEqual(sol.execution.feeds, ((2, 15),))
        self.assertAlmostEqual(sol.impedances[0], 11.7143 - 16.3378j, delta=0.00008)
        self.assertEqual([len(r.observations[0].points) for r in run.results], [1, 1, 361, 361])
        if STUDY:
            ref = Path(STUDY) / "public/nec2dx/dx/funet-tonna"
            self.assertEqual((ref / "case.nec").read_bytes(), raw)
            score = compare((ref / "case.out").read_text("ascii"), run.listing)
            self.assertTrue(score.passed, score.note)

    @unittest.skipUnless(STUDY, "requires the 46 archived CONECT controls")
    def test_native_contact_controls(self):
        matched = solved = declined = 0
        for case in joins.cases():
            with self.subTest(case=case.name):
                ref = Path(STUDY) / "joins/runs" / case.name / "nec"
                self.assertEqual(case.deck(), (ref / "nec.stdin").read_bytes())
                raw = (ref / "nec.stdout").read_text("ascii")
                if case.error != "-" or case.name == "short-first":
                    with self.assertRaises(DeckError):
                        geometry_case(case)
                    declined += 1
                    continue
                program = geometry_case(case)
                cards = [c for c in program.cards if c.code in ("GW", "GX")]
                text = "\n".join(geometry_records(program.executions[0].model, cards, case.ge))
                self.assertIn(text, raw)
                matched += 1
                if case.drive:
                    score = compare(raw, simulate(case.deck(), dialect="fixed-bz").listing)
                    self.assertTrue(score.passed, score.note)
                    solved += 1
        self.assertEqual((matched, solved, declined), (39, 12, 7))
