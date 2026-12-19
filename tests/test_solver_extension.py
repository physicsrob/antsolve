"""Exercise Schur continuation separately from the WG/GF file format."""

import unittest
from dataclasses import replace
from types import SimpleNamespace
from unittest.mock import Mock, patch

import numpy as np
import torch

from compatibility import patch_join
from necneo import NEC2, Galerkin, Model, Wire, parse_program
from necneo.design.physical import PerfectGround
from necneo.kernels import Plan, mixed
from necneo.kernels.extension import Dense
from necneo.solvers.deck import _wires
from necneo.solvers.extension import Reuse
from necneo.solvers.problem import Conditions, Sampling


class ReceivingPanels(unittest.TestCase):
    # On close, offset wires a moved panel can change the tested field
    # appreciably. A well-separated pair can hide a stale quadrature rule.
    pair = """CE
GW 1 7 -.245 0 .4 .245 0 .4 .000035
GW 2 7 -.21875 .00035 .4 .27125 .00035 .4 .000035
"""

    def compare(self, saved, addition, controls, *, parts=1, integration="field"):
        drive = "EX 0 1 4 0 1\nXQ\nEN\n"
        write = saved + "GE\n" + controls + "WG\nNX\nCE\nGF\n"
        solver = Galerkin(integration=integration)
        with patch("torch.linalg.lu_factor", wraps=torch.linalg.lu_factor) as lu:
            via = solver.simulate(write + addition + "GE\n" + drive, subdivisions=parts)
        direct = solver.simulate(saved + addition + "GE\n" + controls + drive, subdivisions=parts)
        a, b = via.results[0], direct.results[0]
        np.testing.assert_allclose(a.impedances, b.impedances, rtol=2e-9)
        np.testing.assert_allclose(a.solution.currents, b.solution.currents, rtol=2e-8, atol=1e-13)
        return a, b, [len(c.args[0]) for c in lu.call_args_list]

    def test_new_slender_wire_changes_the_common_panel_count(self):
        controls = "FR 0 1 0 0 299.8\n"
        for radius, size in ((".001", 3), (".000001", 17)):
            addition = f"GW 3 3 .5 0 .4 .64 0 .4 {radius}\n"
            for integration in ("field", "edges"):
                with self.subTest(radius=radius, integration=integration):
                    _, _, calls = self.compare(
                        self.pair, addition, controls, integration=integration
                    )
                    # Pairwise quadrature keeps the old wire factors even
                    # when the common field grid would change everywhere.
                    self.assertEqual(calls, [14, size if integration == "field" else 3])

    def test_new_branch_crossings_on_saved_receivers(self):
        for controls, addition in (
            ("KH 0 0 0 0 .75", "GW 3 3 .67 0 .38 .67 0 .42 .0001"),
            ("EK", "GW 3 3 -.08 .49 .4 -.08 .59 .4 .002"),
            ("GN 0 32 0 0 13 .005 .25 .0005", "GW 3 3 -.42 -.03 .4 -.42 .03 .4 .0001"),
            ("GN 2 0 0 0 13 .005", "GW 3 3 -.522 -.03 .4 -.522 .03 .4 .0001"),
        ):
            for integration in ("field", "edges"):
                with self.subTest(controls=controls, integration=integration):
                    _, _, calls = self.compare(
                        self.pair,
                        addition + "\n",
                        f"FR 0 1 0 0 299.8\n{controls}\n",
                        integration=integration,
                    )
                    if integration == "edges":
                        self.assertEqual(calls, [14, 3])
                    elif controls.startswith("KH"):
                        # The KH crossing affects one receiver on each wire.
                        # Each supports three tests and three sources.
                        self.assertEqual(calls, [14, 3 + 2 * 6])

    def test_common_panel_change_with_saved_patches_and_new_contact(self):
        saved = "CE\nGW 1 7 3 0 2 3 0 9 .02\n" + "\n".join(patch_join.cube()) + "\n"
        added = "GW 2 7 0 0 1 0 0 8 .0007\n"
        for integration in ("field", "edges"):
            a, b, calls = self.compare(
                saved, added, patch_join.FR + "\n", parts=2, integration=integration
            )
            # The suppressed parent face contributes no current or unknowns.
            self.assertEqual(calls, [14 + 2 * 6, 28 + 2 * 9])
            np.testing.assert_array_equal(a.solution.patch_currents[1], 0)
            previous = {
                face.center: value
                for face, value in zip(
                    a.execution.model.patches, a.solution.patch_currents, strict=True
                )
            }
            for face, value in zip(
                b.execution.model.patches, b.solution.patch_currents, strict=True
            ):
                np.testing.assert_allclose(previous[face.center], value, atol=2e-11)


def _prepare(method, model, parts):
    sampling = Sampling.from_counts(tuple(w.n for w in model.wires), parts)
    return method.prepare(
        _wires(model),
        sampling,
        model.f * 1e6,
        conditions=Conditions(
            extended_kernel=model.ek,
            plane_connections=model.ge == 1,
            ground=PerfectGround() if model.ground == 1 else None,
        ),
    )


def _save(old, parts, matrix):
    return SimpleNamespace(model=old, parts=parts, solve=Mock(wraps=Dense.factor(matrix).solve))


def _drives(n):
    return torch.randn((n, 4), dtype=torch.complex128, generator=torch.Generator().manual_seed(32))


def _mixed_matrix(model):
    plan = Plan(replace(model, patches=(), sources=()))
    g = plan.geometry()
    basis = plan.basis(g)
    a = plan.assemble(g, basis) if model.n else g.center.new_empty((0, 0), dtype=torch.complex128)
    p = mixed.PatchGeometry.from_model(model.patches, g.wavelength, plan.alg)
    return plan, mixed.assemble(plan, g, basis, a, p)


class Extension(unittest.TestCase):
    def check_wire(self, old, new, parts, expected_border=None):
        for method in (NEC2(), Galerkin(), Galerkin(integration="edges")):
            with self.subTest(method=method.name):
                previous = _prepare(method, old, parts[: old.n])
                full = _prepare(method, new, parts)
                saved = _save(old, previous.sampling.parts, previous._assemble())
                reuse = Reuse(saved, new)
                self.assertFalse(reuse.unchanged)
                matrix = reuse.assemble(full)
                n = len(matrix)
                with patch("torch.linalg.lu_factor", wraps=torch.linalg.lu_factor) as lu:
                    factors = reuse.factor(full, matrix)
                    lu.assert_called_once()
                    k = len(lu.call_args.args[0])
                    self.assertLess(k, n)
                    if expected_border:
                        self.assertEqual(k, expected_border[full.integrated])
                rhs = _drives(n)
                expected = torch.linalg.solve(matrix, rhs)
                for b, x in [(rhs, expected), (rhs[:, 1], expected[:, 1])]:
                    actual = factors.solve(b)
                    torch.testing.assert_close(actual, x, rtol=2e-9, atol=1e-11)
                self.assertEqual(
                    [tuple(c.args[0].shape) for c in saved.solve.call_args_list],
                    [(previous.plan.n, j) for j in (k, 4, 1)],
                )
                with self.assertRaises(ValueError):
                    factors.solve(rhs[:-1])

    def test_join_adds_one_changed_child_and_integrated_test(self):
        old = Model((Wire(1, 9, (0, 0, -0.25), (0, 0, 0.25), 0.001),), (), 299.8)
        bend = Wire(2, 3, (0, 0, 0.25), (0.15, 0, 0.25), 0.001)
        new = replace(old, wires=old.wires + (bend,))
        parts = (1, 2, 1, 2, 3, 1, 1, 2, 3, 1, 2, 1)
        disconnected = replace(bend, a=(0.02, 0, 0.25))
        self.check_wire(old, replace(old, wires=old.wires + (disconnected,)), parts, (4, 4))
        # Four new children. Only the last child of interval 9 is rewired.
        self.check_wire(old, new, parts, (5, 6))
        # Under EK the penultimate basis also radiates from the bend.
        self.check_wire(replace(old, ek=True), replace(new, ek=True), parts, (6, 8))

    def test_branch_at_a_moved_old_vertex(self):
        deck = """CE dipole
GW 1 10 0 0 -.25 0 0 .25 .001
GE
WG
NX
CE attach within GE tolerance
GF
GW 2 3 .00003 0 0 .15 0 0 .001
GE
EX 0 2 2 0 1
XQ
EN
"""
        old, new = (e.model for e in parse_program(deck).executions)
        self.assertNotEqual(new.wires[1].b[0], 0)
        self.check_wire(old, new, (2,) * new.n)

    def test_ge_reconnects_existing_wire_without_adding_unknowns(self):
        open_end = Model((Wire(1, 9, (0, 0, 0), (0, 0, 0.25), 0.001),), (), 299.8, ground=1, ge=0)
        grounded = replace(open_end, ge=1)
        for a, b in [(open_end, grounded), (grounded, open_end)]:
            self.check_wire(a, b, (2,) * a.n, (1, 2))

    def test_changed_drives_only_reuse_and_incompatible_cuts_fail(self):
        old = Model((Wire(1, 7, (0, 0, 0), (0, 0, 0.25), 0.001),), (), 299.8)
        full = _prepare(Galerkin(), old, (2,) * old.n)
        matrix = full._assemble()
        saved = _save(old, full.sampling.parts, matrix)
        reuse = Reuse(saved, replace(old, sources=((1, 2, 1j),)))
        self.assertTrue(reuse.unchanged)
        self.assertIs(reuse.factor(full, matrix), saved)
        saved.solve.assert_not_called()
        with self.assertRaisesRegex(ValueError, "extended kernel"):
            Reuse(saved, replace(old, ek=True))
        saved.parts = (1,) * old.n
        with self.assertRaisesRegex(ValueError, "subdivisions"):
            Reuse(saved, old).factor(full, matrix)

    def test_cube_skips_deleted_tangents_and_reorders_surviving_faces(self):
        # The existing cube has no wires. GF inserts a wire before its
        # patches, deletes face 2 and appends four child faces.
        data = patch_join.WRITER.removesuffix(b"EN\n") + b"NX\n" + patch_join.deck("down")
        old, new = (e.model for e in parse_program(data).executions)
        self.assertEqual(new.suppressed_patches, (2,))

        saved = _save(old, (), _mixed_matrix(old)[1])
        plan, matrix = _mixed_matrix(new)
        full = SimpleNamespace(
            plan=plan, sampling=Sampling.from_counts((new.n,), 1), integrated=False
        )
        factor = Reuse(saved, new).factor(full, matrix)
        rhs = _drives(len(matrix))
        active = [i for i in range(len(matrix)) if i not in (new.n + 2, new.n + 3)]
        expected = torch.zeros_like(rhs)
        expected[active] = torch.linalg.solve(matrix[active][:, active], rhs[active])
        torch.testing.assert_close(factor.solve(rhs), expected, rtol=2e-10, atol=2e-11)

    def test_first_child_of_existing_wire_touches_new_cube(self):
        cards = [
            "GW 1 7 0 0 1 0 0 8 .02",
            "GE",
            patch_join.FR,
            "WG",
            "NX",
            "CE attach cube",
            "GF",
            *patch_join.cube(),
            "GE",
            "EX 0 1 4 0 1",
            "XQ",
        ]
        old, new = (e.model for e in parse_program(patch_join.encode(cards)).executions)
        self.assertEqual(new.patch_connections, ((1, -1, 2),))
        previous = _prepare(NEC2(), old, (2,) * old.n)
        saved = _save(old, previous.sampling.parts, previous._assemble())
        # The first child stays at ID 1 when its parent is cut in two.
        plan, matrix = _mixed_matrix(replace(new, wires=previous.plan.m.wires))
        full = SimpleNamespace(plan=plan, sampling=previous.sampling, integrated=False)
        factor = Reuse(saved, new).factor(full, matrix)
        rhs = _drives(len(matrix))
        expected = torch.linalg.solve(matrix, rhs)
        torch.testing.assert_close(factor.solve(rhs), expected, rtol=2e-10, atol=2e-11)
