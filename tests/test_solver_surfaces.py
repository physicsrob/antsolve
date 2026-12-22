"""Drive and measure public patch, wire/patch and attached-face examples."""

import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

import antsolve
from compatibility import patch_join
from compatibility.surface_reports import read_report
from experiments.solvers.replay import _SharedNEC2, _untimed
from antsolve import NEC2, Galerkin
from antsolve.kernels import Plan
from tests.test_mixed import example
from tests.test_solver_circuits import MIXED, PARTS
from tests.test_solver_ground import _prepare
from tests.test_solver_surface_contact import SEPARATED

PUBLIC = Path(__file__).resolve().parents[1] / "compatibility" / "models" / "free"
TOP = """CE
GW 1 7 -.3 .1 .31 .31 -.08 .47 .002
SP 0 1 -.1 -.1 .1 .1 -.1 .1
SC 0 1 .1 .1 .1
"""
IMAGE = """GW 2 7 -.3 .1 -.31 .31 -.08 -.47 .002
SP 0 1 -.1 -.1 -.1 -.1 .1 -.1
SC 0 1 .1 .1 -.1
"""
DRIVE = "FR 0 1 0 0 120\nEX 0 1 4 0 1\n"
OBSERVE = """NE 0 3 1 1 -.16 .1 .23 .04 0 0
NH 0 3 1 1 -.16 .1 .23 .04 0 0
RP 0 3 2 0 10 20 30 110
EN
"""


def _cube(name, parts=1):
    """Same voltage width on explicit equal cuts, expressed as ordinary decks."""
    text = patch_join.deck(name, True).decode()
    rows = [line for line in text.splitlines() if not line.startswith(("EX", "XQ", "EN"))]
    rows = [line.replace("GW  1    7 ", f"GW 1 {7*parts} ") for line in rows]
    rows += [f"EX 0 1 {3*parts+1+i} 0 {1/parts}" for i in range(parts)]
    rows += [
        "NE 0 3 1 1 .4 .2 1.3 1 0 0",
        "NH 0 3 1 1 .4 .2 1.3 1 0 0",
        "RP 0 3 2 0 10 20 30 110",
        "EN",
    ]
    return "\n".join(rows) + "\n"


def _fields(a, b, rtol=1e-9, atol=1e-12):
    for x, y in zip(a.results, b.results, strict=True):
        for u, v in zip(x.observations, y.observations, strict=True):
            np.testing.assert_array_equal(u.points, v.points)
            np.testing.assert_allclose(u.values, v.values, rtol=rtol, atol=atol)


class SurfacePrograms(unittest.TestCase):
    def test_perfect_ground_matches_two_wires_and_opposite_face_normals(self):
        for solver in (_SharedNEC2(), Galerkin()):
            a = solver.simulate(TOP + "GE 1\nGN 1\n" + DRIVE + OBSERVE)
            b = solver.simulate(TOP + IMAGE + "GE\n" + DRIVE + "EX 0 2 4 0 -1\n" + OBSERVE)
            upper, pair = a.results[0].solution, b.results[0].solution
            np.testing.assert_allclose(upper.currents, pair.currents[:7], rtol=1e-9, atol=1e-12)
            np.testing.assert_allclose(
                upper.patch_currents[0], pair.patch_currents[0], rtol=1e-9, atol=1e-12
            )
            np.testing.assert_allclose(
                upper.patch_currents[0], -pair.patch_currents[1], rtol=1e-9, atol=1e-12
            )
            self.assertAlmostEqual(pair.accepted, 2 * upper.accepted, delta=1e-12)
            _fields(a, b)

    def test_sommerfeld_curl_uses_both_field_contributions(self):
        body = TOP + "GE 1\nGN 2 0 0 0 13 .005\n" + DRIVE + OBSERVE
        _fields(antsolve.compat.simulate(body), _SharedNEC2().simulate(body))
        system, response = _prepare(body)
        sites = np.array([[-0.16, 0.1, 0.23], [-0.12, 0.1, 0.23], [-0.08, 0.1, 0.23]])
        samples = []
        for step in np.eye(3) * (0.001 * system.geometry.wavelength.item()):
            plus = response.near_field(sites + step, "E")
            minus = response.near_field(sites - step, "E")
            samples.append((plus - minus) / 0.002)
        x, y, z = samples
        curl = np.column_stack((y[:, 2] - z[:, 1], z[:, 0] - x[:, 2], x[:, 1] - y[:, 0]))
        np.testing.assert_allclose(
            response.near_field(sites, "H"), 4.2246e-4j * curl, rtol=1e-9, atol=1e-12
        )

    def test_delaware_examples_and_both_guide_geometries(self):
        data = {str(i): example(i) for i in range(1, 11)}
        for name in ("guide06", "guide09"):
            data[name] = (PUBLIC / f"{name}.nec").read_bytes()
        for name, body in data.items():
            with self.subTest(case=name):
                original = antsolve.compat.simulate(body)
                shared = _SharedNEC2().simulate(body)
                _fields(original, shared)
                if name.isnumeric():
                    self.assertEqual(_untimed(shared.listing), _untimed(original.listing))
                with patch.object(
                    Plan, "assemble", side_effect=AssertionError("used wire collocation")
                ):
                    study = Galerkin().simulate(body)
                patch_tables = [
                    len(t.rows)
                    for t in read_report(study.listing).tables
                    if t.kind == "patch_current"
                ]
                self.assertEqual(
                    patch_tables,
                    [
                        len(r.execution.model.patches)
                        for r in study.results
                        if r.execution.new_solution
                    ],
                )
                for actual, ref in zip(study.results, original.results, strict=True):
                    self.assertEqual(actual.solver, "default")
                    xyz = actual.solution.patch_currents
                    self.assertEqual(xyz.shape, ref.solution.patch_currents.shape)
                    self.assertFalse(xyz.flags.writeable)
                    self.assertGreater(np.linalg.norm(xyz), 0)
                    normal = np.array([p.normal for p in ref.execution.model.patches])
                    np.testing.assert_allclose((xyz * normal).sum(1), 0, atol=1e-14)
                    if not ref.execution.model.n:
                        np.testing.assert_allclose(
                            xyz, ref.solution.patch_currents, rtol=1e-11, atol=1e-14
                        )
                        self.assertIsNone(actual.solution.accepted)
                        self.assertEqual(actual.solution.currents.shape, (0,))
                    else:
                        self.assertTrue(np.isfinite(actual.impedances).all())
                if not original.results[0].execution.model.n:
                    _fields(original, study)
                if name == "guide06":
                    self.assertEqual(len(study.results[-1].coupling), 1)

    def test_swapped_drives_and_incidence_reuse_the_operator(self):
        body = SEPARATED.replace(
            "XQ\nEN", "XQ\nEX 3 2 1 0 50 25 10 5 0 .4\nRP 0 2 1 0 30 10 20\nEX 0 1 4 0 0 2\nXQ\nEN"
        )
        for solver in (_SharedNEC2(), Galerkin()):
            with patch.object(type(solver), "prepare", wraps=solver.prepare) as prepare:
                a, b, c, d = solver.simulate(body).results
                self.assertEqual(prepare.call_count, 1)
            self.assertIsNone(b.solution.accepted)
            self.assertGreater(np.linalg.norm(b.solution.currents), 0)
            self.assertGreater(
                np.linalg.norm(b.solution.patch_currents - c.solution.patch_currents), 1e-7
            )
            np.testing.assert_allclose(
                d.solution.patch_currents, 2j * a.solution.patch_currents, rtol=1e-10, atol=1e-14
            )

    def test_attachments_orientation_internal_cuts_and_visibility(self):
        for name in patch_join.CASES:
            data = patch_join.deck(name, True)
            original = antsolve.compat.simulate(data, dialect="fixed-bz")
            shared = _SharedNEC2().simulate(data, dialect="fixed-bz")
            self.assertEqual(_untimed(shared.listing), _untimed(original.listing))
        for solver in (NEC2(), Galerkin()):
            for name in ("up", "down"):
                actual = solver.simulate(_cube(name), subdivisions=2)
                explicit = solver.simulate(_cube(name, 2))
                a, b = actual.results[0].solution, explicit.results[0].solution
                self.assertEqual(len(a.currents), 7)
                expected = np.mean([p.current for p in b.ports])
                self.assertAlmostEqual(a.ports[0].current, expected, delta=1e-10)
                np.testing.assert_allclose(
                    a.patch_currents, b.patch_currents, rtol=1e-9, atol=1e-14
                )
                _fields(actual, explicit)
        up = Galerkin().simulate(_cube("up")).results[0].solution
        down = Galerkin().simulate(_cube("down")).results[0].solution
        np.testing.assert_allclose(up.patch_currents, -down.patch_currents, rtol=1e-9, atol=1e-13)
        np.testing.assert_allclose(up.currents, down.currents[::-1], rtol=1e-9, atol=1e-13)
        system, _ = _prepare(_cube("down"), (3, 1, 1, 2, 1, 1, 3))
        self.assertEqual(system.plan.m.patch_connections, ((16, 1, 2),))

    def test_contact_remains_fixed_across_repeated_subdivision(self):
        joined = patch_join.deck("up", True)
        z = [
            Galerkin().simulate(joined, subdivisions=k).results[0].impedances[0]
            for k in (1, 2, 4, 8)
        ]
        self.assertAlmostEqual(z[0], 298.81458 + 480.44042j, delta=1e-4)
        changes = np.abs(np.diff(z))
        self.assertTrue((np.diff(changes) < 0).all())
        self.assertLess(changes[-1], 2)

    def test_uniform_scaling_of_length_frequency_and_source_work(self):
        first = _cube("up")
        second = first.replace("GE\n", "GS 0 0 2\nGE\n").replace("14.99", "7.495")
        for mode in ("NE", "NH"):
            second = second.replace(
                f"{mode} 0 3 1 1 .4 .2 1.3 1 0 0", f"{mode} 0 3 1 1 .8 .4 2.6 2 0 0"
            )
        a, b = [Galerkin().simulate(x) for x in (first, second)]
        left, right = a.results[0].solution, b.results[0].solution
        np.testing.assert_allclose(left.currents, right.currents, rtol=1e-10, atol=1e-13)
        np.testing.assert_allclose(
            left.patch_currents, 2 * right.patch_currents, rtol=1e-10, atol=1e-13
        )
        self.assertAlmostEqual(left.accepted, right.accepted, delta=1e-12)
        for r, s, factor in zip(a.results, b.results, (2, 2, 1), strict=True):
            np.testing.assert_allclose(
                r.observations[0].values, factor * s.observations[0].values, rtol=1e-9, atol=1e-12
            )

    def test_network_columns_retain_patch_currents_and_fields(self):
        # Feed the same wires first through NT/TL, then explicitly drive
        # every extra terminal at the voltage obtained from the network.
        body = MIXED.replace("GE 0", "SP 0 1 -.1 .4 -.1 .1 .4 -.1\nSC 0 1 .1 .4 .1\nGE 0").replace(
            "1 6 10", "1 6 0"
        )
        _fields(antsolve.compat.simulate(body), _SharedNEC2().simulate(body))
        for solver in (NEC2(), Galerkin()):
            actual = solver.simulate(body, subdivisions=PARTS)
            solution = actual.results[0].solution
            floating = [
                p
                for p in solution.terminals
                if p.segment not in {x.segment for x in solution.ports}
            ]
            manual = [line for line in body.splitlines() if not line.startswith(("NT", "TL"))]
            where = next(i for i, s in enumerate(manual) if s.startswith("RP"))
            manual[where:where] = [
                f"EX 0 0 {p.segment} 0 {p.voltage.real} {p.voltage.imag}" for p in floating
            ]
            expected = solver.simulate("\n".join(manual) + "\n", subdivisions=PARTS)
            _fields(actual, expected)
            np.testing.assert_allclose(
                solution.patch_currents,
                expected.results[0].solution.patch_currents,
                rtol=1e-9,
                atol=1e-14,
            )
