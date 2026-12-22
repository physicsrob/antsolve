"""Perfect-ground identities for the integrated wire solver and its observations."""

import unittest

import numpy as np
import torch

from experiments.galerkin import flux
from experiments.solvers.replay import _SharedNEC2
from antsolve import Galerkin, parse_program
from antsolve.kernels import NEC2 as constants
from antsolve.solvers.deck import _conditions, _wires
from antsolve.solvers.integrals import assembly
from antsolve.solvers.problem import Sampling
from antsolve.system import program_grids

# Position, reflected position in the original order, cuts and driven interval.
HORIZONTAL = ("-.25 0 .17 .25 0 .17", "-.25 0 -.17 .25 0 -.17", 21, 11)
MONOPOLE = ("0 0 0 0 0 .25", "0 0 0 0 0 -.25", 11, 1)
REVERSED = ("0 0 .25 0 0 0", "0 0 -.25 0 0 0", 11, 11)
TILTED = ("0 0 0 .15 .05 .2", "0 0 0 .15 .05 -.2", 11, 1)
OBSERVE = """NE 0 3 1 1 .135 .11 0 .02 0 0
NH 0 3 1 1 .135 .11 0 .02 0 0
NE 0 4 1 1 .11 .035 .123 .02 0 0
NH 0 4 1 1 .11 .035 .123 .02 0 0
RP 0 5 4 0 0 0 20 60
EN
"""


def _decks(case):
    pos, image, n, feed = case
    base = f"CE\nGW 1 {n} {pos} .001\n"
    drive = f"FR 0 1 0 0 299.792458\nEX 0 1 {feed} 0 1 .7\n"
    pec = base + "GE 1\nGN 1\n" + drive + OBSERVE
    pair = base + f"GW 2 {n} {image} .001\nGE 0\n" + drive + f"EX 0 2 {feed} 0 -1 -.7\n" + OBSERVE
    return pec, pair


def _prepare(data, parts=1, *, table=None, dialect="free"):
    program = parse_program(data, dialect=dialect)
    event = program.executions[0]
    m = event.model
    sampling = Sampling.from_counts(tuple(w.n for w in m.wires), parts)
    system = Galerkin().prepare(
        _wires(m),
        sampling,
        torch.tensor(m.f * 1e6, dtype=torch.float64),
        conditions=_conditions(
            event, sampling, grids=program_grids(program, table), dialect=dialect
        ),
    )
    drives = tuple(
        sampling.voltage_on_segment(number, complex(v))
        for (_, number), (_, _, v) in zip(event.feeds, m.sources, strict=True)
    )
    return system, system.excite(drives)


def wire_matrix(plan, g, trial, order=12):
    """Isolate the installed wire operator from loads, drives and patches."""
    tested, mean = assembly.wire_map(plan, g, trial, order)
    return tested @ trial.flatten(0, 1), mean


def _power(response, order, hemisphere):
    u, w = np.polynomial.legendre.leggauss(order)
    if hemisphere:
        u, w = (u + 1) / 2, w / 2
    phi = np.arange(2 * order) * np.pi / order
    theta, phi = np.broadcast_arrays(np.arccos(u[:, None]), phi)
    et, ep = response.far_field(torch.from_numpy(theta.flatten()), torch.from_numpy(phi.flatten()))
    density = (et.abs().square() + ep.abs().square()) / (2 * constants.eta)
    return (w @ density.numpy().reshape(order, -1).sum(-1)) * np.pi / order


class PerfectGround(unittest.TestCase):
    def test_open_ends_cancel_in_any_observation_batch(self):
        # These are two explicit, oppositely driven wires in free space.
        # Neither projection knows about a ground plane. The last interval
        # on each arm has a large cosine coefficient at the open rim.
        _, response = _prepare(_decks(MONOPOLE)[1])
        points = np.array([[0.135 + 0.02 * i, 0.11, 0] for i in range(17)])
        for n in (1, 3, 5, 17):
            with self.subTest(batch=n):
                electric = response.near_field(points[:n], "E")
                magnetic = response.near_field(points[:n], "H")
                np.testing.assert_allclose(electric[:, :2], 0, rtol=0, atol=1e-12)
                np.testing.assert_allclose(magnetic[:, 2], 0, rtol=0, atol=1e-12)
                self.assertGreater(np.linalg.norm(electric[:, 2]), 1)
                self.assertGreater(np.linalg.norm(magnetic[:, :2]), 1e-3)

    def test_retains_direct_magnetic_field_on_tilted_image_axis(self):
        # The point is beyond one end of the image. Its magnetic field
        # vanishes there, while the upper wire still contributes.
        ground, pair = (_prepare(data)[1] for data in _decks(TILTED))
        site = [[-0.15, -0.05, 0.2]]
        expected = pair.near_field(site, "H")
        self.assertGreater(np.linalg.norm(expected), 1e-4)
        np.testing.assert_allclose(ground.near_field(site, "H"), expected, rtol=1e-9, atol=1e-13)

    def test_feed_and_tip_fields_match_an_independent_dyadic_integral(self):
        _, response = _prepare(_decks(MONOPOLE)[1])
        z = np.array([0.0, 0.0001, 0.08, 0.2441, 0.2493, 0.25, 0.2507, 0.2512, 0.26])
        points = np.column_stack([np.full_like(z, 0.00101), np.zeros_like(z), z])
        expected = flux.project(response._geometry, [response._abc], points, order=26)
        for kind, reference in zip(("E", "H"), expected, strict=True):
            actual = response.near_field(points, kind)
            error = np.linalg.norm(actual - reference[:, 0], axis=1)
            self.assertTrue(np.all(error < 1e-10 * np.linalg.norm(reference[:, 0], axis=1)))

    def test_explicit_mirror_pair_with_and_without_plane_contacts(self):
        for case in (HORIZONTAL, MONOPOLE, REVERSED, TILTED):
            _, _, n, _ = case
            for parts in (1, 2):
                with self.subTest(wire=case[0], parts=parts):
                    ground, pair = (
                        Galerkin().simulate(d, subdivisions=parts) for d in _decks(case)
                    )
                    single, full = (run.results[0].solution for run in (ground, pair))
                    self.assertAlmostEqual(full.accepted, 2 * single.accepted, delta=1e-12)
                    self.assertAlmostEqual(
                        full.ports[0].impedance, single.ports[0].impedance, delta=1e-8
                    )
                    for key in ("currents", "charge"):
                        values = getattr(single, key)
                        expected = getattr(full, key)
                        tol = 1e-12 if key == "currents" else 1e-20
                        np.testing.assert_allclose(values, expected[:n], rtol=1e-9, atol=tol)
                        np.testing.assert_allclose(-values, expected[n:], rtol=1e-9, atol=tol)

                    def observations(run):
                        return [o for r in run.results for o in r.observations]

                    samples = observations(ground)
                    self.assertEqual([o.grid.kind for o in samples], ["NE", "NH", "NE", "NH", "RP"])
                    # The ground plane must have zero tangential E and normal H.
                    np.testing.assert_allclose(samples[0].values[:, :2], 0, atol=1e-12)
                    np.testing.assert_allclose(samples[1].values[:, 2], 0, atol=1e-12)
                    self.assertGreater(np.linalg.norm(samples[0].values[:, 2]), 1e-3)
                    self.assertGreater(np.linalg.norm(samples[1].values[:, :2]), 1e-4)
                    for a, b in zip(samples, observations(pair), strict=True):
                        np.testing.assert_array_equal(a.points, b.points)
                        np.testing.assert_allclose(a.values, b.values, rtol=1e-9, atol=1e-11)

    def test_upper_hemisphere_power_equals_half_the_free_space_pair(self):
        for case in (HORIZONTAL, MONOPOLE, TILTED):
            ground, pair = (_prepare(d)[1] for d in _decks(case))
            accepted = 0.5 * ((1 + 0.7j) * ground.port_currents_a[0].conj()).real.item()
            for order in (12, 24):
                upper = _power(ground, order, True)
                sphere = _power(pair, order, False)
                self.assertAlmostEqual(2 * upper, sphere, delta=1e-12)
                self.assertAlmostEqual(upper / accepted, 1, delta=2e-4)

    def test_switch_off_respects_ge_independently_of_electrical_ground(self):
        deck, _ = _decks(HORIZONTAL)
        base = deck.split("NE ")[0]
        switched = base + "XQ\nGN -1\nXQ\nEN\n"
        first, last = Galerkin().simulate(switched).results
        alone = Galerkin().simulate(base.replace("GN 1\n", "") + "XQ\nEN\n").results[0]
        self.assertGreater(abs(first.impedances[0] - last.impedances[0]), 1.0)
        np.testing.assert_allclose(
            last.solution.currents, alone.solution.currents, rtol=1e-10, atol=1e-14
        )

    def test_pattern_clips_to_the_upper_hemisphere(self):
        base = _decks(HORIZONTAL)[0].split("NE ")[0]
        for ground in ("GN 1", "GN 0 0 0 0 13 .005"):
            deck = base.replace("GN 1", ground) + "RP 0 7 1 0 0 0 30 0\nEN\n"
            (observation,) = Galerkin().simulate(deck).results[0].observations
            np.testing.assert_array_equal(observation.points[:, 0], [0, 30, 60, 90])
            self.assertTrue(np.isfinite(observation.values).all())

    def test_ge_contact_and_electrical_ground_are_independent(self):
        base = _decks(MONOPOLE)[0].split("NE ")[0]
        pec, off = Galerkin().simulate(base + "XQ\nGN -1\nXQ\nEN\n").results
        only = Galerkin().simulate(base.replace("GN 1\n", "") + "XQ\nEN\n").results[0]
        opened = (
            Galerkin()
            .simulate(base.replace("GN 1\n", "").replace("GE 1", "GE") + "XQ\nEN\n")
            .results[0]
        )
        np.testing.assert_allclose(off.solution.currents, only.solution.currents, rtol=1e-11)
        self.assertGreater(abs(off.impedances[0] - opened.impedances[0]), 1.0)
        self.assertGreater(abs(off.impedances[0] - pec.impedances[0]), 1.0)

    def test_nec2_unity_permittivity_without_conduction_has_no_gn0_image(self):
        base = _decks(HORIZONTAL)[0].split("NE ")[0]
        data = base.replace("GN 1", "GN 0 0 0 0 1 0") + "XQ\nGN -1\nXQ\nEN\n"
        for solver in (Galerkin(), _SharedNEC2()):
            unity, free = solver.simulate(data).results
            self.assertEqual(unity.execution.model.ground, 0)
            np.testing.assert_allclose(
                unity.solution.currents, free.solution.currents, rtol=1e-10, atol=1e-14
            )
