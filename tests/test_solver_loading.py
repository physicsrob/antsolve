"""Load attachment, reuse and differentiation through the shared wire interface."""

from fractions import Fraction
import unittest
from unittest.mock import patch
import warnings

import numpy as np
import torch

from experiments.solvers import Galerkin, NEC2
from experiments.solvers.problem import Conditions, Sampling, Series, Voltage, Wires
from experiments.solvers.replay import _SharedNEC2, _untimed
from necneo.kernels import NEC2 as profile
from tests.test_solver_loads import F0, LOADED, UNEQUAL, V, Z

SPLIT = """CE repeated tags
GW 1 7 0 0 -.25 0 0 -.08 .001
GW 2 7 0 0 -.08 0 0 .08 .001
GW 1 7 0 0 .08 0 0 .25 .001
GE
FR 0 1 0 0 299.792458
"""
FEED = "EX 0 0 11 0 -.8 .6\nXQ\nEN\n"
PAIR = "CE\nGW 1 7 .125 0 -.25 .125 0 .25 .001\n"
SYMMETRY = PAIR + "GX 10 100\nGE 0\n"
EXPLICIT = PAIR + "GW 11 7 -.125 0 -.25 -.125 0 .25 .001\nGE 0\n"
SECOND = "EX 0 11 4 0 1\nXQ\nEN\n"


def _same(first, second):
    np.testing.assert_allclose(first.impedances, second.impedances, rtol=1e-9)
    a, b = first.solution, second.solution
    np.testing.assert_allclose(a.currents, b.currents, rtol=1e-9, atol=1e-13)
    np.testing.assert_allclose([a.loss, a.accepted], [b.loss, b.accepted], rtol=1e-9)


class LoadAddresses(unittest.TestCase):
    def test_repeated_tags_ranges_overlap_and_reversed_order(self):
        cards = "LD 0 1 6 9 12 5e-9\nLD 0 0 6 7 8 2e-9\nLD 0 2 0 0 .5\n"
        # Tag 1 occurs on segments 1..7 and 15..21. Its ordinal range
        # 6..9 reaches 6, 7, 15 and 16. The second card uses absolute indices.
        combined = "LD 0 0 6 7 20 7e-9\nLD 0 0 8 14 .5\nLD 0 0 15 16 12 5e-9\n"
        for solver in (NEC2(), _SharedNEC2(), Galerkin()):
            for cuts in (1, UNEQUAL):
                with self.subTest(method=type(solver).__name__, cuts=cuts):

                    def run(loads):
                        return solver.simulate(SPLIT + loads + FEED, subdivisions=cuts).results[0]

                    a = run(cards)
                    b = run(combined)
                    c = run("".join(reversed(cards.splitlines(keepends=True))))
                    _same(a, b)
                    _same(a, c)
                    self.assertTrue(a.solution.multiply_loaded)
                    self.assertFalse(b.solution.multiply_loaded)
                    self.assertTrue(c.solution.multiply_loaded)
                    self.assertFalse(run("LD 0 0 7 7 0\n" + combined).solution.multiply_loaded)
                    self.assertTrue(run(combined + "LD 0 0 7 7 0\n").solution.multiply_loaded)

        historical = NEC2().simulate(SPLIT + cards + FEED)
        shared = _SharedNEC2().simulate(SPLIT + cards + FEED)
        self.assertEqual(_untimed(historical.listing), _untimed(shared.listing))
        _same(historical.results[0], shared.results[0])

    def test_symmetry_copies_impedance_after_overlap_warning(self):
        primary = "LD 0 1 4 4 25\n"
        copy = "LD 0 11 4 4 25\n"
        ignored = "LD 0 11 4 4 8\nLD 0 11 4 4 6\n"
        for solver in (NEC2(), _SharedNEC2(), Galerkin()):
            for cuts in (1, 2):
                with self.subTest(method=type(solver).__name__, cuts=cuts):

                    def run(body):
                        return solver.simulate(body + SECOND, subdivisions=cuts).results[0]

                    _same(run(SYMMETRY + primary), run(EXPLICIT + primary + copy))
                    # An overlapping pair in a non-primary cell triggers a
                    # warning but the unloaded primary cell is still copied.
                    with warnings.catch_warnings():
                        warnings.simplefilter("error", UserWarning)
                        result = run(SYMMETRY + ignored)
                        stacked = run(SYMMETRY + primary + "LD 0 1 4 4 8\n")
                    _same(result, run(EXPLICIT))
                    self.assertTrue(result.solution.multiply_loaded)
                    _same(stacked, run(SYMMETRY + "LD 0 1 4 4 33\n"))
                    self.assertTrue(stacked.solution.multiply_loaded)

    def test_loaded_dipole_power_from_independent_far_field_integrals(self):
        # The vertical wire is axially symmetric. Integrate in cos(theta)
        # with 12 and 24 independent RP grids and a 2 pi azimuth factor.
        points, weights = [], []
        for order in (12, 24):
            u, w = np.polynomial.legendre.leggauss(order)
            points.extend(np.arccos(u) / profile.radians_per_degree)
            weights.append(w)
        pattern = "".join(f"RP 0 1 1 0 {theta:.17g} 0 0 0\n" for theta in points)
        text = LOADED.split("RP ")[0] + pattern + "EN\n"

        # These are observed discrepancies. A correct circuit alone cannot
        # guarantee a power-conserving discretization of the whole antenna.
        for solver, ratios in (
            (_SharedNEC2(), (0.9993004, 0.9998337, 1.0497055)),
            (Galerkin(), (1.0000071, 1.0000071, 1.0000071)),
        ):
            for cuts, expected in zip((1, 2, UNEQUAL), ratios, strict=True):
                with self.subTest(method=solver.name, cuts=cuts):
                    run = solver.simulate(text, subdivisions=cuts)
                    solution = run.results[0].solution
                    self.assertTrue(all(r.solution is solution for r in run.results))
                    values = np.vstack([r.observations[0].values for r in run.results])
                    intensity = np.sum(np.abs(values) ** 2, axis=1) / (2 * profile.eta)
                    for w, batch in zip(weights, np.split(intensity, [12]), strict=True):
                        far = 2 * np.pi * (w @ batch)
                        ratio = (far + solution.loss) / solution.accepted
                        self.assertAlmostEqual(ratio, expected, delta=1e-6)

    def test_switching_a_load_but_not_the_drive_replaces_the_factors(self):
        body = LOADED.split("LD ")[0] + "FR 0 1 0 0 299.792458\n"
        load = "LD 0 1 7 7 12 5e-9 0\n"
        start = "EX 0 1 11 0 1\nXQ\n"
        change = "EX 0 1 7 0 .5 .25\nXQ\n"
        text = body + load + start + "NE 0 1 1 1 .03 .04 .1\n" + change
        text += "LD 0 1 7 7 21\nXQ\nLD -1\nXQ\nEN\n"
        for solver in (_SharedNEC2(), Galerkin()):
            with (
                self.subTest(method=solver.name),
                patch.object(type(solver), "prepare", wraps=solver.prepare) as builds,
            ):
                run = solver.simulate(text, subdivisions=UNEQUAL)
                a, near, b, c, d = run.results
                self.assertIs(a.solution, near.solution)
                self.assertEqual(builds.call_count, 3)
                self.assertGreater(a.solution.loss, 0)
                self.assertAlmostEqual(b.impedances[0] - d.impedances[0], Z, delta=1e-6)
                self.assertAlmostEqual(c.impedances[0] - d.impedances[0], 21, delta=1e-6)
                self.assertEqual(d.solution.loss, 0)


# Three equal thirds of a load have 1, 3 and 2 internal pieces respectively.
SAMPLES = Sampling.from_counts((21,), (1,) * 6 + (1, 3, 2) + (1,) * 12)
START, END = Fraction(6, 21), Fraction(9, 21)
X = torch.tensor([0.5, F0 / 1e6, 1.0], dtype=torch.float64)


def _response(solver, x, drive, loads):
    length, mhz, radius_mm = x
    p = length * x.new_tensor([0, 0, 0.5])
    wires = Wires((-p, p), ((0, 1),), (radius_mm * 1e-3,))
    conditions = Conditions(loads=loads)
    return solver.prepare(wires, SAMPLES, mhz * 1e6, conditions=conditions).excite((drive,))


class LoadWork(unittest.TestCase):
    def test_one_loaded_port_with_unequal_internal_lengths(self):
        drive = Voltage(0, V, START, END)
        load = Series(0, 12.0, 5e-9, 0.0, START, END)
        for solver in (NEC2(), Galerkin()):
            with self.subTest(solver=solver.name):
                x = X.clone().requires_grad_()
                bare, loaded = [_response(solver, x, drive, loads) for loads in ((), (load,))]
                for response in (bare, loaded):
                    self.assertEqual(response.loss_w.shape, ())
                    self.assertEqual(response.loss_w.dtype, torch.float64)
                    self.assertTrue(response.loss_w.requires_grad)
                self.assertEqual(bare.loss_w.item(), 0.0)
                torch.testing.assert_close(
                    torch.autograd.grad(bare.loss_w, x)[0], torch.zeros_like(x)
                )
                i0, i = bare.port_currents_a[0], loaded.port_currents_a[0]
                self.assertAlmostEqual((V / i - V / i0).item(), Z, delta=1e-6)
                torch.testing.assert_close(loaded.loss_w, 6 * i.abs().square())

    def test_frequency_length_and_radius_derivatives_at_a_remote_load(self):
        drive = Voltage(0, V, Fraction(10, 21), Fraction(11, 21))
        loads = (
            Series(0, 12, 5e-9, 4e-11, START, END),
            Series(0, 5, 0, 0, START, END),
            Series(0, 0.1, 0, 1e-10, Fraction(12, 21), Fraction(13, 21)),
        )
        for solver in (NEC2(), Galerkin()):

            def measure(x):
                r = _response(solver, x, drive, loads)
                z = drive.peak_v / r.port_currents_a[0]
                return torch.stack((z.real, z.imag, r.loss_w * 1000))

            with self.subTest(solver=solver.name):
                with torch.inference_mode():
                    initial = measure(X)
                torch.testing.assert_close(measure(X), initial)
                with warnings.catch_warnings():
                    warnings.filterwarnings(
                        "ignore", r"`torch\.jit\.script` is deprecated", DeprecationWarning
                    )
                    forward = torch.func.jacfwd(measure)(X)
                reverse = torch.func.jacrev(measure)(X)
                torch.testing.assert_close(forward, reverse)
                steps = torch.diag(X.new_tensor([2e-5, 1e-2, 1e-4]))
                fd = torch.stack(
                    [(measure(X + d) - measure(X - d)) / (2 * d.sum()) for d in steps]
                ).T
                torch.testing.assert_close(reverse, fd, rtol=5e-5, atol=1e-7)
                self.assertTrue((reverse.abs() > 0.01).all())
