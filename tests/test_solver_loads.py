"""Circuit checks for one LD 0 per original interval, independent of matrix assembly.

A load at a port opposes the voltage applied there. Use the work current of
that same port to predict the voltage drop and loss, even if an internal cut
changes the relationship between work current and reported center current.
"""

from pathlib import Path
import unittest

import numpy as np

from experiments.solvers import Galerkin, NEC2
from experiments.solvers.replay import _SharedNEC2
from necneo import Unsupported

MODELS = Path(__file__).resolve().parents[1] / "benchmarks/models"
LOADED = (MODELS / "loaded.nec").read_text()
HALF = (MODELS / "half.nec").read_text()
V = -1.25 + 0.75j
F0 = 299_792_458
Z = 12 + 2j * np.pi * F0 * 5e-9
# Refine before either port, then split 7 into three pieces and 11 into two.
UNEQUAL = (2,) + (1,) * 5 + (3,) + (1,) * 3 + (2,) + (1,) * 10


def _deck(drives, load=None, geometry=LOADED.split("LD ")[0]):
    text = geometry
    if load:
        first, last = load
        text += f"LD 0 1 {first} {last} 12 5e-9 0\n"
    text += "FR 0 1 0 0 299.792458\n"
    for n, v in drives:
        text += f"EX 0 1 {n} 0 {v.real:.17g} {v.imag:.17g}\n"
    return text + "RP 0 4 2 0 15 10 40 50\nEN\n"


def _shift(delta, expected=Z):
    np.testing.assert_allclose(delta, expected, atol=1e-6, rtol=0, err_msg="one series impedance")


def _power(solution, voltage, current, load_current):
    accepted = (voltage * current.conjugate()).real / 2
    loss = Z.real * abs(load_current) ** 2 / 2
    np.testing.assert_allclose([solution.accepted, solution.loss], [accepted, loss], rtol=1e-8)
    np.testing.assert_equal(0 < solution.loss < solution.accepted, True)


def _same_port(run, segment, voltage):
    if segment == 11:
        bare, loaded = run(HALF), run(LOADED)
    else:
        drives = [(segment, voltage)]
        bare, loaded = run(_deck(drives)), run(_deck(drives, (segment, segment)))
    _shift(loaded.impedances[0] - bare.impedances[0])
    current = voltage / (bare.impedances[0] + Z)
    (port,) = loaded.solution.ports
    np.testing.assert_equal((port.segment, port.voltage), (segment, voltage))
    np.testing.assert_allclose(port.current, current, rtol=1e-8)
    _power(loaded.solution, voltage, current, current)
    # Check the phase of the entire radiating current after the series drop.
    scale = (voltage - Z * current) / voltage
    np.testing.assert_allclose(loaded.solution.currents, scale * bare.solution.currents, rtol=1e-8)
    np.testing.assert_allclose(
        loaded.observations[0].values, scale * bare.observations[0].values, rtol=1e-8, atol=1e-12
    )


def _two_port(run):
    # Drive both ports each time. EX 0 with a zero phasor would supply 1 V.
    plus, minus = [run(_deck([(11, 1), (7, v)])) for v in (1j, -1j)]
    a, b = [np.array([p.current for p in r.solution.ports]) for r in (plus, minus)]
    # Infer both columns of I = Y V without assuming reciprocity.
    y11, y21 = (a + b) / 2
    y12, y22 = (a - b) / (2j)
    # Terminate the second port with V2 = -Z I2.
    i2 = y21 * V / (1 + y22 * Z)
    v2 = -Z * i2
    i1 = y11 * V + y12 * v2

    def predict(x, y):
        return V * (x + y) / 2 + v2 * (x - y) / (2j)

    currents = predict(plus.solution.currents, minus.solution.currents)
    field = predict(plus.observations[0].values, minus.observations[0].values)
    return i1, i2, currents, field


def _capacitor(solver, subdivisions):
    # The drop changes sign relative to the inductor, varies with frequency,
    # and absorbs no real power. Keep the original cut positions at both steps.
    text = LOADED.split("LD ")[0] + "FR 0 2 0 0 299.792458 17\nEX 0 1 7 0 1\nXQ\nEN\n"
    loaded = text.replace("FR ", "LD 0 1 7 7 0 0 4e-11\nFR ")
    a, b = [solver.simulate(d, subdivisions=subdivisions).results for d in (text, loaded)]
    for f, bare, result in zip((F0, F0 + 17_000_000), a, b, strict=True):
        _shift(result.impedances[0] - bare.impedances[0], 1 / (2j * np.pi * f * 4e-11))
        np.testing.assert_allclose(result.solution.loss, 0, atol=1e-15)


def check_series_loads(solver, subdivisions=1):
    """Run the same contract on any solver supporting a series LD 0."""

    def run(text):
        (result,) = solver.simulate(text, subdivisions=subdivisions).results
        np.testing.assert_equal(result.solver, solver.name)
        np.testing.assert_equal(result.subdivisions, subdivisions)
        return result

    _same_port(run, 11, 1)
    _same_port(run, 7, V)
    _capacitor(solver, subdivisions)
    i1, i2, currents, field = _two_port(run)
    loaded = run(_deck([(11, V)], (7, 7)))
    (port,) = loaded.solution.ports
    np.testing.assert_equal((port.segment, port.voltage), (11, V))
    np.testing.assert_allclose(port.current, i1, rtol=1e-8)
    _power(loaded.solution, V, i1, i2)
    np.testing.assert_allclose(loaded.solution.currents, currents, rtol=1e-8)
    np.testing.assert_allclose(loaded.observations[0].values, field, rtol=1e-8, atol=1e-12)


class SeriesLoads(unittest.TestCase):
    def test_series_port_prediction_on_original_and_refined_dipoles(self):
        for solver in (NEC2(), _SharedNEC2(), Galerkin()):
            for cuts in (1, UNEQUAL, 2):
                with self.subTest(solver=type(solver).__name__, cuts=cuts):
                    check_series_loads(solver, cuts)

    def test_unsupported_loads_fail_explicitly(self):
        for solver, cuts in ((NEC2(), UNEQUAL), (Galerkin(), 1), (Galerkin(), UNEQUAL)):
            with self.subTest(solver=solver.name, cuts=cuts):
                with self.assertRaisesRegex(Unsupported, "load type"):
                    solver.simulate(LOADED.replace("LD 0", "LD 6"), subdivisions=cuts)

    def test_two_port_prediction_with_a_physical_opposing_voltage(self):
        # Verify the off-feed reference independently of LD support.
        for solver in (NEC2(), Galerkin()):

            def run(text):
                return solver.simulate(text, subdivisions=UNEQUAL).results[0]

            i1, i2, currents, field = _two_port(run)
            result = run(_deck([(11, V), (7, -Z * i2)]))
            p, q = result.solution.ports
            np.testing.assert_allclose([p.current, q.current], [i1, i2], rtol=1e-8)
            np.testing.assert_allclose(result.solution.currents, currents, rtol=1e-8)
            np.testing.assert_allclose(result.observations[0].values, field, rtol=1e-8, atol=1e-12)
            self.assertAlmostEqual(q.power, -Z.real * abs(i2) ** 2 / 2, delta=1e-12)
            # A center sample would give a measurably different load current.
            self.assertGreater(abs(i2 - result.solution.currents[6]), 1e-6)

    def test_copying_the_load_onto_each_child_fails_the_series_check(self):
        # Split segment 7 into unequal lengths. A literal LD range applies
        # one load to each new segment, deliberately changing the circuit.
        z = -0.25 + (6 + np.array([0, 1, 3, 6]) / 6) * (0.5 / 21)
        body = f"CE\nGW 1 6 0 0 -.25 0 0 {z[0]:.17g} .001\n"
        for a, b in zip(z[:-1], z[1:], strict=True):
            body += f"GW 1 1 0 0 {a:.17g} 0 0 {b:.17g} .001\n"
        body += f"GW 1 14 0 0 {z[-1]:.17g} 0 0 .25 .001\nGE 0\n"
        weights = np.diff(z) / (z[-1] - z[0])

        def execute(voltages, load=None):
            deck = _deck(enumerate(voltages, 7), load, body)
            result = NEC2().simulate(deck).results[0]
            return np.array([p.current for p in result.solution.ports])

        # Fourier vectors give independent voltage sets with no zero entries.
        drives = np.fft.fft(np.eye(3))
        y = np.linalg.solve(drives, np.array([execute(v) for v in drives])).T
        unloaded = execute(V * weights)
        z0 = V / (weights @ unloaded)

        def terminated(drop):
            # I = Y (V w - drop I), where w partitions the source voltage.
            return np.linalg.solve(np.eye(3) + y @ drop, unloaded)

        # A single load sees w.T I and returns its drop along the same w.
        single = terminated(Z * np.outer(weights, weights))
        _shift(V / (weights @ single) - z0)
        repeated = execute(V * weights, (7, 9))
        np.testing.assert_allclose(repeated, terminated(Z * np.eye(3)), rtol=1e-8)
        # Splitting Z by length still gives each piece its own current.
        distributed = terminated(Z * np.diag(weights))
        for name, wrong in (("copied", repeated), ("split", distributed)):
            with self.subTest(name=name):
                with self.assertRaisesRegex(AssertionError, "one series impedance"):
                    _shift(V / (weights @ wrong) - z0)
