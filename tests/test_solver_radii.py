"""Junction charges on a fed doublet and on an inclined perfect-ground image."""

from dataclasses import replace
import unittest
from unittest.mock import patch

import numpy as np

from experiments.galerkin import sinusoidal
from experiments.solvers import Galerkin
from necneo.design import mesh_for
from necneo.design.diagnostics import power_balance
from tests.test_solver_design import _doublet


def _fed_arms():
    wires, source = _doublet()
    for key in ("left", "right"):
        wires[key] = replace(wires[key], radius=0.0007)
    mesh = mesh_for(wires, source, max_length_m=2.0)
    for k in (1, 2, 3, 4):
        station = Galerkin().solve(wires, source, mesh=mesh, frequency_hz=7.1e6, subdivisions=k)
        balance = power_balance(station)
        yield (
            station.impedance_ohm.item(),
            (balance.coarse_far_w / balance.accepted_w).item(),
            (balance.far_w / balance.accepted_w).item(),
        )


def _mirror(cutoff):
    body = """CE
GW 1 5 -.15 0 .17 0 0 .12 .0007
GW 2 5 0 0 .12 .06 .12 .14 .002
"""
    reflection = """GW 3 5 -.15 0 -.17 0 0 -.12 .0007
GW 4 5 0 0 -.12 .06 .12 -.14 .002
"""
    drive = f"FR 0 1 0 0 299.8\n{cutoff}EX 0 1 3 0 1 .7\n"
    observe = "RP 0 5 6 0 0 0 20 60\nEN\n"
    return (
        body + "GE 1\nGN 1\n" + drive + observe,
        body + reflection + "GE 0\n" + drive + "EX 0 3 3 0 -1 -.7\n" + observe,
    )


class SteppedWire(unittest.TestCase):
    def test_charge_and_power_on_the_same_physical_feed(self):
        z, coarse, fine = map(np.asarray, zip(*_fed_arms()))
        np.testing.assert_allclose(coarse, fine, rtol=1e-10)
        np.testing.assert_allclose(fine, 1, rtol=1e-7)
        changes = np.abs(np.diff(z))
        self.assertTrue(np.all(np.diff(changes) < 0))
        self.assertLess(abs(z[-1] - z[0]), 3)

        # A reciprocal matrix can hide the problem from both sphere integrals.
        with patch.object(sinusoidal, "_reciprocal", lambda plan, g, h, order: (h + h.mT) / 2):
            bad_z, low, high = map(np.asarray, zip(*_fed_arms()))
        np.testing.assert_allclose(low, 1, rtol=1e-7)
        np.testing.assert_allclose(high, 1, rtol=1e-7)
        self.assertGreater(abs(bad_z[-1] - bad_z[0]), 70)

    def test_mirrored_charge_including_explicit_cutoff(self):
        for cutoff in ("", "KH 0 0 0 0 .30\n"):
            with self.subTest(cutoff=cutoff):
                ground, pair = (Galerkin().simulate(d).results[0] for d in _mirror(cutoff))
                upper = ground.solution.currents
                np.testing.assert_allclose(pair.solution.currents, np.r_[upper, -upper], rtol=1e-9)
                np.testing.assert_allclose(
                    pair.solution.accepted, 2 * ground.solution.accepted, rtol=1e-9
                )
                np.testing.assert_allclose(
                    pair.observations[0].values,
                    ground.observations[0].values,
                    rtol=1e-8,
                    atol=1e-10,
                )
