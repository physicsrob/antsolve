"""Junction charges on a fed doublet and on an inclined perfect-ground image."""

import unittest
import warnings
from dataclasses import replace
from unittest.mock import patch

import numpy as np
import torch

from experiments.galerkin import sinusoidal as reference_wire
from experiments.integration.study import line_map
from antsolve import Galerkin, parse_program
from antsolve.design import mesh_for
from antsolve.design.diagnostics import power_balance
from antsolve.design.physical import PerfectGround
from antsolve.kernels import Plan
from antsolve.solvers import sinusoidal
from antsolve.solvers.integrals import assembly
from antsolve.solvers.problem import Conditions, Sampling, Wires
from tests.test_solver_design import _doublet
from tests.test_solver_ground import wire_matrix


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


class EqualRadius(unittest.TestCase):
    # Closely spaced, offset intervals expose the difference between the two
    # receiver quadratures in each pair even with identical wire radii.
    pair = """CE
GW 1 7 0 0 -7 0 0 7 .001
GW 2 7 .01 0 -6.25 .01 0 7.75 .001
"""

    def test_offset_pair_reciprocity_before_and_after_projection(self):
        deck = self.pair + "GE\nFR 0 1 0 0 7.1\nEX 0 1 4 0 1\nXQ\nEN\n"
        plan = Plan(parse_program(deck).executions[0].model)
        g = plan.geometry()
        # The original study integrates each receiver independently. The
        # deliberately coarse rule here makes the two estimates disagree.
        direct = reference_wire.solve(plan, g).matrix
        self.assertGreater((direct - direct.mT).norm() / direct.norm(), 0.01)
        raw = assembly.fields(plan, g)[0]
        self.assertLess((raw - raw.mT).norm() / raw.norm(), 1e-10)
        trial = sinusoidal._trial(plan, g)
        paired, _ = wire_matrix(plan, g, trial)
        self.assertLess((paired - paired.mT).norm() / paired.norm(), 1e-12)
        tested, mean = line_map(plan, g, trial)
        paired = tested @ trial.flatten(0, 1)
        self.assertLess((paired - paired.mT).norm() / paired.norm(), 1e-12)
        # The offset-750 control in experiments/integration/evidence/ports.csv
        # comes from independent extended-precision integration.
        z = 1 / (mean[3] @ torch.linalg.solve(paired, mean[3].conj()))
        self.assertLess(abs(z.item() - (4.036812038373744 - 318.2020677060558j)), 1e-7)

    def test_frequency_optimization_does_not_change_the_primal(self):
        sampling = Sampling.from_counts((7, 7), 1)
        drive = sampling.voltage_on_segment(4, 1.0)
        mhz = torch.tensor(7.1, dtype=torch.float64)
        points = ((0, 0, -7), (0, 0, 7), (0.01, 0, -6.25), (0.01, 0, 7.75))
        wires = Wires(
            tuple(mhz.new_tensor(p) for p in points),
            ((0, 1), (2, 3)),
            (mhz.new_tensor(0.001), mhz.new_tensor(0.001)),
        )

        def reactance(frequency):
            system = Galerkin().prepare(wires, sampling, frequency * 1e6)
            return (1 / system.excite((drive,)).port_currents_a[0]).imag

        with torch.inference_mode():
            value = reactance(mhz)
        active = mhz.clone().requires_grad_()
        tracked = reactance(active)
        torch.testing.assert_close(tracked, value, rtol=1e-12, atol=1e-12)
        (reverse,) = torch.autograd.grad(tracked, active)
        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore", r"`torch\.jit\.script` is deprecated", DeprecationWarning
            )
            primal, forward = torch.func.jvp(reactance, (mhz,), (torch.ones_like(mhz),))
        torch.testing.assert_close(primal, value, rtol=1e-12, atol=1e-12)
        torch.testing.assert_close(reverse, forward)
        torch.testing.assert_close(reverse, torch.func.grad(reactance)(mhz))
        step = 1e-4
        difference = (reactance(mhz + step) - reactance(mhz - step)) / (2 * step)
        torch.testing.assert_close(reverse, difference, rtol=1e-6, atol=1e-7)

    def test_appending_a_thicker_wire_does_not_change_the_existing_block(self):
        addition = "GW 3 3 15 0 -1 15 0 1 .002\n"
        frequency = "GE\nFR 0 1 0 0 7.1\n"
        drive = "EX 0 1 4 0 1\nXQ\nEN\n"
        saved = self.pair + frequency + "WG\nNX\nCE\nGF\n" + addition + "GE\n" + drive
        fresh = self.pair + addition + frequency + drive
        a, b = (Galerkin().simulate(deck).results[0] for deck in (saved, fresh))
        np.testing.assert_allclose(a.impedances, b.impedances, rtol=1e-10)
        np.testing.assert_allclose(a.solution.currents, b.solution.currents, rtol=1e-9, atol=1e-13)


class SteppedWire(unittest.TestCase):
    def test_moving_junction_and_radius_under_an_image_cutoff(self):
        sampling = Sampling.from_counts((5, 5), 1)
        drive = sampling.voltage_on_segment(3, 1.0)

        def impedance(dimensions):
            radius_mm, height_cm = dimensions.unbind()
            zero = dimensions.new_zeros(())
            a = dimensions.new_tensor([-0.15, 0, 0.17])
            b = torch.stack((zero, zero, height_cm * 0.01))
            c = dimensions.new_tensor([0.06, 0.12, 0.14])
            wires = Wires(
                (a, b, c), ((0, 1), (1, 2)), (radius_mm * 0.001, dimensions.new_tensor(0.001))
            )
            system = Galerkin().prepare(wires, sampling, 299.8e6, conditions=conditions)
            return 1 / system.excite((drive,)).port_currents_a[0]

        for ground in (PerfectGround(), (13.0, 0.005)):
            # The cutoff sphere intersects a receiving interval on the image
            # path. Its boundary moves with both dimensions of the joint.
            conditions = Conditions(ground=ground, cutoff_wavelengths=0.3)
            for radius in (0.7, 1.0):
                with self.subTest(ground=ground, radius=radius), warnings.catch_warnings():
                    warnings.filterwarnings(
                        "ignore", r"`torch\.jit\.script` is deprecated", DeprecationWarning
                    )
                    x = torch.tensor([radius, 12.0], dtype=torch.float64, requires_grad=True)
                    self.assertTrue(
                        torch.autograd.gradcheck(
                            impedance, x, check_forward_ad=True, eps=1e-4, atol=2e-6, rtol=2e-6
                        )
                    )

    def test_charge_and_power_on_the_same_physical_feed(self):
        z, coarse, fine = map(np.asarray, zip(*_fed_arms()))
        np.testing.assert_allclose(coarse, fine, rtol=1e-10)
        np.testing.assert_allclose(fine, 1, rtol=1e-7)
        changes = np.abs(np.diff(z))
        self.assertTrue(np.all(np.diff(changes) < 0))
        self.assertLess(abs(z[-1] - z[0]), 3)

        # A reciprocal matrix can hide the problem from both sphere integrals.
        with patch.object(assembly, "_reciprocal", lambda plan, g, h, order: (h + h.mT) / 2):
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
