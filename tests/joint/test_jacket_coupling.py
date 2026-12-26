"""Insulation couples to physical charge on all wires and conducting sheets."""

from unittest import TestCase

import torch

from antsolve import DefaultSolver
from antsolve.design import PerfectGround
from antsolve.solvers.joint import (
    Jacket,
    TubePath,
    _jacket,
    curved,
    mixed,
    round_dipole,
    sheet,
)
from antsolve.solvers.joint.types import K_PER_HZ

F = 190e6
ZERO = (0, 0, 0)


def tube(x):
    return round_dipole((x, 0, -0.15), (x, 0, 0.15), radius=0.001, span=0.01, arm=4, parts=2, m=1)


class Coupled(TestCase):
    def test_pec_jacket_matches_explicit_image(self):
        # With the first transverse axis along y, reflection flips the sine mode.
        half_x = (0.020**2 - 0.00025**2) ** 0.5

        def wire(sign):
            return round_dipole(
                (-half_x, 0, sign * 0.0045),
                (half_x, 0, sign * 0.005),
                radius=0.001, span=0.006, arm=2, parts=2, m=1, first=(0, 1, 0),
            )

        solver = DefaultSolver()
        real = wire(1)
        options = dict(frequency_hz=150e6, order=8, mutual_order=8)
        pec = solver.prepare_surfaces(real, ground=PerfectGround(), ground_order=8, **options)
        pair = solver.prepare_surfaces((real, wire(-1)), **options)
        radius = torch.tensor(0.004, dtype=torch.float64, requires_grad=True)
        jacket = Jacket(radius, 6 - 0.02j)

        def response(state):
            # Power balance alone cannot detect a missing reactive term.
            current = state.current.reshape(-1)[0]
            loss = state.jacket_losses[0]
            self.assertGreater(loss, 0)
            (slope,) = torch.autograd.grad(current.imag, radius)
            return current, loss, slope

        reference = response(pair.solve(voltage=(1, -1), jacket=(jacket, jacket)))
        actual = response(pec.solve(voltage=1, jacket=jacket))
        torch.testing.assert_close(actual, reference, rtol=1e-6, atol=1e-14)

    def test_joint_energy_even_at_high_contrast(self):
        # Separate local corrections gave a negative electric energy for
        # this *specific* transverse mode with 100 µm of air. There is
        # negligible induction here. Keep the physical near-touching case.
        k = 7.1e6 * K_PER_HZ
        wire = TubePath(ZERO, (0, 0, 1), first=(1, 0, 0)).line(1, 1).tube(1e-3, m=1)
        x = torch.tensor([0.0031, 0.0, 0.0], dtype=torch.float64)
        pair = (wire, wire)
        spec = (Jacket(0.0015, 50),) * 2
        layers = _jacket.layers(pair, k, spec)
        shifts = (torch.zeros_like(x), x)
        drive = torch.zeros((2 * wire.n, 1), dtype=torch.complex128)
        rx = _jacket.eliminate(pair, k, layers, shifts, 10, 8, {}, drive=drive)
        bare = (
            curved.matrix(wire, k, order=10)[1, 1] + mixed.mutual(wire, wire, k, x, order=8)[1, 1]
        )
        energy = -(bare + rx.impedance[1, 1].item() + rx.impedance[1, wire.n + 1].item()).imag
        self.assertGreater(energy, 0)

    def test_dissimilar_jackets_and_a_sheet(self):
        wires = tuple(tube(x) for x in (0, 0.009))
        wall = sheet((0.032, 0, 0), 0.06, 2)
        system = DefaultSolver().prepare_surfaces(wires, frequency_hz=F, passive_metals=(wall,), order=8)

        def inputs(x):
            b, d, e, y = x.unbind()
            return dict(
                jacket=(Jacket(b / 1000, 2.3 - 0.01j), Jacket(0.0014, e - 0.03j), None),
                shifts=(ZERO, (d / 1000, 0, 0), (y / 1000, 0, 0)),
            )

        v = torch.tensor([1, -0.6 + 0.3j], dtype=torch.complex128)

        def response(x):
            state = system.solve(voltage=v, **inputs(x))
            return torch.stack(
                (
                    state.current[0].real * 1e3,
                    state.current[1].imag * 1e3,
                    *state.jacket_losses[:2] * 1e6,
                )
            )

        x = torch.tensor([1.5, 0.0, 3.1, 0.0], dtype=torch.float64)
        state = system.solve(voltage=v, **inputs(x))
        self.assertEqual(state.jacket_losses[2], 0)
        self.assertTrue((state.jacket_losses[:2] > 0).all())
        torch.testing.assert_close(
            state.radiated_power() + state.dissipated_power(),
            state.accepted_power,
            rtol=3e-6,
            atol=1e-13,
        )
        y = system.admittance_matrix(**inputs(x))
        torch.testing.assert_close(y, y.T, rtol=2e-9, atol=1e-13)
        torch.testing.assert_close(y @ v, state.current, rtol=1e-9, atol=1e-13)
        reverse = torch.func.jacrev(response)(x)
        forward = torch.func.jacfwd(response)(x)
        torch.testing.assert_close(reverse, forward, rtol=1e-7, atol=2e-9)
        for j, h in enumerate((2e-5, 2e-4, 1e-4, 2e-4)):
            step = torch.zeros_like(x)
            step[j] = h
            fd = (response(x + step) - response(x - step)) / (2 * h)
            torch.testing.assert_close(reverse[:, j], fd, rtol=1e-4, atol=1e-8)

    def test_transparent_layer_supplies_no_artificial_mutual(self):
        model = DefaultSolver().prepare_surfaces(
            (tube(0.0), tube(0.008)), frequency_hz=F, order=8, conductivity=(58e6, None)
        )
        jacket = Jacket(0.0012, 2.2 - 0.02j)
        args = dict(voltage=(1, -0.3j))
        first = model.solve(**args, jacket=(None, jacket))
        second = model.solve(**args, jacket=(Jacket(0.002, 1), jacket))
        self.assertGreater(first.conductor_losses[0], 0)
        self.assertEqual(first.conductor_losses[1], 0)
        self.assertEqual(first.jacket_losses[0], 0)
        self.assertGreater(first.jacket_losses[1], 0)
        torch.testing.assert_close(
            first.radiated_power() + first.dissipated_power(),
            first.accepted_power,
            rtol=3e-6,
            atol=1e-13,
        )
        torch.testing.assert_close(first.current, second.current, rtol=1e-10, atol=1e-14)
        torch.testing.assert_close(
            first.jacket_losses, second.jacket_losses, rtol=1e-10, atol=1e-16
        )

    def test_thin_resolution_and_reception(self):
        model = DefaultSolver().prepare_surfaces(tube(0), frequency_hz=F, order=4)
        with self.assertRaisesRegex(ValueError, "thickness"):
            model.solve(jacket=Jacket(0.001000001, 2.3))
        with self.assertRaisesRegex(ValueError, "plane-wave"):
            model.solve(jacket=Jacket(0.0015, 2.3), voltage=0, incident=((1, 0, 0), (0, 0, 1)))
        state = model.solve(jacket=Jacket(0.0010001, 2.3 - 0.01j))
        self.assertGreater(state.jacket_losses[0], 0)
        self.assertTrue(torch.isfinite(state.current))
