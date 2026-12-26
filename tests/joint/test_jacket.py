"""Insulated paths. Material energy, reciprocal reactions and public observables."""

from math import log, pi, tanh
from unittest import TestCase
from unittest.mock import patch

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.design import Soil
from antsolve.solvers.joint import (
    Jacket,
    TubePath,
    _jacket,
    _polarization,
    _shell,
    cube,
    round_dipole,
)
from antsolve.solvers.joint.types import K_PER_HZ

A, B = 0.001, 0.0015
F = 180e6
EPS = 2.3 - 0.01j
LAYER = Jacket(B, EPS)


def bent(m=1, first=(0, 1, 1)):
    path = TubePath((-0.4, 0, 0.3), (1, 0, 0), first=first)
    path.line(0.38, 6).arc(0.007, (0, 1, 0), 2).line(0.04, 2, drive=True)
    path.arc(0.007, (1, 0, 0), 2).line(0.38, 6)
    return path.port(A, m=m)


def wire(x=0.0):
    return round_dipole((x, 0, 0.1), (x, 0, 0.88), A, span=0.04, arm=5, parts=2, m=1)


class ChargeAndEnergy(TestCase):
    def test_bore_resolution_in_a_wide_jacket(self):
        # Equal traces of cos(nϕ) on both circles give a cosh profile
        # in log radius. The energy is a boundary term at either face.
        tube = round_dipole((0, 0, 0), (0, 0, 0.3), 1e-6, 0.01, m=9).surface
        for ratio in (64, 100, 1000, 10000):
            b = torch.tensor(tube.a * ratio, dtype=torch.float64, requires_grad=True)
            cross, _ = _polarization._section(tube, b, np.zeros(2), 8)
            self.assertAlmostEqual(cross[0, 0].item(), log(ratio) / (2 * pi), places=12)
            for n in (1, 9):
                energy = cross[2 * n - 1, 2 * n - 1]
                expected = tanh(n * log(ratio) / 2) / (2 * pi * n)
                self.assertAlmostEqual(energy.item() / expected, 1, places=10)
            (slope,) = torch.autograd.grad(cross[0, 0], b)
            self.assertAlmostEqual(slope.item() * b.item(), 1 / (2 * pi), places=11)

    def test_straight_radial_and_axial_cost(self):
        # A constant radial flux costs log(b/a)/(2π) per metre. The
        # associated trial for constant longitudinal flux is uniform
        # across the annulus, with cost a²/[π(b²−a²)].
        for m in (0, 1, 4):
            tube = bent(m).surface
            b = torch.tensor(B, dtype=torch.float64)
            cross, axial = _polarization._section(tube, b, np.zeros(2), 12)
            self.assertAlmostEqual(cross[0, 0].item(), log(B / A) / (2 * pi), places=13)
            self.assertAlmostEqual(axial[0, 0].item(), A**2 / (pi * (B**2 - A**2)), places=13)

    def test_neutrality_and_positive_energy_on_a_return_path(self):
        tube = bent(m=2).surface
        b = torch.tensor(B, dtype=torch.float64)
        d, count = _polarization.sizes(tube)
        # The static Green matrix covers only the two cylinders. Set the
        # seven fluxes at each rim to zero in both charge and energy.
        trace = _polarization.trace(tube, b)[: 2 * d, :-14]
        measure = np.zeros(d)
        measure[:: 2 * tube.m + 2] = tube.length
        net = torch.from_numpy(np.tile(measure, 2)) @ trace
        self.assertLess(net.abs().max(), 2e-17)
        metric = _polarization.material(tube, b)[:-14, :-14]
        self.assertEqual(metric.shape, (count - 14, count - 14))
        # Even on highly localized free charges, eliminating the
        # polarization leaves a positive, smaller electric energy.
        gram = torch.from_numpy(_shell.gram(tube, B, order=8))
        coupling = trace.T @ gram
        reduced = gram[:d, :d] - coupling[:, :d].T @ torch.linalg.solve(
            coupling @ trace + metric / (EPS.real - 1), coupling[:, :d]
        )
        for matrix in (metric, gram, reduced, gram[:d, :d] - reduced):
            self.assertGreater(torch.linalg.eigvalsh(matrix).min().item(), 0)

    def test_work_for_arbitrary_complex_current(self):
        tube = bent(m=2).surface
        k = F * K_PER_HZ
        layer = _jacket.layers((tube,), k, LAYER)[0]
        drive = torch.zeros((tube.n, 1), dtype=torch.complex128)
        reaction = _jacket.eliminate((tube,), k, (layer,), (), 8, 8, {}, drive=drive)
        z = reaction.impedance
        torch.testing.assert_close(z, z.T, atol=0, rtol=0)
        rng = torch.Generator().manual_seed(211)
        for _ in range(3):
            y = torch.randn(tube.n, dtype=torch.complex128, generator=rng)
            physical, watts = reaction.recover(y[:, None])
            self.assertGreater(torch.linalg.vector_norm(physical[:, 0] - y), 0)
            heat = watts[0, 0]
            self.assertGreater(heat, 0)
            torch.testing.assert_close(heat, torch.vdot(y, z @ y).real / 2, rtol=2e-12, atol=0)


class CoatedSolve(TestCase):
    def test_air_limit_and_cache(self):
        system = DefaultSolver().prepare_surfaces(bent(), frequency_hz=F, order=8)
        bare = system.solve()
        air = system.solve(jacket=Jacket(B, 1))
        torch.testing.assert_close(air.current, bare.current, rtol=0, atol=0)
        self.assertEqual(air.jacket_losses.item(), 0)
        self.assertEqual(bare.jacket_losses.item(), 0)
        eps = torch.tensor(1.0, dtype=torch.float64, requires_grad=True)
        varied = system.solve(jacket=Jacket(B, eps))
        slope = torch.autograd.grad(varied.impedance.imag, eps)[0].item()
        self.assertGreater(slope, 1)
        other = system.solve(jacket=Jacket(B * 1.2, EPS))
        with torch.device("meta"):
            original = system.solve(jacket=LAYER)
        torch.testing.assert_close(original.current, system.solve(jacket=LAYER).current)
        self.assertGreater(abs(original.impedance - other.impedance), 1)
        torch.testing.assert_close(bare.current, system.solve().current, atol=0, rtol=0)
        self.assertEqual(system.solve(jacket=Jacket(B, 2.3)).jacket_losses.item(), 0)

    def test_geometry_and_material_derivatives(self):
        system = DefaultSolver().prepare_surfaces(bent(), frequency_hz=F, order=8)

        def response(params):
            b_mm, e, loss = params.unbind()
            sol = system.solve(jacket=Jacket(b_mm * 1e-3, e - 1j * loss))
            return torch.stack((sol.impedance.real, sol.impedance.imag, sol.jacket_losses[0] * 1e6))

        x = torch.tensor([1.5, 2.3, 0.01], dtype=torch.float64)
        reverse = torch.func.jacrev(response)(x)
        forward = torch.func.jacfwd(response)(x)
        torch.testing.assert_close(forward, reverse, rtol=2e-8, atol=1e-8)
        for j, step in enumerate(torch.diag(x * 1e-4)):
            diff = (response(x + step) - response(x - step)) / (2 * step[j])
            torch.testing.assert_close(forward[:, j], diff, rtol=2e-5, atol=1e-6)

    def test_bent_wire_wall_and_soil(self):
        model = DefaultSolver().prepare_surfaces(
            bent(),
            frequency_hz=F,
            conductivity=58e6,
            solid=cube((0.02, 0.14, 0.3), 0.07, 1),
            ground=Soil(13, 0.005),
            order=8,
        )

        def power(t):
            # Change the insulation and move the wall in the same solve.
            tx = model.solve(
                jacket=Jacket(B + 0.0001 * t, EPS),
                epsilon_r=4 - 0.2j,
                shifts=((0, 0, 0), (0, 0.01 * t, 0)),
            )
            split = tx.power_split(order=10)
            return torch.stack(
                (
                    tx.accepted_power,
                    tx.absorbed_power(),
                    tx.conductor_losses.sum(),
                    tx.jacket_losses.sum(),
                    split.ground,
                    split.radiated,
                )
            )

        t = torch.zeros((), dtype=torch.float64)
        values, slopes = torch.func.jvp(power, (t,), (torch.ones_like(t),))
        self.assertTrue((values > 0).all())
        torch.testing.assert_close(values[0], values[1:].sum(), rtol=5e-5, atol=1e-13)
        step = 1e-4
        centered = (power(t + step) - power(t - step)) / (2 * step)
        torch.testing.assert_close(slopes / values, centered / values, atol=2e-7, rtol=2e-5)

    def test_frame_invariance(self):
        def solve(first):
            return DefaultSolver().solve_surfaces(
                bent(first=first), frequency_hz=F, jacket=LAYER, order=8
            )

        a, b = solve((0, 1, 0)), solve((0, -3, 4))
        torch.testing.assert_close(a.impedance, b.impedance, rtol=1e-8, atol=1e-10)
        torch.testing.assert_close(a.jacket_losses, b.jacket_losses, rtol=1e-8, atol=1e-15)

    def test_port_reciprocity_and_multiple_drives(self):
        system = DefaultSolver().prepare_surfaces((wire(), wire(0.17)), frequency_hz=F, order=8)
        layers = (None, LAYER)
        y = system.admittance_matrix(jacket=layers)
        torch.testing.assert_close(y, y.T, rtol=1e-9, atol=1e-13)
        drives = torch.tensor([[1, 0], [-1, 1 + 1j]], dtype=torch.complex128)
        for v, state in zip(drives, system.solve_drives(drives, jacket=layers), strict=True):
            torch.testing.assert_close(state.current, y @ v)
            self.assertGreater(state.jacket_losses[1], 0)
            self.assertEqual(state.jacket_losses[0], 0)
            torch.testing.assert_close(
                state.accepted_power,
                state.radiated_power() + state.dissipated_power(),
                rtol=2e-7,
                atol=1e-13,
            )

    def test_field_probes_and_placement_use_exterior(self):
        system = DefaultSolver().prepare_surfaces(wire(), frequency_hz=F, order=8)
        radius = torch.tensor(B, dtype=torch.float64)
        solution = system.solve(jacket=Jacket(radius, EPS))
        radius.fill_(A)
        with self.assertRaisesRegex(ValueError, "jacket"):
            solution.near_field([(0.00125, 0, 0.3)])
        with self.assertRaisesRegex(ValueError, "bare"):
            solution.pec_residual(2)
        with self.assertRaises(ValueError):
            solution.inward_flux((0.01125, 0, 0.3), 0.01)
        self.assertTrue(torch.isfinite(solution.near_field([(0.05, 0, 0.3)])[0]).all())
        pair = DefaultSolver().prepare_surfaces((wire(), wire(0.0031)), frequency_hz=F)
        with self.assertRaisesRegex(ValueError, "clearance|contact|intersect"):
            pair.solve(jacket=(LAYER, LAYER), shifts=((0, 0, 0), (-0.0002, 0, 0)), voltage=(1, 0))

    def test_pec_image_workspace_tracks_geometry(self):
        tube = TubePath((0, 0, 0.3), (1, 0, 0)).line(1.0, 100).tube(A, m=0)
        shift = torch.zeros(3, dtype=torch.float64)
        epsilon = torch.tensor(EPS, dtype=torch.complex128, requires_grad=True)
        radius = torch.tensor(B, dtype=torch.float64, requires_grad=True)

        def workspace(b, eps, offset):
            layers = _jacket.layers((tube,), K_PER_HZ * F, Jacket(b, eps, end=0.05))
            return _jacket.workspace(
                (tube,), layers, (offset,), 8, 1_500_000, columns=1, pec=True
            )

        # The 414-row sheet fits, but five 200 by 200 image partials exceed the cap.
        self.assertGreater(workspace(B, epsilon, shift), workspace(B, EPS, shift))
        with self.assertRaisesRegex(ValueError, "jacket matrix needs 1600000 bytes"):
            workspace(B, EPS, shift.clone().requires_grad_())
        with self.assertRaisesRegex(ValueError, "jacket matrix needs 1600000 bytes"):
            workspace(radius, EPS, shift)

    def test_preflight_counts_drives_on_uncoated_conductors(self):
        ports = tuple(
            round_dipole((x, 0, 0), (x, 0, 0.3), A, 0.01, arm=2, parts=1, m=1) for x in range(4)
        )
        size = sum(port.surface.n for port in ports)
        system = DefaultSolver(max_matrix_bytes=16 * size**2).prepare_surfaces(
            ports, frequency_hz=F
        )
        drives = torch.ones((size, 4), dtype=torch.complex128)
        with patch.object(system, "_operators", side_effect=AssertionError):
            with self.assertRaisesRegex(ValueError, f"jacket matrix needs {32 * size**2} bytes"):
                system.solve_drives(drives, jacket=(LAYER, None, None, None))

    def test_preflight(self):
        port = bent()
        model = DefaultSolver().prepare_surfaces(port, frequency_hz=F)
        with patch.object(_shell, "gram", side_effect=AssertionError):
            for spec in (
                Jacket(A, EPS),
                Jacket(0.0, EPS),
                Jacket(B, 1 + 1j),
                Jacket(B, float("nan")),
                Jacket(B, 2, start=-0.001),
                Jacket(B, 2, inner_radius=0.9 * A),
                Jacket(1, EPS),
                Jacket(B, torch.ones(1)),
                Jacket(torch.ones(1), EPS),
                (LAYER, LAYER),
            ):
                with self.subTest(spec=spec), self.assertRaises(ValueError):
                    model.solve(jacket=spec)
            cap = port.surface.n**2 * 16
            with self.assertRaisesRegex(ValueError, "max_matrix_bytes"):
                DefaultSolver(max_matrix_bytes=cap).solve_surfaces(
                    port, frequency_hz=F, jacket=LAYER
                )
            with self.assertRaisesRegex(ValueError, "limit_bytes"):
                DefaultSolver().solve_surfaces(
                    port, frequency_hz=F, jacket=LAYER, limit_bytes=model._guard(False)
                )
