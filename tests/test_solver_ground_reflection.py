"""Check the GN 0 approximation with independent spatial quadrature and image limits."""

import unittest
from dataclasses import replace

import numpy as np
import torch

from experiments.integration.study import LineControl
from antsolve import NEC2 as Collocation
from antsolve import Galerkin, parse_program
from antsolve.kernels import NEC2, Plan
from antsolve.solvers.integrals import assembly
from antsolve.solvers.deck import _conditions, _wires
from antsolve.solvers.problem import Sampling
from tests.test_solver_ground import MONOPOLE, _decks, _prepare, wire_matrix

K, ETA = NEC2.two_pi, NEC2.eta
OBLIQUE = """CE
GW 1 5 -.16 .06 .14 .16 -.04 .33 .001
GW 2 3 .02 .18 .11 -.05 .13 .29 .001
GE 1
GN 0 0 0 0 13 .005
FR 0 1 0 0 287.3
EX 0 1 3 0 1
XQ
EN
"""
ANGLES = np.deg2rad([[0, 17, 44, 72, 85], [23, 80, 218, 99, 12]])
SITES = np.array(
    [[0.32, -0.18, 0.08], [0.42, 0.25, 0.12], [-0.1, -0.15, 0.51], [0.60, -0.84, 1.25]]
)


def _dot(a, b):
    return (a * b).sum(-1)


def _ray(direction, delta, radius=0):
    """Direct E dyad and curl H at the actual integration points, in wavelengths."""
    square = _dot(delta, delta) + radius**2
    r = np.sqrt(square)
    q = K * r
    phase = np.exp(-1j * q) / r**3
    parallel = (q**2 - 1 - 1j * q)[..., None] * direction
    radial = ((3 + 3j * q - q**2) * _dot(delta, direction) / square)[..., None] * delta
    e = (-1j * ETA / (4 * np.pi * K)) * phase[..., None] * (parallel + radial)
    h = (phase * (1 + 1j * q) / (4 * np.pi))[..., None] * np.cross(direction, delta)
    return e, h


class _Quadrature:
    """Integrate each image segment and each receiver separately in NumPy."""

    def __init__(self, g, soil, trial, order):
        self.wave = g.wavelength.item()
        self.eps = soil[0] - 1j * NEC2.soil_loss * self.wave * soil[1]
        self.centers, self.axes = g.center.numpy(), g.direction.numpy()
        self.radius = g.radius.numpy()
        x, w = np.polynomial.legendre.leggauss(order)
        half = g.length.numpy()[:, None] / 2
        phase = K * half * x
        basis = np.stack([np.ones_like(phase), np.sin(phase), np.cos(phase) - 1], axis=-1)
        values = basis @ trial.numpy()
        self.mean = (w @ values) / 2
        self.weighted = (values * (w * half)[..., None]).reshape(-1, len(half))
        self.xyz = self.centers[:, None] + self.axes[:, None] * (half * x)[..., None]
        self.flip = np.array([1.0, 1.0, -1.0])

    def factors(self, cosine, displacement=None):
        # TM/TE in the convention where both tend to +1 for a perfect mirror.
        root = np.sqrt(self.eps - 1 + cosine**2)
        return (self.eps * cosine - root) / (self.eps * cosine + root), (root - cosine) / (
            root + cosine
        )

    def reflect(self, data, displacement, radius=0, magnetic=False):
        # These oblique wires avoid the vertical-ray degeneracy.
        transverse = np.cross([0, 0, 1], displacement)
        transverse /= np.linalg.norm(transverse, axis=-1, keepdims=True)
        distance = np.sqrt(_dot(displacement, displacement) + radius**2)
        tm, te = self.factors(displacement[..., 2] / distance, displacement)
        if magnetic:
            tm, te = te, tm
        planar = _dot(data, transverse)[..., None] * transverse
        return te[..., None] * planar + tm[..., None] * (data - planar)

    def image_matrix(self):
        points = self.xyz[:, :, None, None, :]
        source = self.xyz * self.flip
        # The matrix uses the testing wire radius in the scalar Green distance.
        a = self.radius[:, None, None, None]
        e, _ = _ray(self.axes[:, None] * self.flip, points - source, a)
        center_ray = points - self.centers[:, None] * self.flip
        projected = _dot(self.reflect(e, center_ray, a), self.axes[:, None, None, None, :])
        # The image contributes +E_image to the integral of minus total E.
        z = projected.reshape(len(self.weighted), -1)
        return self.weighted.conj().T @ z @ self.weighted

    def near(self, coeff, sites=SITES):
        observer = sites[:, None, :] / self.wave
        weighted = (self.weighted @ coeff).reshape(*self.xyz.shape[:2], 1)

        def contribution(mirror):
            delta = observer[:, :, None, :] - self.xyz * mirror
            e, h = _ray(self.axes[:, None] * mirror, delta)
            return (weighted * e).sum(-2), (weighted * h).sum(-2)

        direct = contribution(1)
        image = contribution(self.flip)
        delta = observer - self.centers * self.flip
        return [
            (a - self.reflect(b, delta, magnetic=bool(k))).sum(1) / self.wave
            for k, (a, b) in enumerate(zip(direct, image, strict=True))
        ]

    def far(self, coeff):
        theta, phi = ANGLES
        st, ct, sp, cp = np.sin(theta), np.cos(theta), np.sin(phi), np.cos(phi)
        ray = np.stack([st * cp, st * sp, ct], axis=-1)
        test = np.stack(
            [np.stack([ct * cp, ct * sp, -st], axis=-1), np.stack([-sp, cp, 0 * sp], axis=-1)],
            axis=1,
        )
        weighted = (self.weighted @ coeff).reshape(self.xyz.shape[:2])

        def contribution(mirror):
            phase = _dot(ray[:, None, None, :], self.xyz * mirror)
            moment = (np.exp(1j * K * phase) * weighted).sum(-1) @ (self.axes * mirror)
            return -1j * ETA * K / (4 * np.pi) * _dot(test, moment[:, None, :])

        return contribution(1) - np.column_stack(self.factors(ct)) * contribution(self.flip)


class Reflection(unittest.TestCase):
    def test_exchanging_transmit_and_receive_ports(self):
        # Solve for both columns of the impedance matrix with independent
        # in-phase and opposing voltages. Preserve the original port widths.
        voltage = np.array([[1, 1], [1, -1]])
        prefix = OBLIQUE.split("EX ")[0]
        drives = "".join(f"EX 0 1 3 0 1\nEX 0 2 2 0 {v}\nXQ\n" for v in voltage[1])
        soil = "GN 0 0 0 0 13 .005"
        for ground in ("GN -1", "GN 1", soil):
            text = prefix.replace(soil, ground) + drives + "EN\n"
            for solver in (Collocation(), LineControl(), Galerkin()):
                errors = []
                for parts in (1, 2, 4):
                    first, second = solver.simulate(text, subdivisions=parts).results
                    self.assertFalse(second.execution.matrix_setup)
                    current = np.column_stack(
                        [[p.current for p in r.solution.ports] for r in (first, second)]
                    )
                    z = np.linalg.solve(current.T, voltage.T).T
                    errors.append(abs(z[0, 1] - z[1, 0]) / abs((z[0, 1] + z[1, 0]) / 2))
                with self.subTest(solver=solver.name, ground=ground):
                    if type(solver) is Galerkin or (
                        isinstance(solver, LineControl) and ground != soil
                    ):
                        self.assertLess(max(errors), 1e-10)
                        continue
                    # Record the finite approximation error at the ports.
                    # Both collocation and the GN 0 center-ray rule contribute.
                    if ground == soil:
                        expected = 1.46178e-4 if isinstance(solver, LineControl) else 2.28051e-2
                        self.assertAlmostEqual(errors[0] / expected, 1.0, delta=1e-4)
                    self.assertGreater(errors[0], 0)
                    self.assertLess(errors[1], 0.3 * errors[0])
                    self.assertLess(errors[2], 0.3 * errors[1])

    def test_vertical_contact_has_one_normal_incidence_factor(self):
        # Every image ray is vertical, even at the grounded end. Use
        # the same connected trial space for all three matrix evaluations.
        deck, _ = _decks(MONOPOLE)
        pec, _ = _prepare(deck)
        soil, _ = _prepare(deck.replace("GN 1", "GN 0 0 0 0 13 .005"))
        free = Plan(replace(pec.plan.m, ground=-1, ge=0))

        def matrix(plan):
            return wire_matrix(plan, pec.geometry, pec.trial)[0].numpy()

        direct = matrix(free)
        index = np.sqrt(13 - 1j * NEC2.soil_loss * pec.geometry.wavelength.item() * 0.005)
        expected = direct + (index - 1) / (index + 1) * (matrix(pec.plan) - direct)
        np.testing.assert_allclose(matrix(soil.plan), expected, rtol=1e-9, atol=1e-10)

    def test_gn0_matrix_port_and_field_integrals(self):
        for data in (OBLIQUE, OBLIQUE.replace("13 .005", "3 0")):
            model = parse_program(data).executions[0].model
            system, response = _prepare(data)
            plan, g = system.plan, system.geometry
            free = Plan(replace(plan.m, ground=-1, ge=0), kh=None)
            trial = system.trial
            direct = wire_matrix(free, g, trial)[0].numpy()
            matrix, mean = wire_matrix(plan, g, trial)
            first = _Quadrature(g, model.soil, trial, 12)
            ref = _Quadrature(g, model.soil, trial, 20)
            delta = ref.image_matrix()
            np.testing.assert_allclose(first.image_matrix(), delta, rtol=1e-10, atol=1e-12)
            # Check both directional evaluations before their reciprocal average.
            U = trial.flatten(0, 1)
            raw = U.mH @ assembly._ground(plan, g, 12) @ U
            np.testing.assert_allclose(raw, delta, rtol=1e-8, atol=1e-10)
            delta = (delta + delta.T) / 2
            np.testing.assert_allclose(matrix.numpy() - direct, delta, rtol=1e-8, atol=1e-10)
            np.testing.assert_allclose(mean.numpy(), ref.mean, rtol=1e-10, atol=1e-12)
            section, weights = next(system.cells.weights((system.cells.voltage_on_segment(3, 1),)))
            drive = weights @ ref.mean[section]
            coeff = np.linalg.solve(direct + delta, drive.conj())
            currents = trial[:, 0].numpy() @ coeff
            np.testing.assert_allclose(
                response._abc[0] + response._abc[2], currents, rtol=1e-8, atol=1e-13
            )
            np.testing.assert_allclose(response.port_currents_a[0], drive @ coeff, rtol=1e-9)
            actual = np.column_stack(response.far_field(*torch.from_numpy(ANGLES)))
            np.testing.assert_allclose(actual, ref.far(coeff), rtol=1e-9, atol=1e-12)
            # The last point is beyond the ordinary NEC-2 cutoff. Integrated
            # projection must retain the ground and disable that approximation.
            for kind, expected in zip(("E", "H"), ref.near(coeff), strict=True):
                observed = response.near_field(SITES, kind)
                self.assertLess(
                    np.linalg.norm(observed - expected) / np.linalg.norm(expected), 1e-6
                )
                np.testing.assert_allclose(observed[-1], expected[-1], rtol=1e-4, atol=1e-9)
            self.assertIsNone(plan.kh)
            with self.assertRaisesRegex(ValueError, "below ground"):
                response.near_field(np.array([[0, 0, -0.01]]), "E")

    def test_high_conductivity_limit_away_from_grazing(self):
        def measurements(ground):
            _, response = _prepare(OBLIQUE.replace("GN 0 0 0 0 13 .005", ground))
            return [
                response.port_currents_a.numpy(),
                response.segment_currents_a.numpy(),
                np.column_stack(response.far_field(*torch.from_numpy(ANGLES))),
                response.near_field(SITES, "E"),
                response.near_field(SITES, "H"),
            ]

        pec = measurements("GN 1")
        coarse = measurements("GN 0 0 0 0 13 1e6")
        fine = measurements("GN 0 0 0 0 13 1e14")
        for a, b, c in zip(coarse, fine, pec, strict=True):
            self.assertLess(np.linalg.norm(b - c) / np.linalg.norm(c), 1e-6)
            self.assertLess(np.linalg.norm(b - c), 1e-3 * np.linalg.norm(a - c))

    def test_height_and_frequency_derivatives_on_fixed_cuts(self):
        for data in (OBLIQUE, OBLIQUE.replace("GN 0 0 0 0 13 .005", "GN 1")):
            event = parse_program(data).executions[0]
            wires = _wires(event.model)
            cuts = Sampling.from_counts((5, 3), 1)
            feed = cuts.voltage_on_segment(3, 1)

            def measure(x):
                shift = x.new_tensor([0, 0, 1]) * x[0]
                body = replace(wires, points_m=tuple(p + shift for p in wires.points_m))
                trial = Galerkin().prepare(
                    body,
                    cuts,
                    x[1] * 1e6,
                    conditions=_conditions(event, cuts, grids={}, dialect="free"),
                )
                response = trial.excite((feed,))
                et, ep = response.far_field(*torch.from_numpy(ANGLES))
                z = 1 / response.port_currents_a[0]
                return torch.stack((z.real, z.imag, et.real.sum(), ep.imag.sum()))

            start = torch.tensor([0.0, 287.3], dtype=torch.float64, requires_grad=True)
            self.assertTrue(
                torch.autograd.gradcheck(measure, start, eps=1e-5, atol=2e-5, rtol=1e-4)
            )
