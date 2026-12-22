"""Planar layers in the surface solver. Peak phasors use exp(+j omega t)."""

from math import pi
import unittest

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.design import PerfectGround, Soil
from antsolve.solvers.joint import GroundLayer, LayeredGround, _spectrum, round_dipole, sheet
from antsolve.solvers.joint._earth import Earth
from antsolve.solvers.joint.types import ETA, K_PER_HZ

HZ = 2450e6
WALL = GroundLayer(0.002, 3.7)
LIQUID = Soil(37.9, 1.85)
TANK = LayeredGround((WALL,), LIQUID)


def medium(ground, hz=HZ):
    return Earth.make(ground, hz, 10).eps


def independent(ground, mu):
    """Sum the multiple reflections at each boundary, starting at the bottom."""
    layers = ground.layers
    media = (*layers, ground.substrate)
    eps = [1] + [m.epsilon_r - 1j * 59.96 * (299.8e6 / HZ) * m.conductivity_s_per_m for m in media]
    roots = [mu]
    for e in eps[1:]:
        b = np.sqrt(e - 1 + mu**2)
        roots.append(np.where(b.imag > 0, -b, b))
    results = []
    for tm in (False, True):
        y = [b / e if tm else b for e, b in zip(eps, roots, strict=True)]
        net = 0
        for i in range(len(layers), -1, -1):
            front = (y[i] - y[i + 1]) / (y[i] + y[i + 1])
            if i < len(layers):
                kd = K_PER_HZ * HZ * layers[i].thickness_m
                net = net * np.exp(-2j * kd * roots[i + 1])
            net = (front + net) / (1 + front * net)
        results.append(net)
    return np.column_stack(results)


class Layers(unittest.TestCase):
    def test_fixed_passive_media(self):
        for values in (
            (-1, 3.7),
            (0.002, 0.9),
            (0.002, 3.7, -1e-15),
            (True, 3.7),
            (0.002, 3.7, float("inf")),
            (0.002, torch.tensor(3.7, requires_grad=True)),
        ):
            with self.subTest(values=values), self.assertRaises(ValueError):
                GroundLayer(*values)
        for layers, base in (
            ((WALL,), PerfectGround()),
            ((WALL,), Soil(0.5, 0)),
            ((LIQUID,), LIQUID),
            (WALL, LIQUID),
            ((WALL, GroundLayer(0.001, 2)), LIQUID),
            ((WALL,), Soil(2, 0)),
        ):
            with self.subTest(layers=layers, base=base), self.assertRaises(ValueError):
                LayeredGround(layers, base)

    def test_homogeneous_and_split_layer_limits(self):
        for layers in ((), (GroundLayer(0, 80),), (GroundLayer(0.5, 37.9, 1.85),)):
            self.assertEqual(medium(LayeredGround(layers, LIQUID)), medium(LIQUID))
        half = GroundLayer(0.001, 3.7)
        self.assertEqual(
            medium(LayeredGround((half, GroundLayer(0, 1), half), LIQUID)), medium(TANK)
        )

    def test_reflection_and_power_on_both_axes(self):
        mu = np.r_[np.linspace(0, 1, 75), -1j * np.geomspace(1e-8, 500, 100)]
        for ground in (
            TANK,
            LayeredGround((WALL, GroundLayer(0.005, 8, 0.12)), LIQUID),
            LayeredGround((WALL,), Soil(15, 0)),
        ):
            r, w = _spectrum.fresnel(medium(ground), mu)
            self.assertTrue((w >= 0).all())
            np.testing.assert_allclose(r, independent(ground, mu), atol=2e-14, rtol=2e-14)
            np.testing.assert_allclose(w[:75], 1 - abs(r[:75]) ** 2, atol=2e-15)
            np.testing.assert_allclose(w[75:], -2 * r[75:].imag, atol=2e-15)

    def test_weak_contrast_below_an_air_spacer(self):
        air = GroundLayer(0.002, 1)
        substrate = Soil(1 + 2**-52, 0)
        ground = LayeredGround((air,), substrate)
        mu = np.array([1, 0.6, 0.2, -0.3j, -1j, -5j])
        r, _ = _spectrum.fresnel(medium(ground), mu)
        bare, _ = _spectrum.fresnel(medium(substrate), mu)
        phase = np.exp(-2j * K_PER_HZ * HZ * air.thickness_m * mu[:, None])
        np.testing.assert_allclose(r, bare * phase, rtol=1e-13, atol=0)
        n, e = Earth.make(ground, HZ, 10).reflect(((0, 0, 1), (1, 0, 0)))
        np.testing.assert_array_equal(n, [0, 0, -1])
        np.testing.assert_allclose(e[0], r[0, 0], rtol=1e-13, atol=0)

    def test_regular_at_slab_cutoff_and_large_attenuation(self):
        film = GroundLayer(0.004, 5)
        mu = -2j
        eps, kd = medium(LIQUID), K_PER_HZ * HZ * film.thickness_m
        b = np.sqrt(eps - 1 + mu**2)
        load = np.array([b, b / eps])
        y = load / (1 + 1j * kd * np.array([1, 5]) * load)
        r, w = _spectrum.fresnel(medium(LayeredGround((film,), LIQUID)), [mu, -2e6j])
        np.testing.assert_allclose(r[0], (mu - y) / (mu + y), atol=1e-15, rtol=1e-15)
        np.testing.assert_array_equal(w[1], 0)
        opaque = GroundLayer(50, 4, 0.8)
        mu = [0, 0.3, 1, -1j, -120j]
        r, w = _spectrum.fresnel(medium(LayeredGround((opaque,), LIQUID)), mu)
        expected, power = _spectrum.fresnel(medium(Soil(4, 0.8)), mu)
        np.testing.assert_allclose(r, expected, atol=1e-15)
        np.testing.assert_allclose(w, power, atol=1e-15)

    def test_narrow_tm_resonance(self):
        # Stress the grid with a highly conducting load. The TM peak
        # lies near x=0.0755 and has a half width of about 8.5e-6.
        ground = LayeredGround((WALL,), Soil(13, 1e9))
        eps, k, height = medium(ground), K_PER_HZ * HZ, 0.035
        body = sheet((0, 0, height), 0.004, 1)
        value = 0j
        for batch in _spectrum.batches((body,), k, eps, ((0, 0, 0),), 10):
            if batch.evanescent:
                r, _ = _spectrum.fresnel(eps, batch.mu)
                value += (batch.weights * np.exp(-2j * k * height * batch.mu)) @ r[:, 1]
        # Independent quadrature in t, x = center + width*sinh(t).
        # Center on the pole of the perfect-conductor limit. The scale
        # comes from the finite substrate impedance.
        center, width = 0.0, abs(eps.substrate) ** -0.5
        for _ in range(6):
            b = np.sqrt(WALL.epsilon_r - 1 - center**2)
            center = b / WALL.epsilon_r * np.tan(k * WALL.thickness_m * b)
        low, high = np.arcsinh((np.array([0, 20]) - center) / width)
        edges = np.linspace(low, high, 33)
        t, w = np.polynomial.legendre.leggauss(20)
        step = (high - low) / 64
        nodes = (edges[:-1, None] + step * (1 + t)).ravel()
        x = center + width * np.sinh(nodes)
        dx = width * np.cosh(nodes) * step * np.tile(w, 32)
        expected = (dx * np.exp(-2 * k * height * x)) @ independent(ground, -1j * x)[:, 1]
        self.assertLess(abs(value - expected), 5e-9)

    def test_thick_air_layer_moves_the_reflection_plane(self):
        # Many propagating fringes. The stack and the translated source
        # use different angular grids, including different tail lengths.
        air = GroundLayer(1.2, 1)
        hz = 300e6
        ground = LayeredGround((air,), LIQUID)
        height = 0.16
        body = sheet((0, 0, height), 0.04, 1)

        def integral(material, shift):
            eps = medium(material, hz)
            k = K_PER_HZ * hz
            result = np.zeros(2, dtype=complex)
            for batch in _spectrum.batches((body,), k, eps, ((0, 0, shift),), 12):
                r, _ = _spectrum.fresnel(eps, batch.mu)
                phase = np.exp(-2j * k * (height + shift) * batch.mu)
                w = batch.weights * (1j if batch.evanescent else 1)
                result += (phase * w) @ r
            return result

        np.testing.assert_allclose(
            integral(ground, 0), integral(LIQUID, air.thickness_m), atol=2e-10, rtol=1e-8
        )


def antenna():
    return round_dipole((-0.15, 0, 0.24), (0.15, 0, 0.24), 0.002, 0.012, m=0, arm=5, parts=2)


class Assembly(unittest.TestCase):
    def test_liquid_dipole(self):
        # Nominal 2450 MHz setup in research/validation/liquid/tank.csv.
        # Axis to liquid is 10 mm, including the 2 mm wall below z=0.
        port = round_dipole(
            (-0.02575, 0, 0.008), (0.02575, 0, 0.008), 0.0018, 0.002, m=0, arm=12, parts=2
        )
        tx = DefaultSolver().solve_surfaces(port, frequency_hz=HZ, ground=TANK)
        independent_z = 40.58727206746344 - 2.8159420984409773j
        self.assertLess(abs(tx.impedance.item() - independent_z), 0.06)
        split = tx.power_split(order=12)
        for part in (split.radiated, split.ground_propagating, split.ground_evanescent):
            self.assertGreater(part.item(), 0)
        self.assertAlmostEqual((split.total / tx.accepted_power).item(), 1, delta=5e-6)

    def test_reception_and_zenith_derivative(self):
        cover = LayeredGround((GroundLayer(0.02, 2.8, 0.001), WALL), Soil(13, 0.005))
        model = DefaultSolver().prepare_surfaces(antenna(), frequency_hz=380e6, ground=cover)
        tx = model.solve()
        n = torch.tensor([0.36, 0.48, 0.8], dtype=torch.float64)
        e = torch.tensor([0.8 + 0.48j, -0.6 + 0.64j, -0.6j], dtype=torch.complex128)
        rx = model.solve(voltage=0, incident=(n, e))
        observed = tx.far_field(n[None])[0] @ e
        torch.testing.assert_close(
            observed, -1j * tx.k * ETA / (4 * pi) * rx.current, atol=2e-10, rtol=1e-7
        )

        def at(angle):
            n = torch.stack((angle.sin(), 0 * angle, angle.cos()))
            return torch.view_as_real(tx.far_field(n[None]))

        for angle in (0.0, 0.37):
            a, h = n.new_tensor(angle), 1e-5
            slope = torch.func.jacrev(at)(a)
            torch.testing.assert_close(torch.func.jacfwd(at)(a), slope, atol=1e-12, rtol=1e-10)
            torch.testing.assert_close(
                slope, (at(a + h) - at(a - h)) / (2 * h), atol=2e-10, rtol=5e-8
            )

    def test_layered_illumination_and_height_derivative(self):
        ground = LayeredGround((GroundLayer(0.001, 2.5, 0.2), WALL), LIQUID)
        # TE and TM simultaneously, relative to the plane of incidence.
        earth = Earth.make(ground, HZ, 10)
        for mu in (0, 0.4, 1):
            u = np.sqrt(1 - mu**2)
            _, field = earth.reflect(((u, 0, mu), (mu, 1j, -u)))
            rs, rp = independent(ground, np.array([mu + 0j]))[0]
            np.testing.assert_allclose(field, (-mu * rp, 1j * rs, -u * rp), atol=1e-14)

        model = DefaultSolver().prepare_surfaces(antenna(), frequency_hz=380e6, ground=ground)

        def watts(height):
            tx = model.solve(shifts=((0, 0, height),))
            return tx.power_split(order=10).ground

        height = torch.zeros((), dtype=torch.float64, requires_grad=True)
        (slope,) = torch.autograd.grad(watts(height), height)
        step = 2e-5
        estimate = (watts(step) - watts(-step)) / (2 * step)
        torch.testing.assert_close(slope, estimate, atol=1e-9, rtol=2e-5)

    def test_air_spacer_placement_and_fields(self):
        air = GroundLayer(0.03, 1)
        points = torch.tensor([[0.05, 0.03, 0.17], [0.2, 0.08, 0.53]], dtype=torch.float64)
        shift = points.new_tensor([0, 0, air.thickness_m])
        over = DefaultSolver().solve_surfaces(
            antenna(), frequency_hz=380e6, ground=LayeredGround((air,), LIQUID), ground_order=12
        )
        moved = DefaultSolver().solve_surfaces(
            antenna(), frequency_hz=380e6, ground=LIQUID, shifts=(shift,), ground_order=12
        )
        torch.testing.assert_close(over.impedance, moved.impedance, rtol=1e-7, atol=1e-8)
        torch.testing.assert_close(
            over.near_field(points), moved.near_field(points + shift), rtol=1e-7, atol=1e-9
        )
        with self.assertRaisesRegex(ValueError, "above"):
            over.near_field([[0, 0, -0.001]])
