"""Direct integration of the joined square and electric/magnetic block controls."""

from dataclasses import replace
import unittest

import numpy as np
import torch

from compatibility import patch_join
from experiments.galerkin import sinusoidal
from experiments.solvers import Galerkin, contact, surfaces
from experiments.solvers.deck import _conditions, _wires
from experiments.solvers.problem import Sampling
from necneo import parse_program
from necneo.kernels import mixed
from tests.test_solver_ground import _prepare
from tests.test_solver_ground_reflection import _Quadrature, _ray


def _dyad_contact(g, surface, points, order):
    """Integrate the PCINT electric dyad directly over a tensor product grid.

    No integration by parts, triangle mapping or charge extraction. This
    fixture touches the first endpoint on the second face of the cube.
    """
    d = np.sqrt(surface.area[1].item()) / 2
    axis = surface.tangent[1].numpy()
    origin = surface.center[1:5].mean(0).numpy()
    a = g.radius[0].item()
    x, w = np.polynomial.legendre.leggauss(order)
    upper = np.arcsinh(2 * d / a)
    weight = w * upper * a * np.cosh(x * upper)
    nodes = a * np.sinh(x * upper)
    u, v = (t.flatten() for t in np.meshgrid(nodes, nodes, indexing="ij"))
    delta = points.numpy()[:, None] - (origin + np.column_stack((u, v)) @ axis)
    projection = []
    for vector in axis:
        e, _ = _ray(vector, delta, a)
        projection.append(e @ g.direction[0].numpy())
    field = np.stack(projection, -1) * np.outer(weight, weight).reshape(1, -1, 1)
    basis = np.stack(
        [(d + u) * (d + v), (d - u) * (d + v), (d - u) * (d - v), (d + u) * (d - v)], axis=1
    ) / (4 * d * d)
    regular = np.einsum("rst,sk->rkt", field, basis)
    aa, bb, cc, dd = basis.T
    denom = 2 * np.pi * (u * u + v * v)
    radial = np.column_stack(
        (
            u / denom - (aa - bb - cc + dd) / (4 * np.pi * d),
            v / denom - (aa + bb - cc - dd) / (4 * np.pi * d),
        )
    )
    singular = (field * radial).sum((1, 2))
    return regular, singular


def _samples(system):
    g = system.geometry
    end = g.center[0] - g.direction[0] * g.length[0] / 2
    radii = g.radius[0] * g.radius.new_tensor([0.03, 0.2, 1, 2, 25, 50, 200])
    return end + g.direction[0] * radii[:, None]


class ContactTests(unittest.TestCase):
    def test_joined_wire_radius_derivative_on_fixed_cuts(self):
        event = parse_program(patch_join.deck("up", True)).executions[0]
        cuts = Sampling.from_counts((7,), 1)
        body = _wires(event.model)
        settings = _conditions(event, cuts, {}, "free")
        drive = cuts.voltage_on_segment(4, 1)

        def impedance(scale):
            wire = replace(body, radii_m=(body.radii_m[0] * scale,))
            system = Galerkin().prepare(wire, cuts, event.model.f * 1e6, conditions=settings)
            return 1 / system.excite((drive,)).port_currents_a[0]

        x = torch.tensor(1.0, dtype=torch.float64, requires_grad=True)
        self.assertTrue(torch.autograd.gradcheck(impedance, x, eps=1e-4, atol=1e-5, rtol=1e-5))

    def test_contact_from_inside_one_radius_to_two_hundred_radii(self):
        system, _ = _prepare(patch_join.deck("up", True))
        points = _samples(system)
        g, p = system.geometry, system.surface
        actual = contact.project(system.plan, g, p, 0, -1, 1, 0, points)
        reference = _dyad_contact(g, p, points, 96)
        coarse = _dyad_contact(g, p, points, 72)
        for a, b, c in zip(actual, reference, coarse, strict=True):
            np.testing.assert_allclose(b, c, rtol=1e-6, atol=1e-9)
            np.testing.assert_allclose(a, b, rtol=1e-6, atol=1e-9)

    def test_midpoint_source_limit(self):
        system, _ = _prepare(patch_join.deck("up", True))
        points = _samples(system)
        plan, g, p = system.plan, system.geometry, system.surface
        actual = contact.project(plan, g, p, 0, -1, 1, 0, points)

        def midpoint(point):
            test = replace(g, center=point[None], direction=g.direction[:1])
            return mixed._contact(plan, test, p, 0, 1)

        # The historical grid approximates the distant source moment.
        # Near the join it misses the charge at the center.
        _, near = midpoint(points[1])
        _, far = midpoint(points[-1])
        self.assertLess(abs(near / actual[1][1]), 0.1)
        self.assertLess(abs(far / actual[1][-1] - 1), 0.05)


# Mixed oblique wire and square away from contact at λ ≈ 2.5 m.
SEPARATED = """CE
GW 1 7 -.3 .1 .31 .31 -.08 .47 .002
SP 0 1 -.1 -.1 0 .1 -.1 0
SC 0 1 .1 .1 0
GE
FR 0 1 0 0 120
EX 0 1 4 0 1
XQ
EN
"""


def _blocks(system, order):
    """Integrate an electric dipole and a line of current elements in SI."""
    g, p = system.geometry, system.surface
    ref = _Quadrature(g, system.plan.soil, system.trial, order)
    points = ref.xyz.reshape(-1, 3)
    axis = np.repeat(ref.axes, order, axis=0)
    r = points - p.center[0].numpy()
    row = []
    for tangent in p.tangent[0].numpy():
        e, _ = _ray(tangent, r)
        row.append((e * axis).sum(1) * p.area[0].item())
    # Voltage tests integrate in metres. H from an ampere of wire
    # current scales inversely with wavelength for normalized lengths.
    electric = -ref.wave * ref.weighted.conj().T @ np.column_stack(row)
    _, h = _ray(axis, -r)
    magnetic = p.tests[0].numpy() @ h.T @ ref.weighted / ref.wave
    return electric, magnetic


class BlockTests(unittest.TestCase):
    def test_cross_blocks_use_independent_measurements_and_units(self):
        system, _ = _prepare(SEPARATED)
        g, p = system.geometry, system.surface
        wire, _ = sinusoidal.galerkin_matrix(system.plan, g, system.trial)
        full = surfaces.assemble(system.plan, g, p, system.trial, wire)
        n = system.plan.n
        electric, magnetic = _blocks(system, 20)
        np.testing.assert_allclose(full[:n, n:], electric, rtol=1e-8, atol=1e-11)
        np.testing.assert_allclose(full[n:, :n], magnetic, rtol=1e-5, atol=1e-10)
        np.testing.assert_array_equal(full[n:, n:], np.diag([-0.5, 0.5]))
