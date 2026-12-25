"""Wire cross blocks against the sampled near field of the other body.

Reversing a block gives the reaction of each wire basis function with the
field of the body's currents. That equals minus the tangential electric
field of those currents integrated along the wire axis, which fields.near
evaluates independently of the tested kernels.
"""

from unittest import TestCase
from unittest.mock import patch

import numpy as np
import torch
from torch.autograd.functional import jacobian

from antsolve import DefaultSolver
from antsolve.solvers.joint import (
    TubePath,
    _system,
    _wire,
    _wire_round,
    _wire_solid,
    cube,
    fields,
    mesh,
)
from antsolve.solvers.joint.types import ETA, K_PER_HZ, Currents
from antsolve.solvers.problem import Conditions, Sampling, Wires

HZ = 3e8
K = HZ * K_PER_HZ
ORDER = 12
TOLERANCE = 2e-4
ZERO = torch.zeros(3, dtype=torch.float64)


def real(*x):
    return torch.tensor(x, dtype=torch.float64)


def coefficients(n):
    rng = np.random.default_rng(20261225)
    return torch.from_numpy(rng.normal(size=(n, 2)) @ np.array([1.0, 1j]))


def span(center, tangent, length, k):
    """Eight Gauss nodes of the local A, B, C shapes on one straight interval in metres."""
    x, w = np.polynomial.legendre.leggauss(8)
    s, w = torch.from_numpy(0.5 * length * x), torch.from_numpy(0.5 * length * w)[:, None]
    zero, phase = torch.zeros_like(s), k * s
    current = w * torch.stack((zero + 1, phase.sin(), phase.cos() - 1), -1)
    charge = w * torch.stack((zero, phase.cos(), -phase.sin()), -1)
    points = center + s[:, None] * tangent
    return _wire.Samples(points[None], tangent[None], current[None], charge[None])


def bubble_entry(radius, panel, center, k):
    """Constant wire shape against the middle bubble of three z panels, in ohms.

    The wire is as long as one panel and parallel to the tube, whose middle
    panel is centered on the origin with e1 along x. With m=0 the bubbles
    are the last three rows.
    """
    path = TubePath((0, 0, -1.5 * panel), (0, 0, 1), (1, 0, 0))
    tube = path.line(3 * panel, 3).tube(radius, m=0)
    return _wire_round.cross(tube, span(center, real(0, 0, 1), panel, k), k)[tube.n - 2, 0, 0]


class WireReaction(TestCase):
    @classmethod
    def setUpClass(cls):
        # One skew wire of five intervals, several panel lengths from both bodies.
        wire = Wires(
            (real(0.02, -0.11, -0.07), real(0.09, 0.10, 0.12)), ((0, 1),), (real(5e-4)[0],)
        )
        cls.system = DefaultSolver().prepare(
            wire,
            Sampling.from_counts((5,), 1),
            HZ,
            conditions=Conditions(jump_positions=()),
            retain=True,
        )
        cls.samples = _wire.samples(cls.system, ORDER)

    def block(self, kernel, body):
        return _wire.lift(self.system, kernel(body, self.samples, K, order=ORDER))

    def field_test(self, body):
        """Minus the field of the body's currents tested with each wire basis function."""
        s = self.samples
        e = fields.near((body,), K, s.points.reshape(-1, 3))[0].reshape(s.points.shape)
        along = (e * s.tangent[:, None]).sum(-1)
        local = (along[..., None] * s.current).sum(1)
        return -_wire.lift(self.system, local[None])[0]

    def compare(self, reaction, body):
        expected = self.field_test(body)
        norm = torch.linalg.vector_norm
        self.assertLess((norm(reaction - expected) / norm(expected)).item(), TOLERANCE)

    def test_arc_tube(self):
        # Six panels: a line, a quarter turn toward the wire, a line.
        path = TubePath((-0.2, 0.0, -0.1), (0, 0, 1), (1, 0, 0))
        path.line(0.06, 2)
        path.arc(0.05, (1, 0, 0), 2)
        path.line(0.06, 2)
        tube = path.tube(0.004, m=1)
        back = _system.reverse(self.block(_wire_round.cross, tube), dielectric=False)
        y = coefficients(tube.n)
        self.compare(back @ y, Currents(tube, ZERO, y))

    def test_solid_electric_and_magnetic(self):
        solid = cube((0.22, 0.02, 0.01), 0.08, 1)
        _wire_solid.check_clearance(self.system, solid)
        back = _system.reverse(self.block(_wire_solid.cross, solid), dielectric=True)
        y = coefficients(solid.n)
        zero = torch.zeros_like(y)
        # J alone, then M / ETA alone. The latter carries the magnetic sign.
        for j, m in ((y, zero), (zero, y)):
            with self.subTest(magnetic=m is y):
                self.compare(back @ torch.cat((j, m)), Currents(solid, ZERO, j, m))

    def test_span_close_above_large_faces(self):
        # A 2 mm span along +x, 1.2 mm above two 40 mm faces of a pyramid that
        # share edge BC. Reference in ohms for the constant shape and flux out
        # of face ABC: a seven point degree five rule on 256**2 congruent
        # subtriangles of each incident face, 8 Gauss nodes on the span. It
        # moved 5.5e-11 relatively from 128**2 and 3.6e-12 with 64 wire nodes.
        reference = 2.78952022968 - 0.000158490246j
        a = 0.38069040696
        corners = np.array(
            [(0, 0.04, 0), (-0.04, 0, 0), (0.04, 0, 0), (0, -0.04, 0), (0, 0, -0.03)], dtype=float
        )
        faces = np.array([[0, 1, 2], [3, 2, 1], [1, 0, 4], [0, 2, 4], [2, 3, 4], [3, 1, 4]])

        def entries(turn, height):
            """Electric and magnetic reaction of the constant shape on edge BC."""
            solid = mesh.surface(corners, np.roll(faces, turn, axis=1), closed=True)
            # Rolling moves corner A of face ABC to local index turn. The sign
            # of its label refers the edge flux to the direction out of ABC.
            label = int(solid.mapping[0, turn])
            edge = abs(label) - 1
            center = real(0.04 * (1 - a) * (1 - 2 * a), 0.04 * a, 0) + height * real(0, 0, 1)
            wire = span(center, real(1, 0, 0), 2e-3, K)
            rows = _wire_solid.cross(solid, wire, K, order=8)[:, 0, 0]
            return (1 if label > 0 else -1) * torch.stack((rows[edge], rows[solid.n + edge]))

        height = torch.tensor(1.2e-3, dtype=torch.float64)
        for turn in range(3):
            with self.subTest(turn=turn):
                magnetic = entries(turn, height)[1].item()
                self.assertLess(abs(magnetic - reference), 1e-5 * abs(reference))
        # The step is small enough to stay on one side of any distance threshold.
        step = 1e-7
        slope = torch.view_as_complex(
            jacobian(lambda z: torch.view_as_real(entries(0, z)), height)
        )
        numeric = (entries(0, height + step) - entries(0, height - step)) / (2 * step)
        self.assertTrue(torch.allclose(slope, numeric, rtol=1e-6, atol=0))

    def test_filament_beside_thin_tube(self):
        # 300 MHz, tube radius 0.08 mm, 50 mm panels, wire axis 0.55 mm from
        # the tube axis. References are Im(entry in ohms) / (k ETA L / (4 pi)),
        # a pure number, for the wire aligned with the middle panel and
        # shifted 25 mm along z. Method: the analytic primitive of 1/R along
        # the wire plus a 32 point Gauss rule for the smooth remainder, panel
        # integration graded in 16 point pieces toward the wire ends, and 64
        # azimuths. A second computation agreed to 4e-7 relatively. The
        # aligned value cannot exceed the analytic bound 6.23.
        panel = 0.05
        scale = K * ETA * panel / (4 * np.pi)

        def entry(shift, distance):
            center = distance * real(1, 0, 0) + real(0, 0, shift)
            return bubble_entry(8e-5, panel, center, K).imag / scale

        distance = torch.tensor(5.5e-4, dtype=torch.float64)
        for shift, reference in ((0.0, 5.81738465), (0.025, 3.43382407)):
            with self.subTest(shift=shift):
                self.assertLess(abs(entry(shift, distance).item() - reference), 1e-5 * reference)
        step = 2e-7
        slope = jacobian(lambda d: entry(0.0, d), distance)
        numeric = (entry(0.0, distance + step) - entry(0.0, distance - step)) / (2 * step)
        self.assertTrue(torch.allclose(slope, numeric, rtol=1e-6, atol=0))

    def test_filament_beside_wide_ring(self):
        # 435 MHz, tube radius 10 mm, 0.1 mm panels, wire aligned with the
        # middle panel 0.05 mm outside the surface. Reference entry in ohms:
        # the same 8 by 8 Gauss nodes along both axes with a sinh scaled
        # azimuthal rule converged to machine precision. Its static part was
        # checked against complete elliptic integrals by the arithmetic
        # geometric mean. The entry is independent of the wire azimuth, here
        # on a default ring node and midway between two.
        reference = 1.65651e-05 + 0.000415597j
        k = 435e6 * K_PER_HZ
        for degrees in (0.0, 9.0):
            with self.subTest(degrees=degrees):
                turn = np.deg2rad(degrees)
                center = 0.01005 * real(np.cos(turn), np.sin(turn), 0)
                value = bubble_entry(0.01, 1e-4, center, k).item()
                for part, exact in ((value.real, reference.real), (value.imag, reference.imag)):
                    self.assertLess(abs(part - exact), 1e-5 * abs(exact))

    def test_gap_of_nearly_parallel_segments(self):
        # A 1 m axis along x and two filaments 0.5 microradians from it. The
        # first converges in the xy plane and is nearest at its far end,
        # 1.0005 mm away. The second crosses 1 mm above the middle of the axis.
        a, b = np.zeros((2, 3)), np.tile((1.0, 0.0, 0.0), (2, 1))
        c = np.array([(0.0, 1.001e-3, 0.0), (0.0, -2.5e-7, 1e-3)])
        d = np.array([(1.0, 1.0005e-3, 0.0), (1.0, 2.5e-7, 1e-3)])
        np.testing.assert_allclose(_wire_round._gap(a, b, c, d), (1.0005e-3, 1e-3), rtol=1e-12)

    def test_refinement_work_limit(self):
        # The wide ring above needs about 4096 angles on each of its nearest
        # cells. A lowered limit stops the plan before any kernel is built.
        center = real(0.01005, 0, 0)
        with (
            patch.object(_wire_round, "_MAX_KERNELS", 100_000),
            self.assertRaisesRegex(ValueError, "close or electrically long.*limit of 100000"),
        ):
            bubble_entry(0.01, 1e-4, center, 435e6 * K_PER_HZ)
