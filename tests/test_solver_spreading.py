"""Current spreading from a wire attachment across neighbouring rectangular cells."""

from math import pi
from types import SimpleNamespace
import unittest

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.solvers import contact
from tests.test_solver_ground_reflection import _ray


def _points(values):
    return torch.tensor(values, dtype=torch.float64)


class Spreading(unittest.TestCase):
    def test_two_tangents_and_radial_remainder_by_direct_dyad_integration(self):
        # A rectangle next to an attached wire. Probe on the source axis
        # and from an inclined neighbouring wire. Coordinates in wavelengths.
        origin = _points([0, 0, 0])
        frame = _points([[1, 0, 0], [0, 1, 0]])
        center = _points([0.024, 0.001, 0])
        half = _points([0.014, 0.009])
        p = SimpleNamespace(center=center[None], tangent=frame[None])
        u = _points([[0, 0, 1], [0.6, 0, 0.8]])
        g = SimpleNamespace(direction=u, radius=_points([0.001, 0.0013]))
        x, w = np.polynomial.legendre.leggauss(32)
        grid = np.stack(np.meshgrid(x, x, indexing="ij"), -1).reshape(-1, 2)
        q = center.numpy() + (grid * half.numpy()) @ frame.numpy()
        area = np.outer(w, w).ravel() * half.prod().item()

        def radial(r):
            return r / (2 * pi * (r * r).sum(-1, keepdims=True))

        vectors = (*frame.numpy(), radial(q) - radial(center.numpy()))
        for receiver in (0, 1):
            obs = u[receiver] * _points([[0.0001], [0.002], [0.014], [0.06]])
            actual = contact._rectangle(
                g, p, receiver, obs, torch.tensor([0]), origin, half[None], 16
            )
            expected = []
            for current in vectors:
                e, _ = _ray(current, obs.numpy()[:, None] - q, g.radius[receiver].item())
                expected.append((e @ u[receiver].numpy()) @ area)
            np.testing.assert_allclose(actual[:, 0], np.stack(expected, -1), atol=2e-8, rtol=1e-8)

    def test_does_not_cross_an_air_gap_or_an_edge_of_the_box(self):
        centers = [
            [x, y, 0] for x, y in ((0.25, 0.25), (-0.25, 0.25), (-0.25, -0.25), (0.25, -0.25))
        ]
        centers.extend([[1.5, 0, 0], [3, 0, 0], [4.1, 0, 0], [0, 1, 0.2], [-1, -1, 0]])
        frame = _points([[1, 0, 0], [0, 1, 0]])
        p = SimpleNamespace(
            center=_points(centers),
            tangent=frame.expand(len(centers), 2, 3),
            area=_points([0.25] * 4 + [2.0, 1.0, 1.0, 1.0, 1.0]),
            aspect=(1.0,) * 4 + (2.0, 1.0, 1.0, 1.0, 1.0),
        )
        ((_, idx, origin, half, _),) = contact.regions(p, ((1, -1, 1),))
        self.assertEqual(idx.tolist(), [4, 5])
        torch.testing.assert_close(half, _points([[1, 0.5], [0.5, 0.5]]))
        torch.testing.assert_close(origin, _points([0, 0, 0]))

    def test_rectangle_survives_transform_split_and_saved_file(self):
        # One column of square and one of rectangular cells, touching along
        # a whole edge. A separate WG/GF pass must reproduce the solve.
        metal = """CE
GW 1 7 0 0 0 0 0 .06 .0008
SM 1 1 -.01 -.01 0 .01 -.01 0
SC 0 0 .01 .01 0
SM 1 1 .01 -.01 0 .04 -.01 0
SC 0 0 .04 .01 0
GS 0 0 2
GE
FR 0 1 0 0 500
"""
        drive = "EX 0 1 1 0 1\nXQ\nEN\n"
        method = DefaultSolver()
        run = method.simulate(metal + "WG\nEN\n")
        file = method.read_green(run.saves[0].file.to_bytes())
        self.assertEqual(len(file.model.patches), 5)
        self.assertAlmostEqual(file.model.patches[-1].aspect, 1.5)
        restored = method.simulate("CE\nGF\nGE\n" + drive, green=file)
        direct = method.simulate(metal + drive)
        np.testing.assert_allclose(
            restored.results[0].impedances, direct.results[0].impedances, rtol=1e-12
        )
