"""A small live orientation, reciprocity and motion check."""

import unittest

import numpy as np

from ...bends.rwg import ETA
from ..joint.receive import incident
from ..reflector.study import radiation
from .mesh import ALONG, CENTER, GAP, Grid
from .study import PROJECTIONS, assemble, centered, derivative, observables, sheet, wire


class OffsetLine(unittest.TestCase):
    def test_geometry(self):
        line = wire(1)
        ends = line.center[[0, -1]] + line.length[[0, -1], None] * ALONG * np.array([[-0.5], [0.5]])
        np.testing.assert_allclose(ends, [CENTER - 0.25 * ALONG, CENTER + 0.25 * ALONG])
        np.testing.assert_allclose(line.tangent, np.broadcast_to(ALONG, line.tangent.shape))
        mesh = Grid().mesh()
        a, b, c = mesh.points[mesh.triangles].transpose(1, 0, 2)
        area = np.cross(b - a, c - a)[:, 0] / 2
        self.assertGreater(area.min(), 0)
        self.assertAlmostEqual(area.sum(), 0.25)
        self.assertLessEqual(abs(mesh.points[:, 1:]).max(), 0.25 + 1e-14)
        np.testing.assert_allclose(mesh.points[:, 0], -GAP)

    def test_derivative(self):
        line = wire(1)
        plate = sheet(Grid(across=2, along=0.050, rim=False, outer=5))
        order = 5
        system = assemble(line, plate, order)
        m = system.model
        z, p, q = observables(system)
        received = [m.v @ system.solve(incident(m, pol)) for pol in PROJECTIONS]
        factor = -1j * m.k * ETA / (4 * np.pi)
        np.testing.assert_allclose([p, q], factor * np.array(received), rtol=1e-8)
        power = radiation(m, system.empty)[0][-1]
        self.assertLess(abs(2 * power / (1 / z).real - 1), 1e-3)
        slope = derivative(system, order)
        fd1, fd2 = (centered(line, plate, order, h) for h in (0.0002, 0.0001))
        np.testing.assert_allclose(fd2, slope, rtol=1e-4)
        np.testing.assert_allclose((fd1 - slope) / (fd2 - slope), 4.0, rtol=1e-2)
