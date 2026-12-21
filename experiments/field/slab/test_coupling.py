"""Check interpolation, field testing and the reaction identity without solving an antenna."""

import unittest

import numpy as np
from numpy.testing import assert_allclose

from ...assembly.wirecheck.mast import K
from ...assembly.wirecheck.tables import ETA
from ...bends import geometry
from ...physics.joint.interpolate import _tensor_product
from ...physics.volume import wave
from .coupling import Coupling, Rule, Sampler, electric, sources
from .grid import CENTER, SIZE, Grid


class TestCoupling(unittest.TestCase):
    def test_mean_and_slope(self):
        grid = Grid(2)
        sampler = Sampler((5, 4, 3))

        def polynomial(points):
            x, y, z = (points - CENTER).T
            return np.column_stack((x**2 + y * z, 2 * y**3, 2j * x * z))

        values = polynomial(sampler.points)
        shift = 0.0006
        xyz = grid.points + CENTER + [0, shift, 0]
        target = polynomial(xyz)
        x, y, z = (xyz - CENTER).T
        target[:, 0] += grid.h**2 / 12
        target[:, 1] += 6 * y * grid.h**2 / 12
        assert_allclose(_tensor_product(sampler.maps(grid, shift), values), target, atol=2e-14)
        slope = np.column_stack((z, 6 * y * y + grid.h**2 / 2, np.zeros_like(x)))
        assert_allclose(_tensor_product(sampler.maps(grid, shift, True), values), slope, atol=2e-13)
        constant = np.tile(np.array([1.0, 2j, 3 + 4j]), (len(values), 1))
        expected = -1j * K / ETA * np.prod(SIZE) * (constant[0] @ constant[0]) / (2 + 1j) ** 2
        assert_allclose(sampler.born(constant, 2 + 1j), expected, rtol=1e-12)

    def test_transpose(self):
        grid = Grid(1)
        sampler = Sampler((4, 3, 4))
        rng = np.random.default_rng(201)

        def numbers(shape):
            return rng.standard_normal(shape) + 1j * rng.standard_normal(shape)

        op = Coupling(sampler, numbers((sampler.points.size, 21)), np.array([3, 4, 8, 18]))
        i, m = numbers(4), numbers(grid.points.shape)
        for slope in (True, False):
            maps = sampler.maps(grid, 0.001, slope)
            assert_allclose((op.forward(maps, i) * m).sum(), i @ op.transpose(maps, m), rtol=2e-13)

    def test_compare_point_dyads(self):
        wire = geometry.doublet(level=1)
        targets = np.array(
            [[-0.2, 0.226, 2.0], [0.02, 0.232, 1.35], [0.04, 0.264, 3.63], [0.005, 0.226, 2.4]]
        )
        rule = Rule(axial=12, angular=10, ratio=1.3)
        xyz, weights = sources(wire, 2, rule)
        rng = np.random.default_rng(5031)
        count = weights[0].shape[0]
        coeff = rng.normal(size=count) + 1j * rng.normal(size=count)
        moments = np.column_stack([w.T @ coeff for w in weights[:3]])

        class Constants:
            k = K
            eta = ETA

        direct = wave._point_fields(Constants, targets[:, None, :] - xyz, moments)[0]
        actual = (electric(wire, 2, targets, rule) @ coeff).reshape(-1, 3)
        assert_allclose(actual, direct, rtol=1e-7, atol=1e-8)


if __name__ == "__main__":
    unittest.main()
