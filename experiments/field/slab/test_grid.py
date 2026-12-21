"""Verify the rectangular zero-padding, signs, phase origin and local cell reaction."""

import unittest

import numpy as np
from numpy.testing import assert_allclose

from ...assembly.wirecheck.cylinders import N, P, Q
from ...assembly.wirecheck.mast import K
from ...assembly.wirecheck.tables import ETA
from ...physics.volume.vie import _dyads
from .grid import CENTER, SIZE, Grid


class TestGrid(unittest.TestCase):
    def test_offsets(self):
        grid = Grid(2)
        assert_allclose(np.array(grid.shape) * grid.h, SIZE)
        source = np.zeros_like(grid.points, complex)
        moment = np.array([0.15, 0.5 - 0.86j, 1j])
        where = 115
        source[where] = moment
        displacement = np.rint((grid.points - grid.points[where]) / grid.h).astype(int)
        signs = np.where(displacement < 0, -1, 1)
        dyad = _dyads(abs(displacement), K * grid.h, 8)
        direct = signs * np.einsum("nij,nj->ni", dyad, signs * moment)
        assert_allclose(grid.apply(source), direct, atol=5e-10, rtol=3e-7)

    def test_reciprocity(self):
        grid = Grid(1)
        rng = np.random.default_rng(1717)
        a, b = (
            rng.normal(size=grid.points.shape) + 1j * rng.normal(size=grid.points.shape)
            for _ in range(2)
        )
        assert_allclose((a * grid.apply(b)).sum(), (b * grid.apply(a)).sum(), rtol=1e-12)
        for pol in (P, Q):
            incoming = grid.plane(N, pol, CENTER)
            expected = (-1j * K * ETA / (4 * np.pi)) * (incoming * a).sum()
            assert_allclose(grid.far(a, N[None, :], CENTER)[0] @ pol, expected, rtol=1e-12)


if __name__ == "__main__":
    unittest.main()
