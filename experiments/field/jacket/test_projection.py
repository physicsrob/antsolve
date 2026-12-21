"""Check the broadside phasor by direct sampling in the physical azimuth."""

from math import pi
from types import SimpleNamespace
import unittest

import numpy as np

from ...assembly.feed.geometry import ETA, GAP, K, RADII, Resolution
from ...assembly.feed.solve import sampled
from .geometry import SOURCE, contours
from .study import broadside


class Broadside(unittest.TestCase):
    def test_azimuthal_projection(self):
        air, _ = contours(Resolution(rim=0.01, axial=3.0))
        # Arbitrary electric and magnetic moments, plus 1 A crossing the gap.
        rng = np.random.default_rng(1219)
        current = np.zeros((air.size, len(RADII)), complex)
        current[: air.unknowns, SOURCE] = rng.normal(size=air.unknowns) + 1j * rng.normal(
            size=air.unknowns
        )
        current[air.unknowns + SOURCE, SOURCE] = 1
        result = SimpleNamespace(currents=current, impedance=np.eye(len(RADII)) * (44.0 - 20j))
        points, J, M, _, _ = sampled(air, current, 10)
        cosine = np.cos(np.arange(16) * 2 * pi / 16)
        z = air.tangent[:, 1, None] * J[:, :, SOURCE]
        projected = z[:, :, None] - cosine * M[:, :, SOURCE, None]
        phase = np.exp(1j * K * points[:, :, 0, None] * cosine)
        waves = (phase * projected).mean(2).sum()
        u, w = np.polynomial.legendre.leggauss(10)
        radius = (1 + u) / 2
        disk = np.exp(1j * K * RADII[SOURCE] * radius[:, None] * cosine)
        waves += GAP * ((w * radius) @ disk.mean(1))
        direct = -1j * K * ETA * waves / (4 * pi * result.impedance[SOURCE, SOURCE])
        self.assertLess(abs(broadside(air, result) / direct - 1), 2e-13)
