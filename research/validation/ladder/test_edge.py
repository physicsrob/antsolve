"""Make sure a local resolution change leaves the geometry and feed alone."""

import unittest

import numpy as np

from examples.feeder_clearance import doublet
from .edge import surface_port
from .reciprocity import monitor


class LocalPanels(unittest.TestCase):
    def test_surface_footprint(self):
        port = doublet()
        local = surface_port(port)
        a, b = port.surface, local.surface
        self.assertEqual((a.panels, b.panels), (98, 134))
        self.assertEqual(np.count_nonzero(monitor(a).drive), 4)
        np.testing.assert_allclose(
            np.bincount(a.section, weights=a.length),
            np.bincount(b.section, weights=b.length),
            rtol=1e-13,
        )
        np.testing.assert_array_equal(a.origin[port.drive != 0], b.origin[local.drive != 0])
        np.testing.assert_array_equal(port.drive[port.drive != 0], local.drive[local.drive != 0])
        self.assertAlmostEqual(local.drive @ b.length, 1.0)
        for prop in ("origin", "e1", "e2", "tangent", "length", "curvature"):
            np.testing.assert_array_equal(
                getattr(a, prop)[a.curvature.any(axis=1)], getattr(b, prop)[b.curvature.any(axis=1)]
            )
        z = b.origin[:, 2] + b.tangent[:, 2] * b.length / 2
        near = np.isin(b.section, [8, 18]) & (z < 4.22)
        self.assertEqual(near.sum(), 32)
        np.testing.assert_allclose(b.length[near], 1.26 / 8)


if __name__ == "__main__":
    unittest.main()
