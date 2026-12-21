"""Controls for the spatial reflection and both derivatives."""

import unittest

import numpy as np

from experiments.physics.earth import kernel
from . import dyad


class Spatial(unittest.TestCase):
    def test_grid_against_independent_subtraction(self):
        a = np.array([0.2973, 0.4, 0.65, 0.88, 1.35, 1.77, 2.5, 3.05, 4.2, 4.56, 4.85])[:, None]
        b = a * np.array(
            [0, 0.0001, 0.008, 0.022, 0.06, 0.14, 0.27, 0.37, 0.48, 0.57, 0.61, 0.65, 0.668]
        )
        a, b = np.broadcast_arrays(a, b)
        ref = dyad.direct(a, b)
        image = kernel.image(a, b)
        lookup = dyad.table()
        for i in range(3):
            value = lookup.evaluate(a, b, i) + (dyad.EPS - 1) / (dyad.EPS + 1) * image[..., i, :]
            err = np.linalg.norm(value - ref[..., i, :], axis=-1) / np.linalg.norm(
                ref[..., i, :], axis=-1
            )
            self.assertLess(err.max(), 5e-7)

    def test_derivatives(self):
        a = np.array([[0.0, 0.086, 7.1], [0.01, 0.086, 2], [0, 0.096, 14]])
        b = np.array([[2.7, 0.025, 15], [0.0, 0.025, 1.2], [0.0, -0.025, 7.1]])
        dy = dyad.dyadic
        for lookup in (None, dyad.table()):
            np.testing.assert_allclose(
                dy(a, b, lookup=lookup), dy(b, a, lookup=lookup).T, atol=1e-11
            )
            for diff in ("gap", "height"):

                def moved(d):
                    inc = np.array([0, d, 0]) if diff == "gap" else np.array([0, 0, d])
                    return dy(a + inc, b if diff == "gap" else b + inc, lookup=lookup)

                step = 1e-4
                estimate = (moved(step) - moved(-step)) / (2 * step)
                exact = dy(a, b, lookup=lookup, diff=diff)
                self.assertLess(np.linalg.norm(exact - estimate) / np.linalg.norm(exact), 5e-7)
