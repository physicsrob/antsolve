"""Analytic geometry and orientation checks with no field solve."""

from math import log, pi
from unittest import TestCase

import numpy as np

from examples.feeder_clearance import doublet

from .measure import B, CASES, regions, sample


class Annulus(TestCase):
    def test_bent_volume(self):
        port = doublet(1)
        tube = port.surface
        # On both bends the volume centroid shifts towards the outside.
        # Project onto the instantaneous inward normal at each station.
        for region in ("top", "bottom"):
            ids = regions(port)[region]
            kappa = np.linalg.norm(tube.curvature[ids], axis=1)
            for rule in {rule for _, rule in CASES.values()}:
                ns, _, _ = rule
                p, dv, _, n = sample(tube, ids, *rule)
                x = (np.polynomial.legendre.leggauss(ns)[0] + 1) / 2
                u = np.r_[x**2 / 2, 1 - x**2 / 2]
                center, _, e, f = tube.frame(ids[:, None], u)
                a, b = tube.curvature[ids].T
                inward = (e * a[:, None, None] + f * b[:, None, None]) / kappa[:, None, None]
                delta = p - center[:, :, None, None]
                d = np.sum(delta * inward[:, :, None, None], axis=-1)
                moment = (dv * d).sum((1, 2, 3))
                exact = -pi / 4 * (B**4 - tube.a**4) * tube.length[ids] * kappa
                np.testing.assert_allclose(moment, exact, rtol=1e-5, atol=0)
                # The cylindrical 1/r reference energy has an exact logarithmic integral.
                r = np.sum(delta * n, axis=-1)
                energy = (dv / r**2).sum((1, 2, 3))
                np.testing.assert_allclose(energy, 2 * pi * log(B / tube.a) * tube.length[ids])
