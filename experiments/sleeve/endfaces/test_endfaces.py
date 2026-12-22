"""Controls independent of the driven impedances."""

import unittest

import numpy as np
from scipy.integrate import quad
from scipy.special import ellipe

from antsolve.solvers.joint import TubePath, _polarization, _shell

from ..principle.edge import Case
from .coulomb import _annuli, gram
from .flux import cuts, flux


def energies(d, n):
    """Adjacent unit opposite charges on intervals of width 0.5a at the left rim."""
    path = TubePath((0, 0, 0), (0, 0, 1))
    for _ in range(2):
        path.line(0.25, n, grading=3).line(0.25, n, grading=-3)
    tube = path.line(63, 4 * n, grading=3).tube(1, m=0)
    x = cuts(d, n)
    metric, trace, blocked = flux(tube, x)
    g = gram(tube, x, _shell.gram(tube, d))
    q = np.zeros(len(g))
    q[: 4 * n : 2], q[4 * n : 8 * n : 2] = 2, -2
    v = trace.T @ (g @ q)
    system = metric + 1.3 * (trace.T @ g @ trace)
    out = {}
    for caps, idx in ((False, blocked), (True, np.arange(len(v)))):
        response = np.linalg.solve(system[np.ix_(idx, idx)], v[idx])
        out[caps] = 2 * np.pi * (q @ g @ q - 1.3 * v[idx] @ response)
    return out


class EndFaces(unittest.TestCase):
    def test_flux(self):
        tube = TubePath((0, 0, 0), (0, 0, 1)).line(7, 9, grading=2).tube(0.3, m=0)
        n = 2 * tube.panels
        for d in (1.5, 1.85 / 0.315):
            x = cuts(d, 6)
            metric, trace, blocked = flux(tube, x)
            np.testing.assert_allclose(trace[: 2 * n, blocked], _polarization.trace(tube).numpy())
            self.assertFalse(trace[2 * n :, blocked].any())
            dr = tube.a * np.diff(x)
            weights = np.r_[tube.length, tube.length, dr, dr]
            np.testing.assert_allclose(weights @ trace[::2], 0, atol=1e-14)
            self.assertGreater(np.linalg.eigvalsh(metric).min(), 0)
            # A constant radial flux plus constant axial P is already
            # stationary against interior changes with zero normal traces.
            v = np.zeros(len(metric))
            v[:n:2], v[n : 2 * n + 1 : 2] = 1, 1
            target = 7 * (np.log(d) + 2 / (d**2 - 1)) / (2 * np.pi)
            np.testing.assert_allclose(v @ metric @ v, target, rtol=1e-12)

    def test_annulus(self):
        """Uniform areal density. Integrate two overlapping disks independently."""
        for d in (1.5, 1.85 / 0.315):
            x = cuts(d, 6)
            same, _ = _annuli(x, 7, 18)
            density = np.column_stack([(x[:-1] + x[1:]) / 2, -np.diff(x) / 2]).ravel()
            # The potential of the disk d at r<d follows by integrating
            # outwards along chords from r to its boundary.
            cross = d * quad(lambda r: r * ellipe((r / d) ** 2), 0, 1)[0] / (2 * np.pi**2)
            exact = (1 + d**3) / (3 * np.pi**2) - 2 * cross
            np.testing.assert_allclose(density @ same @ density, exact, rtol=1e-9)

    def test_brackets(self):
        for d in (1.5, 1.85 / 0.315):
            result = energies(d, 10)
            self.assertLess(result[True], result[False])
            for caps, value in result.items():
                lo, hi = Case(0.5, -0.5, d=d).bounds(cap=caps, cuts=12, far=64)
                self.assertTrue(lo < value < hi, (d, caps, lo, value, hi))
