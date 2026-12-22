"""Explicit J and p, together with both kinds of forcing on a curved tube."""

from types import SimpleNamespace
from unittest import TestCase

import numpy as np
import torch

from antsolve.solvers.joint import Jacket, TubePath, _jacket, loss
from antsolve.solvers.joint.types import K_PER_HZ
from . import copper, study


class CopperReaction(TestCase):
    def test_physical_unknowns_against_elimination(self):
        # The same contraction must work for an impressed voltage on J
        # and for a field returned from the wall acting on J + Wp.
        path = TubePath((-0.25, 0, 0.4), (1, 0, 0))
        path.line(0.2, 3).arc(0.025, (0, 0, 1), 2).line(0.04, 2, drive=True).line(0.2, 3)
        port = path.port(0.001, m=1)
        tube = port.surface
        n = tube.n
        hz = 7.1e6
        k = hz * K_PER_HZ
        wire = SimpleNamespace(tube=SimpleNamespace(k=k), order=8)
        f = study.cylinder.drive(port)
        u = np.linspace(-0.3j, 0.7, n)
        z = 1.2 * np.eye(n) + np.outer(u, u)
        air = SimpleNamespace(b=f, a=z, cols=np.arange(n))
        r = loss.matrix(tube, k, copper.COPPER)
        for coated in (False, True):
            full = copper.build(wire, air, tube, r, coated)
            op, source = z + r, f
            if coated:
                layers = _jacket.layers((tube,), k, Jacket(study.RADIUS, study.JACKET))
                condensed = _jacket.eliminate(
                    (tube,),
                    k,
                    layers,
                    (),
                    8,
                    8,
                    {},
                    drive=torch.as_tensor(f, dtype=torch.complex128).reshape(n, 1),
                    resistance=(torch.from_numpy(r),),
                )
                op += condensed.impedance.numpy()
                source = condensed.excitation[:, 0].numpy()
            for x, returned in (
                (full.j0, 0 * u),
                (full.admittance.solve(full.b + np.r_[u, full.lift.T @ u]), u),
            ):
                h = np.linalg.solve(op, source + returned)
                np.testing.assert_allclose(full.exterior(x), h, atol=1e-11)
                if coated:
                    metal, heat = condensed.recover(torch.from_numpy(h[:, None]))
                    np.testing.assert_allclose(x[:n], metal[:, 0].numpy(), atol=1e-11)
                    self.assertAlmostEqual(full.jacket_watts(x) / heat.item(), 1, places=10)
                else:
                    self.assertEqual(full.jacket_watts(x), 0)
                watts, error = copper.work(tube, hz, x[:n], r)
                self.assertGreater(watts, 0)
                self.assertLess(error, 1e-12)
