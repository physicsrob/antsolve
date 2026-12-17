import unittest

import numpy as np

from experiments.incremental.reflector import Reuse
from experiments.reference.engine import center_currents, run
from experiments.reference.models import dipole, reflector
from experiments.reference.probe import Probe


class Diagnostics(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p = Probe()

    def test_snapshot(self):
        p = self.p
        p.start()
        out, _ = run(p.api, dipole())
        data = p.arrays()
        np.testing.assert_allclose(data["matrix"] @ data["coeff"], data["rhs"], atol=1e-10)
        np.testing.assert_allclose(center_currents(data), out["currents"], atol=1e-10)

    def test_skip(self):
        p = self.p
        r = Reuse(p)
        r.simulate(reflector(7, 11, 0.1), "initialize")
        m = reflector(7, 11, 0.3)
        p.start()
        out, _ = run(p.api, m)
        got, _ = r.simulate(m, "reuse", validate=p.arrays()["matrix"])
        for k in ["impedance", "currents", "etheta", "ephi"]:
            np.testing.assert_allclose(got[k], out[k], rtol=1e-9, atol=1e-11)
        with self.assertRaises(ValueError):
            r.simulate(reflector(7, 11, 0.3, 2), "reuse")
