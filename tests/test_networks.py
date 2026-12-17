import csv
import unittest

import numpy as np

from experiments.reference.models import RESULTS, dipole
from experiments.reference.networks import BASE, cases, read, serialize, setup
from experiments.tensor.terminals import Terminals, line_admittance


class Networks(unittest.TestCase):
    def test_two_port(self):
        y = line_admittance(50.0, 0.25)
        np.testing.assert_allclose(y, [[0, 0.02j], [0.02j, 0]], atol=1e-15)
        cross = line_admittance(-50.0, 0.25, 0.001j, 0.02)
        np.testing.assert_allclose(cross, [[0.001j, -0.02j], [-0.02j, 0.02]], atol=1e-15)
        with self.assertRaises(ArithmeticError):
            line_admittance(50, 0.5)
        for args in [(0.0, 0.25), (50.0, -0.25), (50.0, np.nan)]:
            with self.assertRaises(ValueError):
                line_admittance(*args)

    def test_port_map(self):
        single = Terminals(dipole(), [10])
        for admittance in [0, 0.01, 0.02j]:
            s = single.solve([1], [[admittance]])
            center = s.abc[0][10] + s.abc[2][10]
            self.assertAlmostEqual(s.source_current[0], center + admittance, places=13)
            self.assertAlmostEqual(s.circuit_power, 0.5 * admittance.real, places=13)
        for bad in [[-1], [21], [0, 0], [], [1.5]]:
            with self.assertRaises(ValueError):
                Terminals(dipole(), bad)
        pair = Terminals(dipole(), [10, 1])
        with self.assertRaises(ArithmeticError):
            pair.solve([1], -pair.admittance)
        with self.assertRaises(ValueError):
            single.solve([1, 2], [[0]])

    def test_circuit_batch(self):
        from experiments.incremental.circuit import batch, prepare_cut

        _, job, cards = next(cases())
        data = prepare_cut(job, cards)
        z, wire, *_ = batch(np.array([0.02, 0.01, 0.04]), data)
        self.assertEqual(wire.shape, (3, 78))
        self.assertLess(abs(z[0] - (42.32595156691 - 0.44699316646j)), 1e-7)
        with self.assertRaises(ValueError):
            batch(np.array([-0.02]), data)
        with (RESULTS / "circuit.csv").open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 16)
        for r in rows:
            for col in ["current_rel", "port_rel", "field_rel"]:
                self.assertLess(float(r[col]), 1e-8)
            self.assertLess(float(r["gain_max_db"]), 1e-6)
            self.assertTrue(float(r["seconds"]) > 0)

    def test_fixtures(self):
        with (RESULTS / "networks.csv").open() as f:
            measurements = {(r["name"], r["style"]): r for r in csv.DictReader(f)}
        self.assertEqual(len(measurements), 12)
        for name, job, cards in cases():
            for style in ("free", "fixed"):
                row = measurements[name, style]
                text = (BASE / style / (name + ".nec")).read_text()
                self.assertEqual(text, serialize(name, job, cards, style))
                decoded, networks = read(text, style)
                t, drive, network = setup(decoded, networks)
                res = t.solve(drive, network)
                reference = complex(float(row["ref_R"]), float(row["ref_X"]))
                self.assertLess(abs(drive[0] / res.source_current[0] / reference - 1), 1e-8)
                self.assertGreaterEqual(res.circuit_power, -1e-14)
                self.assertLess(res.kcl_error, 1e-12)
                self.assertAlmostEqual(
                    res.input_power, res.antenna_power + res.circuit_power, places=12
                )
                for k in ["current_rel", "port_rel", "field_rel", "input_rel"]:
                    self.assertLess(float(row[k]), 1e-8)
                self.assertLess(float(row["gain_max_db"]), 1e-6)
                if name == "manual5":
                    self.assertLess(float(row["manual5_rel"]), 5e-5)
                    self.assertGreater(float(row["drive_I_A"]), 8 * float(row["wire_I_A"]))
