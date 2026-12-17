"""Independently replay the archived power measurements one frequency at a time."""

import csv
from dataclasses import replace
import unittest

import numpy as np

from experiments.design.rebuild import EVIDENCE, MESHES, frequencies, readout, rebuild, training


class BalanceTests(unittest.TestCase):
    def test_free_space_endpoints_against_direct_models(self):
        with (EVIDENCE / "balance.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        archived = {}
        for r in rows:
            key = r["problem"], int(r["step"]), int(r["factor"]), int(r["drive_parts"])
            archived[(*key, float(r["MHz"]))] = r
        self.assertEqual(len(archived), len(rows))
        for name, path in training():
            label = "doublet_free_space" if name == "doublet" else name
            for k, parts in MESHES:
                for t in (path[0], next(t for t in path if t.selected)):
                    metrics, scores = [], []
                    for mhz in frequencies(name):
                        key = (label, t.step, k, parts, mhz)
                        r = archived.pop(key)
                        m = replace(rebuild(name, t.values, k, parts, mhz), ground=-1)
                        metric, _, _, pin, ratio = readout(name, m, balance=True)
                        metrics.append(metric)
                        scores.append(float(r["score"]))
                        far = pin * ratio
                        values = ("metric", "accepted_W", "far24_W", "far48_W", "residual_W")
                        np.testing.assert_allclose(
                            [float(r[v]) for v in values],
                            [metric, pin, far, far, far - pin],
                            rtol=1e-8,
                            atol=1e-13,
                            err_msg=str(key),
                        )
                        self.assertAlmostEqual(float(r["residual_fraction"]), ratio - 1, places=9)
                        self.assertAlmostEqual(
                            float(r["quadrature_change_W"]),
                            float(r["far48_W"]) - float(r["far24_W"]),
                            delta=1e-14,
                        )
                    np.testing.assert_allclose(scores, np.mean(metrics), rtol=1e-8)
        self.assertFalse(archived)
