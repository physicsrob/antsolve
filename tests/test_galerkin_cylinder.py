"""Compare driven wires with whole-cylinder spectral solutions in free space and above ground."""

import csv
from functools import cache
from math import pi
import unittest

import numpy as np
import torch

from antsolve import DefaultSolver, NEC2, Model, Wire
from antsolve.design import PerfectGround
from antsolve.kernels import somnec
from antsolve.solvers.problem import Conditions, Sampling, Voltage, Wires
from tests.fixtures import FIXTURES
from tests.reference.evaluate import field_power

MEDIA = {"soil": (13.0, 0.005), "dry": (4.0, 0.001), "conductive": (81.0, 5.0)}


@cache
def conditions(ground):
    if ground == "free":
        return Conditions()
    if ground == "pec":
        return Conditions(ground=PerfectGround())
    medium = MEDIA[ground]
    return Conditions(ground=medium, sommerfeld_table=somnec.generate(*medium, 300))


def read(name):
    with (FIXTURES / "integrals" / f"{name}.csv").open() as f:
        for row in csv.DictReader(f):
            key = (
                int(row["frequency_hz"]),
                int(row["gap_mm"]),
                int(row["height_mm"]),
                row["ground"],
            )
            yield key, row


def values(row):
    return np.array(
        [
            float(row[k])
            for k in (
                "r_ohm",
                "x_ohm",
                "power_w",
                "e1_real_v",
                "e1_imag_v",
                "e2_real_v",
                "e2_imag_v",
            )
        ]
    )


def solve(key, n, feed, solver):
    hz, gap_mm, height_mm, medium = key
    # All meshes use the same drive span and a uniform 1 V rise. A second wire is passive.
    wires = []
    edges = (-0.25, -0.25 / 21, 0.25 / 21, 0.25)
    for z in [0.0, gap_mm * 0.001] if gap_mm else [height_mm * 0.001]:

        def point(t):
            return (t, 0.0, z) if gap_mm or height_mm else (0.0, 0.0, t)

        for count, a, b in zip((n, feed, n), edges[:-1], edges[1:], strict=True):
            wires.append(Wire(len(wires) + 1, count, point(a), point(b), 0.001))
    shape = Wires.from_model(Model(tuple(wires), (), hz / 1e6))
    sampling = Sampling.from_counts(tuple(w.n for w in wires), 1)
    system = solver.prepare(shape, sampling, hz, conditions=conditions(medium))
    response = system.excite((Voltage(1, 1.0),))
    z = 1 / response.port_currents_a.item()
    # The two probes are the components tabulated by the spectral calculation.
    above = bool(height_mm)
    low, high = (field_power(response, m, above) for m in ((16, 32) if above else (12, 24)))
    theta = torch.tensor([60.0, 37.0] if above else [90.0, 45.0], dtype=torch.float64) * pi / 180
    horizontal = bool(gap_mm or height_mm)
    et, ep = response.far_field(theta, theta.new_tensor([pi / 2 if horizontal else 0.0, 0.0]))
    a, b = (ep[0] if horizontal else et[0]).item(), et[1].item()
    return np.array([z.real, z.imag, high, a.real, a.imag, b.real, b.imag]), abs(1 - low / high)


def errors(row, ref):
    # Relative error in complex impedance, both complex field probes together and power.
    return np.array(
        [
            np.linalg.norm(row[k] - ref[k]) / np.linalg.norm(ref[k])
            for k in (slice(0, 2), slice(3, 7), slice(2, 3))
        ]
    )


class Cylinders(unittest.TestCase):
    @torch.no_grad()
    def test_spectral_impedance_fields_and_power(self):
        recorded = {(key, row["solver"]): row for key, row in read("port-regressions")}
        refs = dict(read("cylinders"))
        self.assertEqual(len(refs), 24)
        for key, ref in refs.items():
            hz, _, height, _ = key
            original = hz == 299792458
            n, feed = (40, 4) if original else ((24, 6) if height else (48, 6))
            with self.subTest(case=key):
                actual = {}
                for solver in (DefaultSolver(), NEC2()):
                    saved = recorded.pop((key, solver.name), None)
                    if height and saved is None and solver.name == "nec2":
                        continue
                    row, angular = solve(key, n, feed, solver)
                    actual[solver.name] = row
                    if saved is not None:
                        np.testing.assert_allclose(row, values(saved), rtol=3e-8, atol=1e-9)
                        self.assertAlmostEqual(angular, float(saved["angular_change"]), delta=1e-9)
                error = errors(actual["default"], values(ref))
                if original:
                    np.testing.assert_array_less(error, 0.0004)
                    continue
                budget = np.array([0.01, 0.01, 0.02])
                fine, _ = solve(key, 2 * n, 2 * feed, DefaultSolver())
                move = errors(actual["default"], fine)
                np.testing.assert_array_less(error, budget)
                np.testing.assert_array_less(move, budget / 2)
                if not height:
                    historical = errors(actual["nec2"], values(ref))
                    outside = historical > budget
                    np.testing.assert_array_less(error[outside], historical[outside] / 2)
                    np.testing.assert_array_less(
                        move[outside], (historical[outside] - error[outside]) / 4
                    )
        self.assertFalse(recorded)
