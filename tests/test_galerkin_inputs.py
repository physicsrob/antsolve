"""Check two input routes on the same dipole, separately for each formulation."""

from pathlib import Path
import unittest

import numpy as np
import torch

from experiments.galerkin import observe, sinusoidal
from necneo import wire_plan
from necneo.compat import simulate
from necneo.design import Point, Voltage, mesh_for, wire
from necneo.compat import solve
from necneo.design.mesh import _compile, _layout_for_mesh

HALF = Path(__file__).resolve().parents[1] / "benchmarks" / "models" / "half.nec"


def _galerkin(plan, geometry, angles):
    """Read a unit-voltage research solution using the source work and center samples."""
    solution = sinusoidal.solve(plan, geometry)
    a, b, c = solution.abc
    centers = a + c
    port = torch.vdot(solution.rhs, solution.coeff)

    # Check the work directly by integrating current over the uniform 1 V drive.
    (i,) = plan.feeds
    x, w = map(torch.from_numpy, np.polynomial.legendre.leggauss(12))
    phase = plan.profile.two_pi * geometry.length[i] * x / 2
    mean = ((a[i] + b[i] * phase.sin() + c[i] * phase.cos()) * w).sum() / 2
    torch.testing.assert_close(port, mean, rtol=1e-10, atol=1e-13)
    theta, phi = angles.T * plan.profile.radians_per_degree
    field = observe.field(geometry, theta, phi, abc=solution.abc)
    return 1 / port, port.real / 2, centers, field


class DipoleInputs(unittest.TestCase):
    def test_center_feed(self):
        self._compare(11)

    def test_offset_feed(self):
        self._compare(7)

    def _compare(self, segment):
        deck = HALF.read_bytes().replace(b"EX 0 1 11 ", f"EX 0 1 {segment} ".encode())
        run = simulate(deck)
        (result,) = run.results
        (pattern,) = result.observations
        self.assertEqual(result.solution.ports[0].segment, segment)
        self.assertEqual(pattern.values.shape, (3660, 2))

        lower = segment - 1
        a = Point(0, 0, -0.25 + lower * 0.5 / 21)
        b = Point(0, 0, -0.25 + segment * 0.5 / 21)
        wires = {
            "lower": wire(Point(0, 0, -0.25), a, radius=0.001),
            "upper": wire(b, Point(0, 0, 0.25), radius=0.001),
        }
        source = Voltage(a, b)
        mesh = mesh_for(wires, source, counts={"lower": (lower,), "upper": (21 - segment,)})
        hz = torch.tensor(299792458, dtype=torch.float64)
        # The Python layout puts the drive last. Restore the deck's bottom-to-top order.
        order = [*range(lower), -1, *range(lower, 20)]

        design = solve(wires, source, mesh=mesh, frequency_hz=hz)
        fields = design.far_field(
            azimuth_deg=pattern.points[:, 1], elevation_deg=90 - pattern.points[:, 0]
        )
        self.assertAlmostEqual(design.impedance_ohm.item(), result.impedances[0], delta=1e-8)
        self.assertAlmostEqual(design.accepted_power_w.item(), result.solution.accepted, places=11)
        np.testing.assert_allclose(
            design.segment_currents_a[order].numpy(),
            result.solution.currents,
            rtol=1e-8,
            atol=1e-12,
        )
        np.testing.assert_allclose(np.column_stack(fields), pattern.values, rtol=1e-8, atol=1e-10)

        # The experimental solve currently needs direct access to both compiled inputs.
        plan = wire_plan(run.program)
        layout = _layout_for_mesh(wires, source, mesh)
        physical, geometry = _compile(layout, mesh, None, hz)
        angles = torch.tensor(pattern.points)
        z, power, currents, field = _galerkin(plan, plan.geometry(), angles)
        z2, power2, currents2, field2 = _galerkin(physical, geometry, angles)
        for left, right in (
            (z, z2),
            (power, power2),
            (currents, currents2[order]),
            (field, field2),
        ):
            torch.testing.assert_close(left, right, rtol=1e-9, atol=1e-12)
        if segment == 11:
            self.assertAlmostEqual(z.item(), 84.873085 + 48.907828j, delta=1e-6)
            self.assertAlmostEqual((1 / currents[lower]).item(), 85.088858 + 48.698701j, delta=1e-6)
