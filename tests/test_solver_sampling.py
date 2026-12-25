"""Read original locations independently of the internal segment numbering."""

import unittest
from dataclasses import replace
from fractions import Fraction
from pathlib import Path

import numpy as np
import torch

from tests.reference.reports import read_report
from antsolve import NEC2, Galerkin, parse_program
from antsolve.kernels import Plan
from antsolve.solvers.fields import field as integrated_field
from antsolve.solvers.problem import Sampling, Voltage, Wires

HALF = Path(__file__).resolve().parents[1] / "examples/half.nec"


def _reference(event, factor, integrated):
    """Solve an explicitly expanded model and sample the original coordinates."""
    (wire,) = event.model.wires
    ((tag, segment, voltage),) = event.model.sources
    expanded = replace(
        event.model,
        wires=(replace(wire, n=factor * wire.n),),
        sources=tuple(
            (tag, (segment - 1) * factor + i + 1, voltage / factor) for i in range(factor)
        ),
    )
    p = Plan(expanded)
    g = p.geometry()
    if integrated:
        explicit = Sampling.from_counts((expanded.n,), 1)
        system = Galerkin().prepare(Wires.from_model(expanded), explicit, expanded.f * 1e6)
        drives = tuple(explicit.voltage_on_segment(i, v) for _, i, v in expanded.sources)
        abc = system.excite(drives)._abc
        g = system.geometry
    else:
        abc = p.solve(g)[-1]
    a, b, c = (x.numpy() for x in abc)
    k = p.profile.two_pi
    center_z = g.center[:, 2].numpy()
    lengths = g.length.numpy()

    # Locate by physical distance, not which child index should contain a sample.
    z = (np.linspace(-0.25, 0.25, 22)[:-1] + 0.25 / 21) / g.wavelength.item()
    current, charge = [], []
    for sample in z:
        distance = sample - center_z
        selected = np.abs(distance) <= lengths / 2 + 1e-12
        assert selected.sum() == (1 if factor % 2 else 2)
        phase = k * distance[selected]
        sn, cs = np.sin(phase), np.cos(phase)
        current.append(np.mean(a[selected] + b[selected] * sn + c[selected] * cs))
        slope = b[selected] * cs - c[selected] * sn
        charge.append(1j * slope.mean() / (g.wavelength.item() * event.model.f * 1e6))

    # Calculate the actual work with an independent 12-node integration rule.
    if integrated:
        x, w = np.polynomial.legendre.leggauss(12)
        # Locate the physical feed on the explicit model. Its weights
        # depend on actual child lengths, including when it touches a rim.
        interval = 0.5 / 21 / g.wavelength.item()
        start = -0.25 / g.wavelength.item() + (segment - 1) * interval
        mask = (center_z > start) & (center_z < start + interval)
        phase = k * lengths[mask, None] * x / 2
        samples = a[mask, None] + b[mask, None] * np.sin(phase) + c[mask, None] * np.cos(phase)
        feed = lengths[mask] @ (samples @ w / 2) / interval
    else:
        feed = np.mean((a + c)[p.feeds])
    angles = torch.tensor(list(event.requests[0].samples()), dtype=torch.float64)
    theta, phi = angles.T * p.profile.radians_per_degree
    if integrated:
        fields = integrated_field(g, theta, phi, abc=abc)
    else:
        fields = torch.stack(p.field(g, abc, theta, phi), -1)
    return np.array(current), np.array(charge), feed, fields.numpy()


class OriginalLocations(unittest.TestCase):
    def test_arbitrary_physical_spans_on_a_middle_leg(self):
        # In units of 1/18 of the middle leg. Check all pairs of endpoints,
        # including supports beginning and ending within one original interval.
        sampling = Sampling.from_counts((1, 3, 1), (3, 2, 1, 3, 2))
        cuts = (0, 3, 6, 12, 14, 16, 18)
        for i, a in enumerate(cuts):
            for j in range(i + 1, len(cuts)):
                b = cuts[j]
                source = Voltage(1, 1, Fraction(a, 18), Fraction(b, 18))
                ((support, weights),) = sampling.weights((source,))
                self.assertEqual(support, slice(3 + i, 3 + j))
                np.testing.assert_array_equal(weights, np.diff(cuts[i : j + 1]) / (b - a))

    def test_same_source_and_matrix_with_fewer_output_samples(self):
        body = Wires(
            tuple(torch.tensor([0, 0, z], dtype=torch.float64) for z in (-0.25, 0.25)),
            ((0, 1),),
            (torch.tensor(0.001, dtype=torch.float64),),
        )
        hz = torch.tensor(299792458, dtype=torch.float64)
        original = Sampling.from_counts((21,), 1)
        coarse = Sampling.from_counts((7,), 3)
        drive = original.voltage_on_segment(7, 2 - 1j)
        self.assertEqual((drive.start, drive.end), (Fraction(6, 21), Fraction(7, 21)))
        for solver in (NEC2(), Galerkin()):
            a = solver.prepare(body, original, hz).excite((drive,))
            b = solver.prepare(body, coarse, hz).excite((drive,))
            torch.testing.assert_close(a.port_currents_a, b.port_currents_a)
            torch.testing.assert_close(a.segment_currents_a[1::3], b.segment_currents_a)
            torch.testing.assert_close(a.line_charge_c_per_m[1::3], b.line_charge_c_per_m)
            misaligned = Sampling.from_counts((7,), 2)
            with self.assertRaisesRegex(ValueError, "voltage endpoints"):
                solver.prepare(body, misaligned, hz).excite((drive,))

    def test_center_and_offset_with_odd_and_even_counts(self):
        for solver in (NEC2(), Galerkin()):
            for segment in (1, 7, 11, 21):
                for factor in (2, 3):
                    with self.subTest(solver=solver.name, segment=segment, factor=factor):
                        deck = (
                            HALF.read_text().split("EX ")[0]
                            + f"""EX 0 1 {segment} 0 -1.25 0.75
PQ 0 1 8 12
RP 0 9 3 0 0. 0. 20. 50.
EN
"""
                        )
                        run = solver.simulate(deck, subdivisions=factor)
                        (result,) = run.results
                        solution = result.solution
                        expected = _reference(
                            parse_program(deck).executions[0], factor, isinstance(solver, Galerkin)
                        )
                        currents, charge, feed, field = expected
                        (port,) = solution.ports
                        self.assertEqual(
                            (port.tag, port.segment, port.voltage), (1, segment, -1.25 + 0.75j)
                        )
                        np.testing.assert_allclose(
                            solution.currents, currents, rtol=1e-8, atol=1e-12
                        )
                        np.testing.assert_allclose(solution.charge, charge, rtol=1e-8, atol=1e-19)
                        np.testing.assert_allclose(port.current, feed, rtol=1e-8)
                        np.testing.assert_allclose(
                            solution.accepted,
                            0.5 * (port.voltage * feed.conjugate()).real,
                            rtol=1e-8,
                        )
                        np.testing.assert_allclose(
                            result.observations[0].values, field, rtol=1e-8, atol=1e-11
                        )
                        self.assertEqual(solution.geometry.center.shape, (21, 3))
                        self.assertFalse(solution.currents.flags.writeable)
                        for layout in ("nec2d", "nec1981"):
                            tables = {
                                t.kind: t.rows
                                for t in read_report(run.render(layout=layout)).tables
                            }
                            self.assertEqual(len(tables["segment"]), 21)
                            self.assertEqual(len(tables["current"]), 21)
                            self.assertEqual(len(tables["RP"]), 27)
                            self.assertEqual([r[0] for r in tables["charge"]], list(range(8, 13)))
                            self.assertEqual(tables["feed"][0][:2], (1, segment))
                            np.testing.assert_allclose(
                                complex(*tables["feed"][0][4:6]), feed, rtol=6e-6
                            )
                            np.testing.assert_allclose(
                                [complex(*r[6:8]) for r in tables["current"]], currents, rtol=6e-5
                            )
