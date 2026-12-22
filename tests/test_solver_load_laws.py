"""Independent circuit, current integral and derivative checks for LD 1 through LD 5."""

import unittest
import warnings
from fractions import Fraction
from itertools import accumulate, pairwise

import numpy as np
import torch

from compatibility.contracts.probes import record
from experiments.solvers.replay import _shared_nec2, _SharedNEC2
from antsolve import NEC2, Galerkin
from antsolve.kernels import NEC2 as profile
from antsolve.solvers.problem import (
    Conditions,
    Conductivity,
    Distributed,
    FixedImpedance,
    Parallel,
    Sampling,
    Voltage,
    Wires,
)
from tests.test_load_fields import BASE, CASES
from tests.test_solver_loading import (
    END,
    EXPLICIT,
    SECOND,
    START,
    SYMMETRY,
    X,
    _response,
    _same,
)
from tests.test_solver_loads import UNEQUAL, V


def _sweep(*loads):
    cards = (*loads, "FR 0 3 0 0 250 33", "EX 0 1 4 0 .7 -.3", "XQ", "EN")
    return BASE.split("EX ")[0] + "".join(record(card, True) + "\n" for card in cards)


class LoadCards(unittest.TestCase):
    def test_minimal_and_padded_loads_in_both_dialects(self):
        for dialect in ("free", "fixed-bz"):
            for name, pair in CASES.items():
                with self.subTest(name=name, dialect=dialect):
                    for data in pair:
                        run = NEC2().simulate(data, dialect=dialect)
                        self.assertEqual(_shared_nec2(run), "checked")
                    a, b = [
                        Galerkin().simulate(data, dialect=dialect, subdivisions=2) for data in pair
                    ]
                    for x, y in zip(a.results, b.results, strict=True):
                        _same(x, y)

    def test_parallel_and_fixed_impedance_at_the_feed_across_a_sweep(self):
        cards = ("LD 1 1 4 4 50 1.E-8 2.E-11", "LD 4 1 4 4 13 -5")
        for dialect in ("free", "fixed-bz"):
            for solver in (_SharedNEC2(), Galerkin()):
                for cuts in (1, (2, 1, 1, 3, 2, 1, 1)):
                    with self.subTest(dialect=dialect, solver=solver.name, cuts=cuts):

                        def run(*loads):
                            return solver.simulate(
                                _sweep(*loads), dialect=dialect, subdivisions=cuts
                            ).results

                        for f, bare, loaded in zip(
                            (250, 283, 316), run(), run(*cards), strict=True
                        ):
                            jw = 2j * np.pi * f * 1e6
                            z = 13 - 5j + 1 / (1 / 50 + 1 / (jw * 1e-8) + jw * 2e-11)
                            i = (0.7 - 0.3j) / (bare.impedances[0] + z)
                            np.testing.assert_allclose(
                                loaded.impedances[0] - bare.impedances[0], z, rtol=1e-8
                            )
                            np.testing.assert_allclose(
                                loaded.solution.loss, z.real * abs(i) ** 2 / 2, rtol=1e-8
                            )
                            self.assertTrue(loaded.solution.multiply_loaded)

    def test_replace_a_distributed_sweep_with_equivalent_impedance_per_metre(self):
        deck = _sweep(
            "LD 2 1 0 0 60 4.E-8 4.E-9",
            "LD 3 1 0 0 100 8.E-8 2.E-9",
            "LD 5 1 0 0 1.E7",
        )
        for solver in (_SharedNEC2(), Galerkin()):
            cuts = (2, 1, 1, 3, 2, 1, 1)
            for dialect in ("free", "fixed-bz"):
                with self.subTest(solver=solver.name, dialect=dialect):
                    sweep = solver.simulate(deck, dialect=dialect, subdivisions=cuts)
                    for f, measured in zip((250, 283, 316), sweep.results, strict=True):
                        size = 0.5 / 7
                        jw = 2j * np.pi * f * 1e6
                        series = size * (60 + jw * 4e-8) + 1 / (jw * size * 4e-9)
                        parallel = 1 / (
                            1 / (size * 100) + 1 / (jw * size * 8e-8) + jw * size * 2e-9
                        )
                        # In ZINT's high-conductivity branch, X per metre equals R per metre.
                        metal = (1 + 1j) * np.sqrt(30 / (1e7 * (299.8 / f))) / 0.001
                        rate = metal + (series + parallel) / size
                        equivalent = (
                            BASE.split("EX ")[0]
                            + f"LD 2 1 0 0 {rate.real:.17g} {rate.imag/jw.imag:.17g}\n"
                            f"FR 0 1 0 0 {f}\nEX 0 1 4 0 .7 -.3\nXQ\nEN\n"
                        )
                        result = solver.simulate(equivalent, subdivisions=cuts).results[0]
                        _same(measured, result)

    def test_copy_the_first_cell_even_with_different_internal_cuts(self):
        primary = "LD 5 1 0 0 10000\nLD 3 1 3 5 200 3e-8 2e-9\nLD 4 1 4 4 7 -8\n"
        copy = primary.replace(" 1 ", " 11 ")
        ignored = "LD 2 11 1 7 3000\n"
        for solver in (_SharedNEC2(), Galerkin()):
            for cuts in (1, (2, 1, 1, 3, 2, 1, 1, 1, 1, 2, 1, 1, 1, 1)):
                with self.subTest(solver=solver.name, cuts=cuts):

                    def run(text):
                        return solver.simulate(text + SECOND, subdivisions=cuts).results[0]

                    a, b = run(SYMMETRY + primary + ignored), run(EXPLICIT + primary + copy)
                    self.assertTrue(a.solution.multiply_loaded)
                    _same(a, b)


# An 11-interval wire at 149.9 MHz has wavelength 2 m in the historical model.
# Local impedances below are in ohms over one original interval.
MIXED = """CE
GW 1 11 0 0 -.25 0 0 .25 .001
GE
LD 2 1 2 5 175 8e-8 3e-9
LD 3 1 6 9 600 2e-7 5e-10
LD 5 1 1 4 1e4
LD 5 1 5 7 1e6
LD 5 1 8 11 1e8
LD 1 1 5 5 33 4e-8 9e-12
LD 4 1 6 6 4 -9
FR 0 1 0 0 149.9
EX 0 1 6 0 .7 -.3
XQ
EN
"""
UNEVEN = (1, 1, 3, 2, 3, 2, 1, 1, 2, 1, 2)


def _impedances():
    jw = 2j * np.pi * 149.9e6
    size = 0.5 / 11
    # Independent ZINT trace from the native build in tests/test_kernels.py.
    # The trace gives impedance per wavelength in each of the three ranges.
    metal = np.repeat(
        [
            93.62700223665225 + 73.04361207174654j,
            7.907571410765875 + 7.743410497522415j,
            0.7745966679416857 + 0.7745966679416857j,
        ],
        [4, 3, 4],
    )
    local = metal * (size / 2)
    local[1:5] += size * (175 + jw * 8e-8) + 1 / (jw * size * 3e-9)
    local[5:9] += 1 / (1 / (size * 600) + 1 / (jw * size * 2e-7) + jw * size * 5e-10)
    lumped = np.zeros(11, complex)
    lumped[4] = 1 / (1 / 33 + 1 / (jw * 4e-8) + jw * 9e-12)
    lumped[5] = 4 - 9j
    return local, lumped


def _at_nodes(response, nodes):
    """Sample physical currents at positions along each piece without using a load map."""
    a, b, c = (v.numpy() for v in response._abc)
    phase = np.outer(nodes, response._geometry.length.numpy()) * profile.two_pi / 2
    return a + b * np.sin(phase) + c * np.cos(phase)


def _bare_measurements(solver, sampling):
    """Drive each child independently, measuring all ports and interior currents."""
    points = torch.tensor([[0, 0, -0.25], [0, 0, 0.25]], dtype=torch.float64)
    wires = Wires(tuple(points), ((0, 1),), (points.new_tensor(0.001),))
    system = solver.prepare(wires, sampling, 149.9e6)
    spans = []
    for i, k in enumerate(system.cells.parts):
        widths = system.cells.widths.get(i, (Fraction(1, k),) * k)
        for a, b in pairwise(accumulate(widths, initial=Fraction(0))):
            spans.append(((i + a) / 11, (i + b) / 11))
    drives = [
        system.excite(tuple(Voltage(0, float(j == i), a, b) for j, (a, b) in enumerate(spans)))
        for i in range(len(spans))
    ]

    def columns(field):
        return np.stack([getattr(r, field).numpy() for r in drives], axis=-1)

    admittance = columns("port_currents_a")
    # Historical midpoint work or 16-point numerical integration of the actual
    # trigonometric currents. The reference never reads the load operator.
    order = 16 if isinstance(solver, Galerkin) else 1
    nodes, weights = np.polynomial.legendre.leggauss(order)
    samples = np.stack([_at_nodes(r, nodes) for r in drives], axis=-1)
    return (
        spans,
        admittance,
        samples,
        weights / 2,
        columns("segment_currents_a"),
        columns("line_charge_c_per_m"),
    )


class DistributedWork(unittest.TestCase):
    def test_terminate_the_bare_wire_using_independent_current_quadrature(self):
        local, lumped = _impedances()
        for cuts in (1, 2, UNEVEN):
            sampling = Sampling.from_counts((11,), cuts)
            for solver in (_SharedNEC2(), Galerkin()):
                with self.subTest(solver=solver.name, cuts=cuts):
                    spans, y, sampled, weights, wire, charge = _bare_measurements(solver, sampling)
                    parent = np.array([int(11 * a) for a, b in spans])
                    fractions = np.array([float(11 * (b - a)) for a, b in spans])
                    ports = np.eye(11)[parent] * fractions[:, None]
                    piece_z = local[parent] * fractions
                    v = (0.7 - 0.3j) * ports[:, 5]
                    # Express local waveforms in terms of the measured work currents.
                    shape = sampled @ np.linalg.inv(y)
                    drop = (ports * lumped) @ ports.T
                    drop += np.einsum("qni,qnj,n,q->ij", shape.conj(), shape, piece_z, weights)
                    current = np.linalg.solve(np.eye(len(v)) + y @ drop, y @ v)
                    local_work = (weights @ abs(shape @ current) ** 2) @ piece_z.real
                    lumped_work = abs(ports.T @ current) ** 2 @ lumped.real
                    actual = solver.simulate(MIXED, subdivisions=cuts).results[0].solution
                    np.testing.assert_allclose(
                        actual.ports[0].current, ports[:, 5] @ current, rtol=1e-8
                    )
                    np.testing.assert_allclose(
                        actual.loss, (local_work + lumped_work) / 2, rtol=1e-8
                    )
                    net_voltage = v - drop @ current
                    np.testing.assert_allclose(
                        actual.currents, wire @ net_voltage, rtol=1e-8, atol=1e-14
                    )
                    np.testing.assert_allclose(
                        actual.charge, charge @ net_voltage, rtol=1e-8, atol=1e-22
                    )
                    self.assertTrue(actual.multiply_loaded)
                    if isinstance(solver, Galerkin):
                        # Replacing the integrated squared current with the square
                        # of the mean would pass a constant-current test.
                        mean_work = abs(current) ** 2 @ piece_z.real
                        self.assertGreater(local_work - mean_work, 1e-5 * local_work)

    def test_conductor_loss_from_independent_wire_and_sphere_integrals(self):
        points = torch.tensor([[0, 0, -0.25], [0, 0, 0.25]], dtype=torch.float64)
        wires = Wires(tuple(points), ((0, 1),), (points.new_tensor(0.001),))
        conditions = Conditions(loads=(Conductivity(0, 1e7),))
        # At wavelength 1 m the conductor lies in ZINT's high-frequency range.
        resistance_per_m = np.sqrt(30 / 1e7) / 0.001
        nodes, weights = np.polynomial.legendre.leggauss(16)
        theta = torch.from_numpy(np.arccos(nodes))
        for solver in (NEC2(), Galerkin()):
            for cuts in (1, 2, UNEQUAL):
                with self.subTest(solver=solver.name, cuts=cuts):
                    mesh = Sampling.from_counts((21,), cuts)
                    system = solver.prepare(wires, mesh, 299.8e6, conditions=conditions)
                    result = system.excite((mesh.voltage_on_segment(11, 1),))
                    metres = (system.geometry.length * system.geometry.wavelength).numpy()
                    full = (weights / 2 @ abs(_at_nodes(result, nodes)) ** 2) @ metres
                    center = abs(_at_nodes(result, [0])[0]) ** 2 @ metres
                    convention = full if isinstance(solver, Galerkin) else center
                    np.testing.assert_allclose(
                        result.loss_w, resistance_per_m * convention / 2, rtol=1e-8
                    )

                    et, ep = result.far_field(theta, torch.zeros_like(theta))
                    intensity = (et.abs().square() + ep.abs().square()).numpy() / (2 * profile.eta)
                    far = 2 * np.pi * (weights @ intensity)
                    accepted = result.port_currents_a[0].real.item() / 2
                    ratio = (far + resistance_per_m * full / 2) / accepted
                    if isinstance(solver, Galerkin):
                        self.assertAlmostEqual(ratio, 1, delta=1e-5)
                    elif cuts == UNEQUAL:
                        # The uneven collocation mesh still creates excess power.
                        self.assertAlmostEqual(ratio, 1.05714, delta=1e-4)
                    else:
                        self.assertAlmostEqual(ratio, 1, delta=1e-3)

    def test_fixed_mesh_derivatives_of_distributed_and_lumped_work(self):
        drive = Voltage(0, V, Fraction(10, 21), Fraction(11, 21))
        loads = (
            Distributed(0, 175, 8e-8, 3e-9, START, END),
            Distributed(0, 600, 2e-7, 5e-10, START, END, parallel=True),
            Conductivity(0, 1e5),
            FixedImpedance(0, 4 - 9j, START, END),
            Parallel(0, 33, 4e-8, 9e-12, START, END),
        )
        for solver in (NEC2(), Galerkin()):
            with self.subTest(solver=solver.name):

                def measure(x):
                    result = _response(solver, x, drive, loads)
                    z = V / result.port_currents_a[0]
                    return torch.stack((z.real, z.imag, 1000 * result.loss_w))

                reverse = torch.func.jacrev(measure)(X)
                with warnings.catch_warnings():
                    warnings.filterwarnings(
                        "ignore", r"`torch\.jit\.script` is deprecated", DeprecationWarning
                    )
                    torch.testing.assert_close(reverse, torch.func.jacfwd(measure)(X))
                steps = torch.diag(X.new_tensor([2e-5, 1e-2, 1e-4]))
                fd = torch.stack(
                    [(measure(X + d) - measure(X - d)) / (2 * d.sum()) for d in steps]
                ).T
                torch.testing.assert_close(reverse, fd, rtol=5e-5, atol=1e-7)
