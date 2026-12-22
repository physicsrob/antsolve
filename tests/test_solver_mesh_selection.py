"""Select cuts and differentiate a loaded dipole through the same physical solve."""

import unittest

import torch

from experiments.design.antennas import dipole
from experiments.meshing import optimize_mesh
from antsolve import NEC2, Galerkin
from antsolve.design import mesh_for, solve
from antsolve.design.physical import PerfectGround, SeriesLoad
from tests.test_solver_components import SOIL, F, _horizontal

HZ = (282e6, 305e6)


def _loaded_dipole(length):
    wires, source = dipole(length)
    loads = (
        SeriesLoad(source.plus, source.minus, 10),
        SeriesLoad(*wires["lower"].points, 4, inductance_h=1e-9),
    )
    return wires, source, loads


class SolverMeshSelection(unittest.TestCase):
    def test_loaded_trials_and_fixed_mesh_gradient(self):
        length = torch.tensor(0.489, dtype=torch.float64, requires_grad=True)
        wires, source, loads = _loaded_dipole(length)
        seed = mesh_for(wires, source, max_length_m=0.04)
        for method in (NEC2(), Galerkin()):
            with self.subTest(solver=method.name):
                study = optimize_mesh(
                    wires,
                    source,
                    solve=method.solve,
                    loads=iter(loads),
                    frequency_hz=HZ,
                    mesh=seed,
                    stability=0.06,
                    directions=((0, 0),),
                    max_solves=7,
                )
                self.assertTrue(study.met)
                s = study.solution
                self.assertEqual(s.solver, method.name)
                self.assertFalse(s.impedance_ohm.requires_grad)
                drive, leg = s.loads
                self.assertIsNot(drive.a, source.plus)
                self.assertIs(drive.a, s.source.plus)
                self.assertIs(drive.b, s.source.minus)
                self.assertIs(leg.a, s.wires["lower"].points[0])
                self.assertIs(leg.b, s.wires["lower"].points[1])

                # Each frozen probe must match a solve on the original load endpoints.
                with torch.no_grad():
                    for trial in study.trials:
                        cuts = seed.subdivide(wire_factor=trial.factor, drive_factor=trial.parts)
                        direct = method.solve(
                            wires, source, mesh=cuts, frequency_hz=HZ, loads=loads
                        )
                        for row, z in zip(trial.samples, direct.impedance_ohm, strict=True):
                            self.assertAlmostEqual(row.impedance_ohm, z.item(), delta=1e-8)

                def resistance(length):
                    w, v, components = _loaded_dipole(length)
                    fresh = method.solve(w, v, mesh=study.mesh, frequency_hz=HZ, loads=components)
                    self.assertIs(fresh.mesh, study.mesh)
                    return fresh.impedance_ohm.real.mean()

                x = torch.tensor(0.48, dtype=torch.float64, requires_grad=True)
                (slope,) = torch.autograd.grad(resistance(x), x)
                h = 1e-6
                fd = (resistance(x.item() + h) - resistance(x.item() - h)) / (2 * h)
                self.assertGreater(abs(slope.item()), 1)
                torch.testing.assert_close(slope, fd, rtol=1e-5, atol=1e-6)

    def test_horizontal_wire_preserves_ground_and_components_on_all_probes(self):
        wires, source, loads = _horizontal()
        seed = mesh_for(wires, source, counts={"left": (5,), "right": (2, 1, 4)})
        for method in (NEC2(), Galerkin()):
            for ground in (PerfectGround(), SOIL):
                with self.subTest(solver=method.name, ground=ground):
                    study = optimize_mesh(
                        wires,
                        source,
                        mesh=seed,
                        solve=method.solve,
                        loads=loads,
                        frequency_hz=F,
                        ground=ground,
                        directions=((35, 25),),
                        stability=0.1,
                        max_solves=4,
                    )
                    self.assertEqual(len(study.trials), 4)
                    self.assertEqual(study.solution.ground, ground)
                    self.assertEqual(study.solution.solver, method.name)
                    for trial in study.trials:
                        mesh = seed.subdivide(wire_factor=trial.factor, drive_factor=trial.parts)
                        s = method.solve(
                            wires, source, mesh=mesh, loads=loads, ground=ground, frequency_hz=F
                        )
                        (sample,) = trial.samples
                        self.assertAlmostEqual(
                            s.impedance_ohm.item(), sample.impedance_ohm, delta=1e-8
                        )
                        gain = s.gain(azimuth_deg=35, elevation_deg=25)
                        self.assertAlmostEqual(gain.item(), sample.gain[0], delta=1e-9)

    def test_default_uses_same_loaded_solves_as_explicit_default(self):
        wires, source, loads = _loaded_dipole(0.489)
        seed = mesh_for(wires, source, max_length_m=0.04)
        kwargs = dict(loads=loads, mesh=seed, frequency_hz=HZ, stability=0.2, max_solves=4)
        default = optimize_mesh(wires, source, **kwargs)
        explicit = optimize_mesh(wires, source, solve=Galerkin().solve, **kwargs)
        self.assertEqual(default.trials, explicit.trials)
        self.assertEqual(len(default.trials), 4)
        for parts in (1, 2):
            options = dict(loads=loads, mesh=seed, frequency_hz=HZ, subdivisions=parts)
            direct = solve(wires, source, **options)
            reference = Galerkin().solve(wires, source, **options)
            torch.testing.assert_close(direct.impedance_ohm, reference.impedance_ohm)
            torch.testing.assert_close(direct.load_loss_w, reference.load_loss_w)
            self.assertTrue((direct.load_loss_w > 0).all())
