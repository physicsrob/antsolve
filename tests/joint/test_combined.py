"""Dielectric heat and reception with reflection, including the field of a body's own image."""

from math import pi
import unittest

import torch

from antsolve import DefaultSolver
from antsolve.design import PerfectGround, Soil
from antsolve.solvers.joint import box, round_dipole, surface
from antsolve.solvers.joint.types import ETA

CENTER = (0.025, 0.175, 0.23)
PERMITTIVITY = 3 - 0.2j
FREQUENCY = 325e6


def panel():
    return box(CENTER, (0.08, 0.06, 0.10), (2, 1, 2))


def dipole(z=0.21):
    return round_dipole((-0.19, 0, z), (0.19, 0, z), 0.002, 0.012, m=0, arm=6, parts=2)


class SoilAndSolid(unittest.TestCase):
    def test_explicit_images_of_metal_and_solid(self):
        solid = panel()
        # Reflect the actual triangulation. Keep the normals pointing out.
        image = surface(solid.points * [1, 1, -1], solid.triangles[:, ::-1], closed=True)
        solver = DefaultSolver()
        full = solver.solve_surfaces(
            (dipole(), dipole(-0.21)),
            frequency_hz=FREQUENCY,
            solids=(solid, image),
            epsilon_r=(PERMITTIVITY, PERMITTIVITY),
            voltage=(1, -1),
            order=12,
            mutual_order=10,
        )
        above = solver.solve_surfaces(
            dipole(),
            frequency_hz=FREQUENCY,
            solid=solid,
            epsilon_r=PERMITTIVITY,
            ground=PerfectGround(),
            ground_order=14,
            order=12,
            mutual_order=10,
        )
        check = dict(atol=2e-10, rtol=3e-6)
        torch.testing.assert_close(above.current, full.current[0], **check)
        directions = [[0, 0, 1], [0, 0.6, 0.8], [0.8, 0, 0.6]]
        torch.testing.assert_close(above.far_field(directions), full.far_field(directions), **check)
        probes = [[0.04, 0.09, 0.13], [-0.2, 0.4, 0.12]]
        torch.testing.assert_close(above.near_field(probes), full.near_field(probes), **check)
        torch.testing.assert_close(above.radiated_power(), full.radiated_power() / 2, **check)
        heat = above.absorbed_power()
        self.assertGreater(heat, 0.0)
        torch.testing.assert_close(heat, full.absorbed_powers()[0], rtol=1e-5, atol=1e-13)
        torch.testing.assert_close(
            above.inward_flux(CENTER, 0.085, order=14), heat, rtol=5e-4, atol=1e-12
        )

    def test_real_ground_work_reciprocity_and_material_gradient(self):
        solver = DefaultSolver()
        system = solver.prepare_surfaces(
            dipole(),
            frequency_hz=FREQUENCY,
            solid=panel(),
            ground=Soil(13, 0.005),
            conductivity=58e6,
            ground_order=10,
        )

        def at(x):
            return system.solve(epsilon_r=PERMITTIVITY + x[0], shifts=((0, 0, 0), (0, x[1], x[2])))

        location = torch.zeros(3, dtype=torch.float64, requires_grad=True)
        tx = at(location)
        output = tx.power_split(order=10)
        heat = tx.absorbed_power()
        total = output.total + heat + tx.conductor_losses.sum()
        self.assertGreater(heat, 0.0)
        self.assertGreater(output.ground_evanescent, 0.0)
        torch.testing.assert_close(total, tx.accepted_power, rtol=1e-5, atol=1e-13)
        (jac,) = torch.autograd.grad(heat, location)
        with torch.no_grad():
            step = 0.00002
            for axis, x in enumerate(step * torch.eye(3, dtype=torch.float64)):
                numeric = (at(x).absorbed_power() - at(-x).absorbed_power()) / (2 * step)
                torch.testing.assert_close(jac[axis], numeric, rtol=1e-4, atol=1e-11)
            torch.testing.assert_close(
                tx.inward_flux(CENTER, 0.085, order=14), heat, rtol=5e-4, atol=1e-12
            )
            direction = (0, 0.8, 0.6)
            rx = system.solve(epsilon_r=PERMITTIVITY, voltage=0, incident=(direction, (1, 0, 0)))
            torch.testing.assert_close(
                -1j * tx.k * ETA * rx.current / (4 * pi),
                tx.far_field([direction])[0, 0],
                atol=1e-9,
                rtol=1e-6,
            )
            torch.testing.assert_close(
                rx.inward_flux(CENTER, 0.085, order=14), rx.absorbed_power(), rtol=2e-3, atol=1e-11
            )
        short = system.without_solid().solve()
        self.assertGreater(abs(short.impedance - tx.impedance), 1e-7)


if __name__ == "__main__":
    unittest.main()
