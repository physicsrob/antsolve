"""Conforming interfaces between finite dielectrics in an air background."""

import unittest
from dataclasses import replace

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.solvers.joint import LayeredBox, box, round_dipole
from antsolve.solvers.joint import composite


def block(**options):
    return replace(
        LayeredBox((0.08, 0.0, 0.0), (0.08, 0.04, 0.04), (2, 1, 1), axis=0, interfaces=(0.08,)),
        **options,
    )


def rod(dx=0.0):
    return round_dipole((dx, 0, -0.22), (dx, 0, 0.22), 0.001, 0.005, m=0, arm=7, parts=1)


class Geometry(unittest.TestCase):
    def test_edges_have_one_current_at_a_triple_junction(self):
        for axis in range(3):
            center = (0.08, 0.0, 0.0)
            n = [1] * 3
            n[axis] = 2
            shape = block(axis=axis, interfaces=(center[axis],), divisions=tuple(n))
            regions = composite.snapshot(shape)
            # Two cubes with one shared triangulated face. Only the diagonal
            # on that face is completely hidden from the exterior.
            self.assertEqual(regions.n, 30)
            self.assertEqual(regions.edges, 31)
            counts = np.bincount(np.concatenate([indices for _, indices in regions.parts]))
            self.assertEqual(sum(counts[: regions.n] == 2), 4)
            self.assertEqual(counts[-1], 2)

    def test_fixed_interfaces_and_counts(self):
        for kw in (
            dict(interfaces=(0.12,)),
            dict(interfaces=()),
            dict(interfaces=(0.10, 0.09)),
            dict(interfaces=(0.08, 0.08)),
            dict(interfaces=(float("nan"),)),
            dict(interfaces=(torch.tensor(0.09, requires_grad=True),)),
            dict(axis=-1),
            dict(axis=True),
            dict(divisions=(0, 1, 1)),
            dict(divisions=(1, 10**10, 1)),
            dict(size=(0.01, 0, 0.02)),
        ):
            with self.subTest(kw=kw), self.assertRaises(ValueError):
                block(**kw)

    def test_arbitrary_positions_and_seam_orientation(self):
        shape = block(divisions=(4, 2, 3), interfaces=(0.051, 0.086))
        body = composite.snapshot(shape)
        self.assertEqual(len(body.parts), 3)
        np.testing.assert_allclose(body.parts[0][0].points[:, 0].max(), 0.051)
        np.testing.assert_allclose(body.parts[1][0].points[:, 0].max(), 0.086)
        # Across every panel, a consistent global current gives opposite
        # equivalent sources when viewed from inside the other medium.
        faces = {}

        def add(s, indices, sign):
            for face, labels in zip(s.triangles, s.mapping, strict=True):
                pts = list(map(tuple, s.points[face]))
                order = sorted(range(3), key=lambda i: pts[i])
                f = tuple(pts[i] for i in order)
                coeff = indices[abs(labels) - 1] + 1
                flux = np.sign(labels) * coeff * sign
                faces[f] = faces.get(f, 0) + flux[order]

        add(body, np.arange(body.n), -1)
        for region, idx in body.parts:
            add(region, idx, 1)
        self.assertTrue(all((v == 0).all() for v in faces.values()))

    def test_external_budget_counts_hidden_interfaces(self):
        body = block()
        ref = DefaultSolver().prepare_surfaces(
            rod(), frequency_hz=300e6, solid=box(body.center, body.size, body.divisions)
        )
        limit = 16 * ref.unknowns**2
        with self.assertRaisesRegex(ValueError, "max_matrix_bytes"):
            DefaultSolver(max_matrix_bytes=limit).prepare_surfaces(rod(), frequency_hz=300e6, solid=body)
        prepared = DefaultSolver().prepare_surfaces(rod(), frequency_hz=300e6, solid=body)
        self.assertEqual(prepared.unknowns, ref.unknowns + 2)
        self.assertEqual(prepared.without_solid().unknowns, rod().surface.n)
        with self.assertRaisesRegex(ValueError, "2 finite values"):
            prepared.solve(epsilon_r=3)


def system(solid, port=None):
    return DefaultSolver().prepare_surfaces(
        rod() if port is None else port, frequency_hz=300e6, solid=solid, order=8, mutual_order=7
    )


class Interfaces(unittest.TestCase):
    def test_transparent_interface_converges_to_unsplit_solution(self):
        # Two different meshes on the same physical object. An invisible
        # internal boundary needs no fitted contact impedance or air gap.
        errors = []
        for divisions in ((2, 1, 1), (4, 2, 2)):
            spec = block(divisions=divisions)
            result = system(spec).solve(epsilon_r=(4, 4))
            whole = system(box(spec.center, spec.size, spec.divisions)).solve(epsilon_r=4)
            errors.append(abs(result.impedance.item() - whole.impedance.item()))
            self.assertLess(abs((result.radiated_power() / result.accepted_power).item() - 1), 2e-6)
        self.assertLess(errors[1], 5e-4)
        self.assertLess(errors[1], errors[0] / 5)

    def test_air_in_one_half_reproduces_the_other_half_alone(self):
        # The shared face is now a *real* interface and some of the
        # exterior boundary vanishes. Test both material orderings.
        errors = []
        for d in (1, 2):
            joined = system(block(divisions=(2 * d, d, d)))
            pair = []
            for center, materials in ((0.06, (10, 1)), (0.10, (1, 10))):
                cube = box((center, 0, 0), (0.04,) * 3, (d,) * 3)
                single = system(cube).solve(epsilon_r=10)
                combined = joined.solve(epsilon_r=materials)
                pair.append(abs((combined.impedance - single.impedance).item()))
            errors.append(pair)
        for coarse, fine in zip(*errors, strict=True):
            self.assertLess(fine, coarse)

    def test_reciprocity_and_radiation_for_four_two_port_excitations(self):
        # Radiation is an independent test of the real part of work
        # in the lossless case. Include a complex mixture of sources.
        s = system(block(), (rod(), rod(0.18)))
        ep = (2.0, 6.0)
        y = s.admittance_matrix(epsilon_r=ep)
        torch.testing.assert_close(y, y.T, rtol=3e-13, atol=1e-15)
        self.assertTrue(torch.all(torch.linalg.eigvalsh(y.real) > 0))
        v = torch.tensor([[1, 0], [0, 1], [1, 1], [1, 1j]], dtype=torch.complex128)
        for volts, solution in zip(v, s.solve_drives(v, epsilon_r=ep), strict=True):
            torch.testing.assert_close(solution.current, y @ volts, rtol=1e-12, atol=1e-15)
            self.assertLess(
                abs((solution.radiated_power() / solution.accepted_power).item() - 1), 2e-5
            )

    def test_loss_and_layer_order_are_physical(self):
        s = system(block())
        eps = (2 - 0.3j, 6 - 0.5j)
        forward = s.solve(epsilon_r=eps)
        heat = forward.absorbed_powers()
        self.assertEqual(tuple(heat.shape), (1,))
        self.assertGreater(heat[0].item(), 1e-6)
        self.assertLess(
            abs((forward.radiated_power() + heat[0]) / forward.accepted_power - 1), 1e-10
        )
        reverse = s.solve(epsilon_r=eps[::-1])
        self.assertGreater(abs(forward.impedance - reverse.impedance), 0.01)
        again = s.solve(epsilon_r=eps)
        torch.testing.assert_close(forward.current, again.current)

    def test_shift_with_fixed_layers_and_cold_cache(self):
        s = system(block())
        eps = (2.1, 6.0)
        shift = torch.zeros((2, 3), dtype=torch.float64)
        direction = torch.zeros_like(shift)
        direction[1, 0] = 1.0

        def result(x):
            return s.solve(epsilon_r=eps, shifts=x).impedance

        value, slope = torch.func.jvp(result, (shift,), (direction,))
        torch.testing.assert_close(result(shift), value)
        h = 1.0e-5
        fd = (result(shift + h * direction) - result(shift - h * direction)) / (2 * h)
        torch.testing.assert_close(fd, slope, rtol=1e-5, atol=1e-7)

    def test_material_slopes_forward_reverse_and_new_solves(self):
        s = system(block())
        eps = torch.tensor([2 - 0.1j, 6 - 0.3j], dtype=torch.complex128, requires_grad=True)
        t = torch.tensor([1.2 + 0.04j, -0.4 + 0.13j], dtype=torch.complex128)

        def result(e):
            return s.solve(epsilon_r=e).impedance

        z = result(eps)
        g = torch.autograd.grad(z.real, eps)[0]
        value, slope = torch.func.jvp(result, (eps.detach(),), (t,))
        torch.testing.assert_close(value, z)
        torch.testing.assert_close(torch.vdot(g, t).real, slope.real, atol=1e-10, rtol=1e-9)
        h = 2e-4
        diff = (result(eps.detach() + h * t) - result(eps.detach() - h * t)) / (2 * h)
        torch.testing.assert_close(slope, diff, rtol=1e-5, atol=1e-7)

    def test_multiple_objects_place_and_remove_one_composite(self):
        spec = block(interfaces=(0.07, 0.09))
        far = box((-0.10, 0, 0), (0.04, 0.04, 0.04), (1, 1, 1))
        p = DefaultSolver().prepare_surfaces(rod(), frequency_hz=300e6, solids=(spec, far), order=8)
        eps = (2, 3, 4, 5)
        z = p.solve(epsilon_r=eps)
        self.assertEqual(len(z.absorbed_powers()), 2)
        r = p.without_solid(0).solve(epsilon_r=5)
        self.assertGreater(abs(r.impedance - z.impedance), 0.05)
        with self.assertRaisesRegex(ValueError, "3 finite Cartesian"):
            p.solve(epsilon_r=eps, shifts=((0, 0, 0),) * 5)
        with self.assertRaises(ValueError):
            p.solve(epsilon_r=eps, shifts=((0, 0, 0), (-0.08, 0, 0), (0, 0, 0)))


if __name__ == "__main__":
    unittest.main()
