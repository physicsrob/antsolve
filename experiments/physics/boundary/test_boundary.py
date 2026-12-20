"""Small checks for the research solver. Numerical refinement lives in study.py."""

import unittest

import numpy as np

from .body import Body, ETA, cube, sphere
from .reference import DIPOLE, mie, plane, source_slope
from .study import (
    CENTER,
    DIRECTIONS,
    K,
    LOSSY,
    POSITION,
    SIDE,
    illumination,
    incoming_flux,
    source_rhs,
    volume,
)


class DielectricTest(unittest.TestCase):
    def test_closed_oriented_surface(self):
        with self.assertRaisesRegex(ValueError, "closed surface"):
            Body(np.eye(3), [[0, 1, 2]], K)
        self.assertAlmostEqual(cube(CENTER, SIDE, 2, K, rings=3).volume, SIDE**3)
        corner = cube(CENTER, SIDE, 4, K, corner=3, width=2)
        self.assertAlmostEqual(corner.volume, SIDE**3)
        body = sphere(CENTER, 0.1, 2, 10, match_volume=True)
        self.assertAlmostEqual(body.volume, 4 * np.pi * 0.1**3 / 3)
        with self.assertRaisesRegex(ValueError, "passive"):
            body.medium(2 + 0.1j)

    def test_independent_panel_order_and_material_derivative(self):
        body = cube(CENTER, SIDE, 2, K, both=True)
        matrix = body.matrix(LOSSY)
        matrix[body.n :] *= -1
        self.assertLess(np.linalg.norm(matrix - matrix.T) / np.linalg.norm(matrix), 3e-5)
        h = 1e-4
        centered = (body.medium(LOSSY + h) - body.medium(LOSSY - h)) / (2 * h)
        exact = body.medium(LOSSY, derivative=True)
        self.assertLess(np.linalg.norm(centered - exact) / np.linalg.norm(exact), 1e-8)

    def test_sphere_dipole_reaction_and_sensitivities(self):
        body = sphere(CENTER, 0.1, 3, 10, match_volume=True)
        rhs = source_rhs(body)
        db = source_rhs(body, source_slope)
        for eps in (1, 2, 4 - 0.2j):
            with self.subTest(eps=eps):
                q = body.solve(eps, rhs)
                z = np.diag(body.reaction(rhs, q))
                dz = np.diag(body.reaction(db, q) + body.reaction(rhs, body.solve(eps, db)))
                de = np.diag(body.reaction(rhs, body.derivative(eps, rhs)))
                z0, dz0, de0 = DIPOLE[eps]
                if eps == 1:
                    self.assertGreater(np.linalg.norm(q), 0.01)
                    self.assertLess(np.max(abs(z)), 2.0)
                else:
                    np.testing.assert_allclose(z, z0, rtol=0.005)
                    np.testing.assert_allclose(dz, dz0, rtol=0.01)
                np.testing.assert_allclose(de, de0, rtol=0.01)
                for i, axis in enumerate(DIRECTIONS):
                    e, _ = body.fields(q[:, i], [POSITION])
                    ep, _ = body.potentials(q[:, i], [POSITION])
                    self.assertLess(abs(z[i] + e[0] @ axis), 1e-9)
                    self.assertLess(abs(z[i] + ep[0] @ axis), 1e-3)

                def displaced(offset):
                    b = source_rhs(body, position=POSITION + [0, 0, offset])
                    return np.diag(body.reaction(b, body.solve(eps, b)))

                h = 2e-6
                diff = (displaced(h) - displaced(-h)) / (2 * h)
                np.testing.assert_allclose(dz, diff, rtol=2e-7)

    def test_plane_wave_mie_with_power_and_phase(self):
        body = sphere(CENTER, 0.1, 2, 10, match_volume=True)
        rhs = body.test(*plane(body.k, body.points))
        eps = 4 - 0.2j
        psca, pext, f, b = illumination(body, rhs, body.solve(eps, rhs))
        factor = 2 * ETA / (np.pi * 0.1**2)
        calc = [psca * factor, pext * factor, f / 0.1, b / 0.1]
        np.testing.assert_allclose(calc, mie(1, eps), rtol=0.005)
        self.assertAlmostEqual(pext, -2 * np.pi * f.imag / (ETA * body.k), places=15)

    def test_local_refinement_next_to_cube(self):
        body = cube(CENTER, SIDE, 4, K, rings=4)
        q = body.solve(LOSSY, body.test(*plane(K, body.points)))
        with self.assertRaisesRegex(ValueError, "interface"):
            body.potentials(q, [[0.04, 0, 0]])
        e, _ = body.potentials(q, [[0.041, 0, 0]])
        # Independent n=32^3 VIE in ../volume/data/proximity.csv.
        ref = [0.29530211693 - 0.04457091741j, 0.00659462366 + 0.04663488079j]
        np.testing.assert_allclose(e[0, [0, 2]], ref, rtol=0.01)

    def test_lost_power_and_radiation_from_volume(self):
        body = cube(CENTER, SIDE, 2, K)
        rhs = body.test(*plane(K, body.points))
        q = body.solve(LOSSY, rhs)
        psca, pext, f, _ = illumination(body, rhs, q)
        incoming = incoming_flux(body, q, plane, 0.16, 9)
        loss, fv = volume(body, q, LOSSY, 6)
        self.assertGreater(incoming, 0)
        self.assertLess(abs((pext - psca) / incoming - 1), 1e-5)
        self.assertLess(abs(loss / incoming - 1), 0.003)
        self.assertLess(abs(fv / f - 1), 0.002)


if __name__ == "__main__":
    unittest.main()
