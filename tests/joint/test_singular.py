"""Independent checks of the swept circular PEC self interaction."""

from dataclasses import replace
from math import pi
import unittest

import numpy as np

from antsolve.solvers.joint import curved, round
from antsolve.solvers.joint.types import ETA


def gauss(order):
    x, w = np.polynomial.legendre.leggauss(order)
    return 0.5 * (x + 1), 0.5 * w


def straight_charge(a, length, k, m, order=32):
    """Pure cos(m phi) charge, supported by a sin(m phi) hoop current.

    Average the absolute azimuth and axial origin exactly, then split the
    separation square into two triangles to remove the 1/R singularity.
    """
    p, w = gauss(order)
    ratio = p[None, :]
    p = p[:, None]
    result = 0j
    for axial, angle in ((p, p * ratio), (p * ratio, p)):
        delta = pi * angle
        r = np.hypot(length * axial, 2 * a * np.sin(delta / 2))
        g = np.exp(-1j * k * r) / (4 * pi * r)
        term = np.cos(m * delta) * ((a * k / m) ** 2 * np.cos(delta) - 1)
        result += w @ (p * (1 - axial) * g * term) @ w
    return 1j * ETA * k * length**2 * result


def join(a, length, radius, k, order=12, angles=24):
    """Bubbles on a straight and a quarter circle sharing the rim at z=0.

    Use explicit Cartesian coordinates. Three pyramids split the cube of
    distances from the shared rim and relative azimuth. Reflection symmetry
    makes the mean-azimuth integral identical for both signs of the latter.
    """
    p, w = gauss(order)
    phi = 2 * pi * np.arange(angles) / angles
    weight = np.einsum("i,j,k->ijk", w, w, w)[..., None] / angles
    scale, u, v = np.ix_(p, p, p, [1])[:3]
    arc = radius * pi / 2
    value = 0j
    for face in range(3):
        components = [scale * u, scale * v]
        components.insert(face, scale)
        x, y, angle = components
        theta = (pi / 2) * y
        psi = phi + pi * angle
        rho = radius - a * np.cos(psi)
        dx = radius - rho * np.cos(theta) - a * np.cos(phi)
        dy = a * (np.sin(psi) - np.sin(phi))
        dz = rho * np.sin(theta) + length * x
        r = np.sqrt(dx**2 + dy**2 + dz**2)
        g = np.exp(-1j * k * r) / (4 * pi * r)
        axial = np.cos(theta) * rho / radius * 16 * x * (1 - x) * y * (1 - y)
        charge = 16 * (2 * x - 1) * (1 - 2 * y) / (k**2 * length * arc)
        value += (scale**2 * weight * g * (axial - charge)).sum()
    return 1j * ETA * k * length * arc * value


class SingularChecks(unittest.TestCase):
    def test_high_harmonics_of_coincident_rings(self):
        a, length, k = 0.001, 0.002, 350.0
        tube = round.Path((0, 0, 0), (0, 0, 1)).line(length, 1).tube(a, m=9)
        z = curved.matrix(tube, k)
        np.testing.assert_equal(z, np.diag(z.diagonal()))
        for m in (1, 3, 7, 9):
            ref = straight_charge(a, length, k, m)
            np.testing.assert_allclose(z.diagonal()[2 * m - 1 : 2 * m + 1], ref, rtol=2e-9)

    def test_common_rim(self):
        a, length, radius, k = 0.001, 0.002, 0.002, 350.0
        tube = (
            round.Path((0, 0, -length), (0, 0, 1))
            .line(length, 1)
            .arc(radius, (1, 0, 0), 1)
            .tube(a, m=2)
        )
        z = curved.matrix(tube, k)
        ref = join(a, length, radius, k)
        np.testing.assert_allclose(z[-2, -1], ref, rtol=2e-8)
        np.testing.assert_allclose(z, z.T, rtol=0, atol=2e-13)

    def test_subdivision_preserves_smooth_and_joining_currents(self):
        # Restrict two panels to their four halves, then test with the same
        # restricted functions. Both the current and its divergence must agree.
        def tube(panels):
            return (
                round.Path((0, 0, 0), (0, 0, 1), (3, 4, 0))
                .line(0.002, panels)
                .arc(0.002, (1, 0, 0), panels)
                .tube(0.001, m=2)
            )

        k = 350.0
        coarse, fine = tube(1), tube(2)
        transfer = np.zeros((fine.n, coarse.n))
        p = 2 * coarse.m + 1
        # Interpolate the axial endpoint coefficients at 1/2, 1 and 3/2.
        transfer[: 3 * p, :p] = np.kron([[0.5], [1.0], [0.5]], np.eye(p))
        transfer[0, -2] = transfer[2 * p, -1] = 1
        # Hoop mean and charge harmonics are constant on each panel.
        transfer[3 * p : -4, p:-2] = np.kron(np.repeat(np.eye(2), 2, axis=0), np.eye(p))
        # Each half retains a quarter of the original quadratic correction.
        transfer[-4:, -2:] = 0.25 * np.repeat(np.eye(2), 2, axis=0)
        z = curved.matrix(coarse, k)
        refined = transfer.T @ curved.matrix(fine, k) @ transfer
        self.assertLess(np.max(abs(z - refined)) / np.max(abs(z)), 2e-9)

    def test_reversed_legs(self):
        # One path, two opposite legs and a 0.2 mm surface gap. Their
        # nearest points need not be at matching transported azimuths.
        a, radius, length, k = 0.001, 0.0011, 0.0004, 350.0
        tube = (
            round.Path((0, 0, -length), (0, 0, 1))
            .line(length, 1)
            .arc(radius, (1, 0, 0), 1)
            .arc(radius, (0, 0, -1), 1)
            .line(length, 1)
            .tube(a, m=2)
        )
        # Integrate in all four physical coordinates. The two axial
        # tangents have dot product -1. The hoop vectors have dot product
        # cos(phi+psi) because the second leg has reversed orientation.
        p, w = gauss(9)
        phi = 2 * pi * np.arange(104) / 104
        psi = phi[:, None]
        xy = (2 * radius - a * (np.cos(phi) + np.cos(psi))) ** 2 + (
            a * (np.sin(phi) - np.sin(psi))
        ) ** 2
        hoop = (k * a) ** 2 * np.cos(phi + psi) * np.sin(phi) * np.sin(psi) - np.cos(phi) * np.cos(
            psi
        )
        bubble = charge = 0j
        for i, u in enumerate(p):
            for j, v in enumerate(p):
                r = np.sqrt(xy + (length * (1 - u - v)) ** 2)
                g = w[i] * w[j] * np.exp(-1j * k * r) / (4 * pi * r)
                axial = 16 * (
                    u * (1 - u) * v * (1 - v) + (1 - 2 * u) * (1 - 2 * v) / (k * length) ** 2
                )
                bubble -= axial * g.mean()
                charge += (hoop * g).mean()
        z = curved.matrix(tube, k)
        # The first cos charge coefficient follows the three shared rings
        # and each panel's independent mean hoop current.
        modes = 2 * tube.m + 1
        first = 3 * modes + 1
        last = 6 * modes + 1
        ref = 1j * ETA * k * length**2 * np.array([bubble, charge])
        np.testing.assert_allclose([z[-4, -1], z[first, last]], ref, rtol=2e-8)

    def test_narrow_inner_rim(self):
        # The inside of the turn is only 5% of a wire radius from the
        # bend axis. Change both the quadrature and the angular origin.
        def turn(first, order):
            path = round.Path((0, 0, 0), (0, 0, 1), first)
            tube = path.arc(0.00105, (1, 0, 0), 1).tube(0.001, m=2)
            return curved.matrix(tube, 350.0, order=order)

        z = turn((1, 0, 0), 16)
        transfer = np.eye(6)
        for m in (1, 2):
            phase = m * np.arctan2(4, 3)
            c, s = np.cos(phase), np.sin(phase)
            pair = slice(2 * m - 1, 2 * m + 1)
            transfer[pair, pair] = [[c, -s], [s, c]]
        rotated = turn((3, 4, 0), 8)
        scale = np.sqrt(np.max(abs(z), axis=1))
        error = abs(rotated - transfer.T @ z @ transfer) / np.outer(scale, scale)
        self.assertLess(error.max(), 2e-9)

    def test_axial_subspace_on_a_long_graded_tube(self):
        # The shortest panel is smaller than the radius. Split the long
        # straight at a section boundary and include the axial-only case,
        # which has no hoop unknowns at all.
        path = round.Path((0, 0, 14), (0, 0, -1)).line(14, 12, grading=4).line(0.04, 2)
        mean = path.tube(0.001, m=0)
        full = path.tube(0.001, m=2)
        end = mean.panels - 1
        selected = np.r_[np.arange(end) * (2 * full.m + 1), full.n - mean.panels : full.n]
        z = curved.matrix(full, 0.149)
        reference = z[np.ix_(selected, selected)]
        np.testing.assert_allclose(curved.matrix(mean, 0.149), reference, rtol=1e-10, atol=1e-9)

    def test_zero_curvature_limit(self):
        # Hold the arclength fixed and take the bend radius to infinity.
        def path():
            return round.Path((0, 0, 0), (0, 0, 1))

        length, a, k = 0.002, 0.001, 350.0
        straight = curved.matrix(path().line(length, 1).tube(a, m=2), k)
        theta = 1e-7
        turn = path().arc(length / theta, (np.sin(theta), 0, np.cos(theta)), 1)
        z = curved.matrix(turn.tube(a, m=2), k)
        self.assertLess(np.max(abs(z - straight)) / np.max(abs(straight)), 1e-7)
        np.testing.assert_allclose(z.diagonal(), straight.diagonal(), rtol=3e-10)

    def test_validation(self):
        tube = round.Path((0, 0, 0), (0, 1, 0)).line(0.003, 1).tube(0.001, m=0)
        for order in (3, 4.5, 21):
            with self.assertRaises(ValueError):
                curved.matrix(tube, 1.0, order=order)
        for k in (0.0, -1.0, np.nan, np.inf):
            with self.assertRaises(ValueError):
                curved.matrix(tube, k)
        for invalid in (replace(tube, m=10), replace(tube, length=np.array([0.0]))):
            with self.assertRaises(ValueError):
                curved.matrix(invalid, 1.0)
