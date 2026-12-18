"""Independent receiver and source integrals for a horizontal wire at λ = 1 m."""

from dataclasses import replace
import unittest

import numpy as np
import torch

from experiments.galerkin import sinusoidal
from experiments.solvers import Galerkin
from experiments.solvers.deck import _conditions, _wires
from experiments.solvers.problem import Sampling
from necneo import parse_program
from necneo.kernels import NEC2, Plan, ground_wave, somnec
from tests.test_ground_kernel import oblique
from tests.test_solver_ground_reflection import K, _Quadrature, _ray

SCREEN = "GN 0 32 0 0 13 .005 .103 .001"
SOMMERFELD = "GN 2 0 0 0 13 .005"


def horizontal(height, ground):
    return f"""CE
GW 1 7 -.25 0 {height} .25 0 {height} .001
GE 1
{ground}
FR 0 1 0 0 299.8
EX 0 1 4 0 1
XQ
EN
"""


def _cubic(grid, x, y):
    """Direct Lagrange interpolation of ERH and EPH in SOMNEC region 3."""

    def stencil(t, n):
        start = (3 * np.floor(t / 3)).astype(int).clip(0, n - 4)
        q = t - start
        weights = np.stack(
            [
                -(q - 1) * (q - 2) * (q - 3) / 6,
                q * (q - 2) * (q - 3) / 2,
                -q * (q - 1) * (q - 3) / 2,
                q * (q - 1) * (q - 2) / 6,
            ],
            axis=-1,
        )
        return start[..., None] + np.arange(4), weights

    i, a = stencil(x, grid.shape[0])
    j, b = stencil(y, grid.shape[1])
    data = grid[i[..., :, None], j[..., None, :], 2:4]
    return np.einsum("...i,...j,...ijk->k...", a, b, data)


def _table_x(region, dx, radius, height):
    # The x-oriented source shifts the receiver to y = −a. The receiving
    # tangent picks out cos²(phi) ERH − sin²(phi) EPH.
    rho = np.hypot(dx, radius)
    r = np.hypot(rho, height)
    theta = np.arctan2(height, rho)
    assert (r > 0.2).all() and (theta > 0.3490658504).all()
    erh, eph = _cubic(region.numpy(), (r - 0.2) / 0.1, (theta - 0.3490658504) / 0.1745329252)
    return np.exp(-1j * K * r) / r * (dx**2 * erh - radius**2 * eph) / rho**2


def _norton_x(eps, dx, radius, height):
    # Take the image alone from the *separate* cylindrical RP 1 routine.
    # GWAVE still contains the point image represented in the wire term.
    rho = np.hypot(dx, radius)
    r = torch.from_numpy(np.hypot(rho, height))
    rk = -1j * K * r
    sine = height / r
    image = torch.exp(rk) / r, sine, 1 - sine**2, rk, (1 - 1 / rk) / rk
    zero = torch.zeros_like(r)
    _, _, erh, _, eph = ground_wave._gwave((zero,) * 5, image, 1 / np.sqrt(eps))
    projected = (dx**2 * erh.numpy() - radius**2 * eph.numpy()) / rho**2
    # Restore exactly the historical SFLDS normalization for the point
    # dipole that must be removed from the GWAVE contribution.
    factor = 4.77134 / (NEC2.eta / (4 * np.pi * K))
    return projected + factor * (eps - 1) / (eps + 1) * _dipole_x(dx, radius, height)


def _dipole_x(dx, radius, height):
    ray = np.stack(np.broadcast_arrays(dx, -radius, height), -1)
    return _ray(np.array([1.0, 0.0, 0.0]), ray)[0][..., 0]


class _Horizontal(_Quadrature):
    """Use ordinary Gauss panels in Cartesian x, with analytic switch points."""

    def __init__(self, plan, g, trial, order):
        super().__init__(g, plan.soil, trial, order)
        self.height = 2 * self.centers[0, 2]
        self.screen = plan.screen
        self.table = plan.sommerfeld.table if plan.sommerfeld else None
        axis = self.centers[:, 0]
        if self.screen:
            # For equal heights the specular x is the midpoint.
            width = self.screen.radius * self.screen.count
            edge = 2 * np.sqrt(self.screen.length**2 - width**2)
            cuts = np.concatenate((edge - axis, -edge - axis))
        elif self.height**2 < 0.95:
            edge = np.sqrt(0.95 - self.height**2)
            cuts = np.concatenate((axis + edge, axis - edge))
        else:
            # Resolve the rapid polarization change across the image axis.
            cuts = np.concatenate((axis - 2 * self.radius, axis, axis + 2 * self.radius))
        x, w = np.polynomial.legendre.leggauss(order)
        half = g.length[0].item() / 2
        receivers, weights = [], []
        for center, local in zip(axis, trial.numpy(), strict=True):
            ends = np.unique(np.r_[-half, half, np.clip(cuts - center, -half, half)])
            widths = np.diff(ends) / 2
            s = (ends[:-1, None] + widths[:, None] * (x + 1)).flatten()
            basis = np.stack([np.ones_like(s), np.sin(K * s), np.cos(K * s) - 1], axis=-1)
            receivers.append(center + s)
            weights.append((basis @ local) * np.outer(widths, w).reshape(-1, 1))
        self.x = np.concatenate(receivers)[:, None]
        self.test = np.concatenate(weights)

    def screen_factor(self, dx, a):
        # Decompose the soil/screen admittance explicitly. Horizontal x
        # fields see only TM because every specular point is on the x axis.
        screen = self.screen
        width = screen.count * screen.radius
        rho = np.hypot(self.x - dx / 2, width)
        wire = 1j * NEC2.screen_scale / screen.count * rho * np.log(rho / width)
        soil = np.sqrt(self.eps)
        u = np.where(rho <= screen.length, wire / (NEC2.eta + soil * wire), 1 / soil)
        c = self.height / np.sqrt(dx**2 + self.height**2 + a**2)
        b = u * np.sqrt(1 - u**2 * (1 - c**2))
        return (c - b) / (c + b)

    def image_matrix(self):
        a, h = self.radius[0], self.height
        center = self.x - self.centers[:, 0]
        dx = self.x[..., None] - self.xyz[..., 0]
        image = _dipole_x(dx, a, h)
        if self.screen:
            z = self.screen_factor(center, a)[..., None] * image
        else:
            z = (self.eps - 1) / (self.eps + 1) * image
            near = center**2 + h**2 <= 0.95
            if near.any():
                z[near] -= _table_x(self.table.regions[2], dx[near], a, h)
            if (~near).any():
                # The Norton substitution weights the integrated source
                # moment, holding its center ray fixed across source nodes.
                z[~near] -= _norton_x(self.eps, center[~near], a, h)[:, None]
        return self.test.conj().T @ z.reshape(len(self.x), -1) @ self.weighted


def measure(height, ground, table, *, profile=NEC2):
    event = parse_program(horizontal(height, ground)).executions[0]
    plan = Plan(event.model, ground_table=table, profile=profile)
    g = plan.geometry()
    trial = sinusoidal._trial(plan, g)
    matrix, _ = sinusoidal.galerkin_matrix(plan, g, trial)
    free = Plan(parse_program(horizontal(height, "GN -1")).executions[0].model)
    direct, _ = sinusoidal.galerkin_matrix(free, g, trial)
    ref = _Horizontal(plan, g, trial, 20)
    first = _Horizontal(plan, g, trial, 12).image_matrix()
    expected = ref.image_matrix()
    actual = (matrix - direct).numpy()
    size = np.linalg.norm(expected)
    return np.linalg.norm(actual - expected) / size, np.linalg.norm(first - expected) / size


class GroundIntegralTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.table = somnec.generate(13, 0.005, 299.8)

    def test_sommerfeld_points_across_the_norton_boundary(self):
        for h in (0.24, 0.46, 0.58):
            with self.subTest(height=h):
                error, refinement = measure(h, SOMMERFELD, self.table)
                self.assertLess(refinement, 1e-6)
                self.assertLess(error, 1e-4)
                # Tighten only the historical source-integration tolerance.
                # The independently integrated receiver is unchanged.
                tight = replace(NEC2, romberg_tolerance=1e-7)
                refined, _ = measure(h, SOMMERFELD, self.table, profile=tight)
                self.assertLess(refined, 3e-6)

    def test_screen_edge_inside_a_receiving_interval(self):
        error, refinement = measure(0.24, SCREEN, None)
        self.assertLess(refinement, 1e-12)
        self.assertLess(error, 1e-9)

    def test_oblique_constant_fields_before_projection(self):
        # The source-integration tolerance uses the Cartesian vector norm,
        # including the transverse fields lost in a tangent-only calculation.
        plan = Plan(replace(oblique(), ek=False), ground_table=self.table)
        g = plan.geometry()
        rows, cols = slice(11, None), slice(0, 11)
        s = g.length[rows, None] * g.center.new_tensor([-0.38, 0.25])
        points = g.center[rows, None] + g.direction[rows, None] * s[..., None]
        x, w = np.polynomial.legendre.leggauss(16)
        half = g.length[cols, None].numpy() / 2
        for mirror, factor in ((None, 1), (plan, np.array([1, 1, -1]))):
            _, constant = sinusoidal._response(g, rows, s, 8, image_plan=mirror, constant=True)
            axis = g.direction[cols, None].numpy() * factor
            source = g.center[cols, None].numpy() * factor + (half * x)[..., None] * axis
            rays = points[:, :, None, None].numpy() - source
            e, _ = _ray(axis, rays, g.radius[rows, None, None, None].numpy())
            expected = (e * (w * half)[..., None]).sum(-2)
            np.testing.assert_allclose(constant[:, :, cols], expected, rtol=1e-10, atol=1e-11)

    def test_geometry_derivatives_include_moving_switches(self):
        cuts = Sampling.from_counts((7,), 1)
        feed = cuts.voltage_on_segment(4, 1)
        for ground, h, axis, shift in ((SOMMERFELD, 0.46, 2, 0.0), (SCREEN, 0.24, 0, 0.025)):
            event = parse_program(horizontal(h, ground)).executions[0]
            body = _wires(event.model)
            conditions = _conditions(event, cuts, {event.job: self.table}, "free")
            if ground == SOMMERFELD:
                frequency = torch.tensor(299.8e6, dtype=torch.float64, requires_grad=True)
                with self.assertRaisesRegex(ValueError, "fixed frequency"):
                    Galerkin().prepare(body, cuts, frequency, conditions=conditions)

            def impedance(x):
                delta = torch.eye(3, dtype=x.dtype)[axis] * x
                wires = replace(body, points_m=tuple(p + delta for p in body.points_m))
                system = Galerkin().prepare(wires, cuts, 299.8e6, conditions=conditions)
                return 1 / system.excite((feed,)).port_currents_a[0]

            x = torch.tensor(shift, dtype=torch.float64, requires_grad=True)
            with self.subTest(ground=ground):
                self.assertTrue(
                    torch.autograd.gradcheck(impedance, x, eps=1e-5, rtol=1e-5, atol=1e-5)
                )
