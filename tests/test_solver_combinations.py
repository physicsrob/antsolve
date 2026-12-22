"""Joint EK, KH and ground transitions in loaded Galerkin wire equations."""

import unittest
from copy import copy
from dataclasses import replace
from math import hypot, sqrt

import numpy as np
import torch

from experiments.integration.study import LineControl
from antsolve import Galerkin, parse_program
from antsolve.kernels import Plan, somnec
from antsolve.solvers.deck import _conditions, _wires
from antsolve.solvers.integrals import windows
from antsolve.solvers.problem import Sampling
from tests.test_solver_ground_integrals import SCREEN, SOMMERFELD


def _elbow(ground, parts=1, table=None):
    h, kh = (0.14, 0.327) if ground == SCREEN else (0.47, 0.981)
    text = f"""CE
GW 1 7 -.34 0 {h} .01 0 {h} .003
GW 2 5 .01 0 {h} .18 .10 {h + .06} .0007
GE 1
{ground}
EK
KH 0 0 0 0 {kh}
LD 2 1 0 0 120 2e-8 0
LD 5 0 0 0 1e6
LD 3 2 2 4 220 3e-8 0
FR 0 1 0 0 299.8
EX 2 1 1 0 50 67 30 0 0 .55
XQ
EN
"""
    event = parse_program(text).executions[0]
    sampling = Sampling.from_counts((7, 5), parts)
    conditions = _conditions(event, sampling, {event.job: table}, "free")
    return _wires(event.model), sampling, conditions, event.incident


def _stations(plan, g, i):
    """Find transitions independently on this elbow by fitting three samples.

    KH tests a sphere. The screen tests the specular point on a circle,
    which is also quadratic after clearing its height denominator.
    """
    h = float(g.length[i]) / 2
    points = g.center[i].numpy() + np.array([-h, 0, h])[:, None] * g.direction[i].numpy()
    centers = g.center.numpy()
    images = centers * [1, 1, -1]
    # Resolve end fields with a geometric series of distances from either tip.
    ends = h * (1 - 0.25 ** np.arange(5))
    cuts = [-h, h, *ends, *-ends]

    def split(values):
        for left, mid, right in values.T:
            for root in np.roots([(right + left) / 2 - mid, (right - left) / 2, mid]):
                if np.isreal(root) and abs(root) < 1:
                    cuts.append(h * root.real)

    def distance(centers):
        return ((points[:, None] - centers) ** 2).sum(-1)

    for group in (centers, images):
        split(distance(group) + float(g.radius[i]) ** 2 - plan.kh**2)
    if plan.screen:
        screen = plan.screen
        r2 = (screen.length**2 - (screen.radius * screen.count) ** 2) / float(g.wavelength) ** 2
        q = centers[:, 2:] * points[:, None, :2] + points[:, None, 2:] * centers[:, :2]
        split((q**2).sum(-1) - r2 * (centers[:, 2] + points[:, None, 2]) ** 2)
    else:
        split(distance(images) - 0.95)
    # This fixture has a single EK interchange, on the thin leg at its join.
    if plan.wid[i] == 1 and plan.wid[i - 1] == 0:
        sine = hypot(0.10, 0.06) / hypot(0.17, 0.10, 0.06)
        cuts.append(sqrt(0.003**2 - 0.0007**2) / sine - h)
    return np.unique(cuts)


def _elbow_reference(system):
    """Directly sample the NEC extended field with off-center receivers.

    Keep all the original sources and their EK flags. Appended probes have
    distinct IDs so INTX never applies its center-only diagonal formula.
    """
    plan, g = copy(system.plan), system.geometry
    plan.profile = replace(plan.profile, romberg_tolerance=1e-8)
    if plan.sommerfeld:
        plan.sommerfeld = copy(plan.sommerfeld)
        plan.sommerfeld.profile = plan.profile
    x, w = np.polynomial.legendre.leggauss(28)
    stations, weights, owners = [], [], []
    for i in range(plan.n):
        cuts = _stations(plan, g, i)
        widths = np.diff(cuts)[:, None] / 2
        stations.append((cuts[:-1, None] + widths * (1 + x)).flatten())
        weights.append((widths * w).flatten())
        owners.extend([i] * len(stations[-1]))
    s = torch.from_numpy(np.concatenate(stations))
    weight = torch.from_numpy(np.concatenate(weights))
    axis = g.direction[owners]
    probes = replace(
        g,
        center=torch.cat((g.center, g.center[owners] + axis * s[:, None])),
        direction=torch.cat((g.direction, axis)),
        radius=torch.cat((g.radius, g.radius[owners])),
    )
    n = plan.n
    plan.idx = torch.arange(n + len(s))
    rows = slice(n, None)
    direct, field = plan._interactions(probes, rows, "legacy", False, sources=slice(n))
    image, _ = plan._interactions(probes, rows, "legacy", True, field, sources=slice(n))
    a, b, c = (d + i for d, i in zip(direct, image, strict=True))
    projected = torch.stack((-a, -b, a - c), -1).flatten(1)
    phase = s * plan.profile.two_pi
    tests = torch.stack((torch.ones_like(s), phase.sin(), phase.cos() - 1), 1)
    receiver = (weight[:, None] * tests).to(projected.dtype)
    trial = system.trial
    tested = torch.einsum("ia,iaj->ij", receiver, trial[owners])
    return tested.mH @ projected @ trial.flatten(0, 1)


class ExtendedKernelCrossings(unittest.TestCase):
    def test_loaded_elbow_at_the_screen_and_sommerfeld_transitions(self):
        table = somnec.generate(13, 0.005, 299.8)
        for ground, parts in ((SCREEN, 1), (SCREEN, 2), (SOMMERFELD, 1)):
            with self.subTest(ground=ground, parts=parts):
                wires, sampling, conditions, wave = _elbow(ground, parts, table)
                # Check the original EK and cutoff reactions in isolation.
                system = LineControl().prepare(
                    wires, sampling, 299.8e6, conditions=conditions, retain=True
                )
                trial = system.trial
                matrix = _elbow_reference(system)
                expected = system.loads.galerkin(matrix, system.mean, trial)
                self.assertLess((system.matrix - expected).norm() / expected.norm(), 5e-10)
                coeff = torch.linalg.solve(expected, system._incident(wave))
                reference = trial[:, 0] @ coeff
                a, _, c = system.illuminate(wave)._abc
                self.assertLess((a + c - reference).norm() / reference.norm(), 5e-10)

    def test_two_crossings_of_the_image_axis_only(self):
        text = """CE
GW 1 3 -.12 0 .12 -.22 0 .22 .003
GW 2 3 .02 0 .08 .14 0 .08 .0007
GE 1
GN 1
EK
FR 0 1 0 0 299.8
EX 0 1 2 0 1
XQ
EN
"""
        model = parse_program(text).executions[0].model
        plan = Plan(model)
        g = plan.geometry()
        # The reflected axis x = z crosses at the receiver's midpoint.
        half = sqrt(2 * (0.003**2 - 0.0007**2))
        index = torch.tensor([4 * plan.n])
        for image, equal in ((True, False), (False, False), (True, True)):
            pair = windows.pairs(g, index, image=image)
            radius = pair.a if equal else g.radius[pair.j]
            cuts = torch.cat(windows.radial(pair, radius))
            local = cuts[cuts.abs() < pair.S]
            if image and not equal:
                torch.testing.assert_close(
                    local.sort().values, g.length.new_tensor([-half, half]), rtol=0, atol=1e-13
                )
            else:
                self.assertEqual(len(local), 0)

    def test_radii_derivatives_include_the_motion_of_the_ek_boundary(self):
        wires, sampling, conditions, _ = _elbow(SCREEN)
        feed = sampling.voltage_on_segment(4, 1)

        def measurements(radii_mm):
            body = replace(wires, radii_m=tuple(radii_mm * 1e-3))
            system = Galerkin().prepare(body, sampling, 299.8e6, conditions=conditions)
            response = system.excite((feed,))
            return 1 / response.port_currents_a[0], 1e3 * response.loss_w

        radii = torch.tensor([3.0, 0.7], dtype=torch.float64, requires_grad=True)
        # Radius is in mm. A micrometre resolves the small resistive
        # derivative above roundoff in the short terminal intervals.
        self.assertTrue(torch.autograd.gradcheck(measurements, radii, eps=1e-3, rtol=1e-5))
