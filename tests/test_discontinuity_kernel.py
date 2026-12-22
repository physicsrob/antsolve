"""Offline EX 5 controls for the QDSRC and CABC source treatment."""

from dataclasses import replace
import unittest

import torch

from antsolve.kernels import Plan
from antsolve.kernels.discontinuity import excitation, solve
from antsolve.model import Model, Wire


def guide(frequency, loaded=False):
    wire = Wire(0, 8, (0.0, 0.0, -0.25), (0.0, 0.0, 0.25), 0.00001)
    loads = ((5, 0, 0, 0, 3.72e7, 0.0, 0.0),) if loaded else ()
    return Model((wire,), ((0, 5, 1.0 + 0j),), frequency, loads=loads)


def controls():
    a, b = (-0.2, -0.1, -0.05), (0.2, 0.1, 0.05)
    wire = Wire(17, 7, a, b, 0.001)
    tilted = Model((wire,), ((17, 3, 0.7 - 0.25j),), 285.0)
    return {
        "inclined": tilted,
        "reverse": replace(
            tilted, wires=(replace(wire, a=b, b=a),), sources=((17, 6, 0.7 - 0.25j),)
        ),
        "partial": replace(
            tilted,
            wires=(replace(wire, radius=0.0001),),
            f=240.0,
            loads=((5, 17, 4, 4, 3.72e7, 0.0, 0.0),),
        ),
        "short": replace(
            tilted, wires=(replace(wire, radius=0.0001),), sources=((17, 2, -0.4 + 0.9j),), f=20.0
        ),
    }


def prepare(model):
    plan = Plan(model)
    geom = plan.geometry()
    basis = plan.basis(geom)
    factors = torch.linalg.lu_factor(plan.assemble(geom, basis))
    return plan, geom, basis, factors


class DiscontinuityTests(unittest.TestCase):
    def assert_values(self, observed, expected):
        target = torch.tensor(expected, dtype=torch.complex128)
        torch.testing.assert_close(observed, target, rtol=1e-10, atol=0)

    def test_guide_endpoint_and_center(self):
        # The starred input port in NETWK and the ordinary current table
        # refer to different points on segment 5. Values are in amperes.
        for freq, loaded, feed, center in (
            (
                200,
                False,
                6.64061125243196e-5 + 0.0015793350271718768j,
                6.531369817701878e-5 + 0.0014319288352376836j,
            ),
            (
                250,
                False,
                0.000616983803139453 + 0.0035646602588891973j,
                0.0006062709396764516 + 0.003350333718287881j,
            ),
            (
                300,
                False,
                0.009390116055304166 - 0.005329089655712317j,
                0.009216847547017393 - 0.00541469182653233j,
            ),
            (
                300,
                True,
                0.0066443078712854695 - 0.0038666026921557743j,
                0.006521538761385053 - 0.003978244294898257j,
            ),
        ):
            with self.subTest(frequency=freq, loaded=loaded):
                (a, _, c), current = solve(*prepare(guide(freq, loaded)))
                self.assert_values(current, [feed])
                self.assert_values(a[4] + c[4], center)

    def test_loaded_drive_and_local_correction(self):
        plan, g, _, _ = prepare(guide(300, True))
        rhs, correction = excitation(plan, g)
        self.assert_values(
            rhs[4:6],
            [-23.76113494852257 - 0.04384140295286844j, 8.287135422154968 - 0.019977775526249384j],
        )
        delta = torch.stack(correction, 1)
        self.assertEqual(torch.count_nonzero(delta), 6)
        self.assert_values(
            delta[4:6],
            [
                [0.00800603196754348j, -0.0005488659425351931j, -0.008272343130230361j],
                [-0.002811542583117452j, 0.0005488659425351924j, 0.0027574477100767852j],
            ],
        )
        bare, _ = excitation(Plan(guide(300)), g)
        local = plan.model_loads(g) * (correction[0] + correction[2]) / (g.length * g.wavelength)
        torch.testing.assert_close(rhs - bare, local, rtol=1e-10, atol=1e-14)

    def test_complex_voltage_and_orientation(self):
        models = controls()
        for case, expected in (
            ("inclined", 0.004101358264849593 + 0.0031057636676970193j),
            ("reverse", 0.004101358230901728 + 0.0031057636515102885j),
            ("partial", 0.0006543473917144948 + 0.0014296784906655227j),
            ("short", -5.599364988295658e-05 - 2.48853808569902e-05j),
        ):
            with self.subTest(case=case):
                _, source = solve(*prepare(models[case]))
                self.assert_values(source, [expected])

    def test_factor_reuse(self):
        plan, g, basis, factors = prepare(guide(300))
        abc, source = solve(plan, g, basis, factors)
        ratio = 0.5 + 0.25j
        other = Plan(replace(plan.m, sources=((0, 5, ratio),)))
        scaled, port = solve(other, g, basis, factors)
        torch.testing.assert_close(port, ratio * source)
        torch.testing.assert_close(torch.stack(scaled), ratio * torch.stack(abc))

    def test_excluded_cases(self):
        model = guide(300)
        for kwargs in (
            dict(ground=1),
            dict(ek=True),
            dict(sources=((0, 1, 1.0),)),
            dict(sources=((0, 8, 1.0),)),
            dict(sources=((0, 4, 1.0), (0, 5, 1.0))),
            dict(loads=((0, 0, 5, 5, 10.0, 0.0, 0.0),)),
        ):
            plan = Plan(replace(model, **kwargs))
            with self.subTest(kwargs=kwargs), self.assertRaisesRegex(ValueError, "EX 5"):
                excitation(plan, plan.geometry())

    def test_length_gradient(self):
        plan = Plan(controls()["inclined"])

        def feed(scale):
            g = plan.geometry(starts=scale * plan.starts, ends=scale * plan.ends)
            basis = plan.basis(g)
            factors = torch.linalg.lu_factor(plan.assemble(g, basis))
            return solve(plan, g, basis, factors)[1]

        scale = torch.tensor(1.0, dtype=torch.float64, requires_grad=True)
        self.assertTrue(torch.autograd.gradcheck(feed, scale))
