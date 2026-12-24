"""Per-entry checks for the nearby-pair reductions and their derivatives."""

import unittest
from functools import partial

import numpy as np
import torch

from antsolve import parse_program
from antsolve.solvers import sinusoidal as ss
from antsolve.solvers.problem import Conditions, Sampling, Wires
from tests.fixtures.wire_shapes import cases as wire_cases
from tests.reference.sinusoidal import _response
from tests.reference.wire.control import Study, hybrid
from tests.reference.wire.line_data import LIMIT, extended, rotated, supplied
from tests.reference.wire.lines import _fields, line
from tests.reference.wire.models import DOUBLETS, tilted_pair
from tests.reference.wire.quadrature import integrate
from tests.reference.wire.validate import _batch, _geometry, jacobians

CANDIDATES = ("regular", "weak", "edges", "edges-12")


def rule(method, *, endpoints=True, analytic=True):
    form = method.removesuffix("-12")
    order = 12 if form != method else 14
    near = partial(line, form=form, order=order, analytic=analytic)
    return partial(integrate, near=near, endpoints=endpoints)


def solver(method):
    return Study(partial(hybrid, rule=rule(method)))


def scaled_helix(solver):
    """Scale a conical helix horizontally and vertically."""
    deck = next(item.deck() for item in wire_cases() if item.name == "helix_cone")
    model = parse_program(deck).executions[0].model
    raw = Wires.from_model(model)
    sampling = Sampling.from_counts(tuple(w.n for w in model.wires), 1)
    ground = Conditions()
    drive = sampling.voltage_on_segment(10, 1.0)

    def impedance(x):
        scale = torch.stack((x[0], x[0], x[1]))
        wires = Wires(tuple(p * scale for p in raw.points_m), raw.ends, raw.radii_m)
        system = solver.prepare(wires, sampling, x.new_tensor(model.f * 1e6), conditions=ground)
        return 1 / system.excite((drive,)).port_currents_a[0]

    return impedance, deck


class LineRules(unittest.TestCase):
    def check_interactions(self, inputs, target, method, *, endpoints=True):
        m, d = jacobians(list(inputs.values()), rule(method, endpoints=endpoints))
        actual = np.concatenate((m[:, None], d), axis=1)
        self.assertEqual(actual.shape, target.shape)
        self.assertTrue(np.isfinite(actual).all() and np.isfinite(target).all())
        scaled = abs(actual - target) / (1 + abs(target))
        for name, errors in zip(inputs, scaled, strict=True):
            with self.subTest(pair=name, method=method, endpoints=endpoints):
                self.assertLess(errors.max(), LIMIT)

    def test_supplied_hessian_reference(self):
        inputs, target = supplied()
        self.assertEqual(target.shape, (11, 13, 3, 3))
        # Disable the parallel shortcut as well, so the new formulas have
        # to handle coincident wires and the exact limit of a relative tilt.
        for method in CANDIDATES:
            for shortcut in (True, False):
                self.check_interactions(inputs, target, method, endpoints=shortcut)

    @unittest.skipIf(np.finfo(np.longdouble).nmant < 63, "requires extended precision")
    def test_independent_length_scale_and_joint_controls(self):
        for inputs, target in (extended(), rotated()):
            for method in CANDIDATES:
                self.check_interactions(inputs, target, method)

    def test_source_first_matches_direct_line_field_before_testing(self):
        cases, _ = supplied()
        for name in ("given", "close_skew", "near_anti"):
            args = _batch([cases[name]])
            delta, u, v, S, T, a = args
            s = torch.linspace(-1, 1, 17, dtype=S.dtype) * S
            t = T * S.new_tensor([-1.0, 1.0])
            d = delta + s[:, None, None] * u - t[None, :, None] * v
            ids = torch.zeros(len(s), dtype=torch.long)
            field, trace = _fields(ids, d, u, v, T, a, "source", False)
            direct = _response(_geometry(*args), slice(0, 1), s[None] / ss.K, 8)[0, :, 1]
            scale = 1j * ss.NEC2.eta * ss.K / (4 * torch.pi)
            with self.subTest(name=name):
                self.assertIsNone(trace)
                torch.testing.assert_close(direct / scale, field, atol=2e-10, rtol=2e-10)

    def test_source_first_and_corner_form_on_skew_wires(self):
        cases, ref = supplied()
        # Use the same integration direction as the supplied question.
        for method in ("source", "corners", "weak", "regular", "edges"):

            def solve(*args):
                return line(*args, form=method, swap=False, order=24)

            m, d = jacobians([cases["given"], cases["close_skew"]], solve)
            with self.subTest(method=method):
                expected = ref[[list(cases).index(k) for k in ("given", "close_skew")]]
                np.testing.assert_allclose(m, expected[:, 0], rtol=1e-11, atol=1e-11)
                np.testing.assert_allclose(d, expected[:, 1:], rtol=1e-10, atol=1e-10)

    def test_analytical_derivatives_and_full_autodiff(self):
        cases, _ = supplied()
        inputs = [cases[k] for k in ("given", "close_skew", "parallel", "shared_tip", "near_anti")]
        for method in CANDIDATES:
            with self.subTest(method=method):
                exact = rule(method, endpoints=False)
                control = rule(method, endpoints=False, analytic=False)
                m, d = jacobians(inputs, exact)
                u, v = jacobians(inputs, control)
                np.testing.assert_allclose(m, u, atol=1e-12, rtol=1e-12)
                np.testing.assert_allclose(d, v, atol=1e-10, rtol=1e-10)
                # Reverse derivatives of both parts of a complex observable.
                args = _batch(inputs)
                delta, a = args[0].requires_grad_(), args[-1].requires_grad_()
                for part in ("imag", "real"):
                    for fn in (exact, control):
                        value = fn(*args)
                        dx, dr = torch.autograd.grad(getattr(value, part).sum(), (delta, a))
                        expected = getattr(d, part).sum(axis=(2, 3))
                        np.testing.assert_allclose(dx, expected[:, :3], rtol=2e-10, atol=2e-10)
                        np.testing.assert_allclose(dr, expected[:, -1], rtol=2e-10, atol=2e-10)

    def test_port_slopes_at_zero_tilt_and_on_bends(self):
        for method in CANDIDATES:
            for fn, x in (
                (tilted_pair, torch.zeros((), dtype=torch.float64)),
                (DOUBLETS["routed"].impedance, DOUBLETS["routed"].start()),
            ):

                def reactance(u):
                    return fn(solver(method), u).imag

                with self.subTest(method=method, shape=x.shape):
                    with torch.inference_mode():
                        base = reactance(x)
                    torch.testing.assert_close(base, reactance(x.requires_grad_()))
                    torch.testing.assert_close(
                        torch.func.jacfwd(reactance)(x),
                        torch.func.jacrev(reactance)(x),
                        rtol=1e-8,
                        atol=1e-8,
                    )
                    if x.ndim == 0:
                        self.assertAlmostEqual(
                            torch.autograd.grad(reactance(x), x)[0].item(), 5.184829465, places=7
                        )

    def test_tapered_helix_scale_derivatives(self):
        x = torch.ones(2, dtype=torch.float64)
        for method in CANDIDATES:
            with self.subTest(method=method):
                s = solver(method)
                fn, deck = scaled_helix(s)
                target = s.simulate(deck).results[0].impedances[0]
                self.assertLess(abs(fn(x).item() - target), 1e-8)
                self.assertTrue(
                    torch.autograd.gradcheck(
                        fn,
                        x.requires_grad_(),
                        eps=2e-5,
                        atol=2e-5,
                        rtol=2e-6,
                        check_forward_ad=True,
                    )
                )


if __name__ == "__main__":
    unittest.main()
