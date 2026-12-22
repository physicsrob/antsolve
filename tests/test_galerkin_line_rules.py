"""Per-entry checks for the nearby-pair reductions and their derivatives."""

import unittest

import numpy as np
import torch

from experiments.galerkin.sinusoidal import _response
from experiments.integration.line_checks import CANDIDATES, compare, rule
from experiments.integration.line_data import LIMIT, extended, rotated, supplied
from experiments.integration.line_systems import scaled_wire, solver
from experiments.integration.lines import _fields, line
from experiments.integration.models import DOUBLETS, tilted_pair
from experiments.integration.validate import _batch, _geometry, jacobians
from antsolve.solvers import sinusoidal as ss


class LineRules(unittest.TestCase):
    def test_supplied_hessian_reference(self):
        inputs, target = supplied()
        self.assertEqual(target.shape, (11, 13, 3, 3))
        # Disable the parallel shortcut as well, so the new formulas have
        # to handle coincident wires and the exact limit of a relative tilt.
        for method in CANDIDATES:
            for shortcut in (True, False):
                for row in compare(inputs, target, rule(method, endpoints=shortcut)):
                    with self.subTest(pair=row.pair, method=method, shortcut=shortcut):
                        self.assertLess(row.scaled, LIMIT)
                        self.assertEqual(row.misses, 0)

    @unittest.skipIf(np.finfo(np.longdouble).nmant < 63, "requires extended precision")
    def test_independent_length_scale_and_joint_controls(self):
        for inputs, target in (extended(), rotated()):
            for method in CANDIDATES:
                for row in compare(inputs, target, rule(method)):
                    with self.subTest(label=row.pair, method=method):
                        self.assertLess(row.scaled, LIMIT)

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
                _, fn, deck = scaled_wire("helix", s)
                target = s.simulate(deck.data, dialect=deck.dialect).results[0].impedances[0]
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
