"""Compiled CPU kernels against their tensor rules, with seeded pullbacks of all six inputs."""

import math
import unittest
from unittest.mock import patch

import torch

from antsolve import parse_program
from antsolve.kernels import Plan, somnec
from antsolve.solvers.integrals import _earth_cpu, soil
from antsolve.solvers.integrals.windows import Pair

DECK = """CE
GW 1 1 -.04 0 .05 0 0 .05 .001
GW 2 1 .02 .01 .05 .06 .01 .05 .001
GE
GN 2 0 0 0 13 .005
FR 0 1 0 0 299.8
EX 0 1 1 0 1
XQ
EN
"""
# Image displacement, receiver tangent, image direction and half lengths in
# wavelengths. Every switch lies strictly inside a receiver, between two nodes.
SOIL = (
    ((0.05, 0.03, 0.2), (0.6, 0, 0.8), (0, 0.6, -0.8), 0.02, 0.02),  # skew, inside the table
    ((0.03, 0, 0.1), (1, 0, 0), (1, 0, 0), 0.02, 0.02),  # parallel in y = 0, mirrored samples
    ((0.03, -0.006, 0.1), (0, 1, 0), (1, 0, 0), 0.02, 0.02),  # crossing, moving sign cut
    ((0, 0, 0.1), (0, 0, 1), (0, 0, -1), 0.02, 0.02),  # tall and collinear, aligned shift
    ((1.5, 0.4, 0.3), (0, 0.6, 0.8), (0.6, 0.8, 0), 0.05, 0.03),  # Norton ray only
    # Through the axis of a tall image: axial field, taper, then the full field.
    ((0.003, 0.004, 0.1), (0.3, 0.4, 0.75**0.5), (0, 0, -1), 0.02, 0.02),
    # Within three radii of the ground: the second sample fades from absent to one half.
    ((0.004, 0.006, 0.003), (0.8, 0, 0.6), (1, 0, 0), 0.004, 0.004),
    ((0.25, 0.1, 0.15), (0.48, 0.6, 0.64), (0.8, -0.36, -0.48), 0.1, 0.1),  # oblique, stencils
    ((0.9, 0.2, 0.25), (0.96, 0, 0.28), (0, 0.8, -0.6), 0.05, 0.05),  # leaves the table
)
FIXED = 4  # the one pair between fixed intervals, mid batch to expose a misplaced row
TWICE = [0, 1, 2]
ORDER = 6
NAMES = "blocks", "delta", "u", "v", "S", "T", "radius"
VALUE, SLOPE = 1e-9, 1e-7


def _random(seed, *shape, dtype=torch.float64):
    return torch.randn(*shape, dtype=dtype, generator=torch.Generator().manual_seed(seed))


def _pullback(rule, rows, seed, twice=False):
    """Blocks and seeded gradients of independent inputs, or a contraction of their Hessian."""
    leaves = [x.clone().requires_grad_() for x in rows]
    blocks = rule(*leaves)
    grads = torch.autograd.grad(blocks, leaves, seed, create_graph=twice)
    if twice:
        norm = sum(g.square().sum() for g in grads)
        grads = torch.autograd.grad(norm, leaves, allow_unused=True, materialize_grads=True)
    return blocks.detach(), *grads


class CompiledKernels(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        model = parse_program(DECK).executions[0].model
        cls.plan = Plan(model, kh=None, ground_table=somnec.generate(*model.soil, model.f))
        columns = [torch.tensor(x, dtype=torch.float64) for x in zip(*SOIL, strict=True)]
        cls.soil = (*columns, torch.full((len(SOIL),), 0.002, dtype=torch.float64))
        cls.j = torch.zeros(len(SOIL), dtype=torch.long)
        # Only the last interval is fixed, so only the last pair index has no moving end.
        n = cls.plan.n
        cls.ids = cls.j.clone()
        cls.ids[FIXED] = n * n - 1
        cls.live = torch.arange(n) < n - 1

    def close(self, actual, expected, tol):
        """Each row against its own scale, so a weak far row is not hidden by a strong near one."""
        self.assertEqual(len(actual), len(expected))
        for name, x, y in zip(NAMES, actual, expected):
            scale = y.abs().reshape(len(y), -1).amax(1)
            error = (x - y).abs().reshape(len(y), -1).amax(1)
            # Written so that a NaN on either side fails.
            bad = (~(error <= tol * (scale + 1e-6 * scale.max()))).nonzero().flatten().tolist()
            self.assertFalse(bad, f"{name} rows {bad}: {error[bad].tolist()}")

    def soil_rules(self, paired, ids, live=None):
        def compiled(*x):
            image = Pair(*x, self.j[: len(ids)])
            return _earth_cpu.blocks(self.plan, image, ORDER, paired, ids, live, workers=1)

        def stock(*x):
            return soil.sommerfeld(self.plan, Pair(*x, self.j[: len(ids)]), ORDER, paired=paired)

        return compiled, stock

    def test_soil_values_and_pullbacks_across_every_switch(self):
        seed = _random(5, len(SOIL), 3, 3, dtype=torch.complex128)
        unpaired, _ = self.soil_rules(False, self.ids)
        self.assertIsNone(unpaired(*self.soil))
        for live in (None, self.live):
            with self.subTest(masked=live is not None):
                compiled, stock = self.soil_rules(True, self.ids, live)
                # Without a gradient both sides may skip mirrored second samples.
                values = compiled(*self.soil)
                self.assertIsNotNone(values)
                self.close([values], [stock(*self.soil)], VALUE)
                expected = _pullback(stock, self.soil, seed)
                if live is not None:
                    for slope in expected[1:]:
                        slope[FIXED] = 0
                self.close(_pullback(compiled, self.soil, seed), expected, SLOPE)

    def test_soil_source_ray_tangency_and_receiver_near_image_axis(self):
        model = parse_program(DECK.replace("13 .005", "4 0")).executions[0].model
        plan = Plan(model, kh=None, ground_table=somnec.generate(*model.soil, model.f))
        # Undo the radius shift at the source foot, then sweep both sides of tangency.
        r, a = 0.28, 0.002
        angle = 0.3490658504 - math.asin(a / r)
        bare = math.sqrt(r * r - a * a)
        y, z = bare * math.cos(angle), bare * math.sin(angle)
        x = (1, 0, 0)
        cases = [((0, y, z + n * math.ulp(z)), x, x, 0.008, 0.022, a) for n in range(-10, 11)]
        cases.insert(10, (*SOIL[0], a))
        # A receiver along its own image axis, offset by h across it. The squared
        # normal is h * h for the whole receiver, so every node sits on the 1e-10
        # switch of the EFLD shift and of the transverse taper, where the last
        # bit of that sum selects the displacement.
        v = (0.6, 0, 0.8)
        e = tuple(c / math.sqrt(2) for c in (0.8, -1, -0.6))
        axis = []
        for n in range(-12, 13):
            h = 1e-5 + n * 1e-17
            delta = tuple(0.26 * p + h * q for p, q in zip(v, e, strict=True))
            axis.append((delta, v, v, 0.01, 0.01, 0.0002))
        mixed = [*axis[:12], (*SOIL[0], a), *axis[12:]]
        one = _random(5, 3, 3, dtype=torch.complex128)
        batches = (
            ("tangency", cases, _random(5, len(cases), 3, 3, dtype=torch.complex128)),
            ("axis", axis, one.repeat(len(axis), 1, 1)),
            ("axis mixed", mixed, one.repeat(len(mixed), 1, 1)),
        )
        for name, batch, seed in batches:
            with self.subTest(name):
                rows = [torch.tensor(c, dtype=torch.float64) for c in zip(*batch, strict=True)]
                j = torch.zeros(len(batch), dtype=torch.long)

                def compiled(*inputs, j=j):
                    return _earth_cpu.blocks(plan, Pair(*inputs, j), 12, True, j, workers=1)

                def stock(*inputs, j=j):
                    return soil.sommerfeld(plan, Pair(*inputs, j), 12, paired=True)

                expected = _pullback(stock, rows, seed)
                actual = _pullback(compiled, rows, seed)
                self.close(actual[:1], expected[:1], VALUE)
                self.close(actual, expected, SLOPE)

    def test_soil_second_derivative_replays_the_tensor_rule(self):
        rows = [x[TWICE] for x in self.soil]
        seed = _random(6, len(TWICE), 3, 3, dtype=torch.complex128)
        compiled, stock = self.soil_rules(True, self.ids[TWICE])
        expected = _pullback(stock, rows, seed, twice=True)
        self.close(_pullback(compiled, rows, seed, twice=True), expected, SLOPE)

    def test_soil_legacy_batched_vjp_replays_live_rows_across_tiles(self):
        compiled, stock = self.soil_rules(True, self.ids, self.live)
        seeds = torch.stack(
            [_random(seed, len(SOIL), 3, 3, dtype=torch.complex128) for seed in (7, 8)]
        )
        scalar = [_pullback(stock, self.soil, seed) for seed in seeds]
        expected = [torch.stack(values) for values in zip(*scalar, strict=True)]
        for grad in expected[1:]:
            grad[:, FIXED] = 0

        leaves = [x.clone().requires_grad_() for x in self.soil]
        blocks = compiled(*leaves)
        self.assertIsNotNone(blocks)
        with patch.object(_earth_cpu, "_TILE", 3):
            actual = torch.autograd.grad(blocks, leaves, seeds, is_grads_batched=True)
        for i in range(len(seeds)):
            with self.subTest(seed=i):
                self.close(
                    (blocks.detach(), *(g[i] for g in actual)),
                    tuple(x[i] for x in expected),
                    SLOPE,
                )
        for grad in actual:
            fixed = grad[:, FIXED]
            torch.testing.assert_close(fixed, torch.zeros_like(fixed), atol=0, rtol=0)

    def test_soil_few_live_rows_share_values_and_flags_but_no_gradient(self):
        # Five copies of two plain and two candidate flagged geometries. The
        # first copy, which stands for the others, is fixed. Later copies move.
        v = (0.6, 0, 0.8)
        e = tuple(c / math.sqrt(2) for c in (0.8, -1, -0.6))
        axis = (tuple(0.26 * p + 1e-5 * q for p, q in zip(v, e, strict=True)), v, v, 0.01, 0.01)
        base = [(*SOIL[0], 2e-3), (*SOIL[3], 2e-3), (*axis, 2e-4), (*SOIL[7], 2e-3)]
        rows = [torch.tensor(c, dtype=torch.float64) for c in zip(*(base * 5), strict=True)]
        moving = [4, 5, 8, 14]  # the plain geometry twice, and each candidate once
        n = self.plan.n
        ids = torch.full((5 * len(base),), n * n - 1)
        ids[moving] = 0
        j = torch.zeros_like(ids)
        seed = _random(11, len(ids), 3, 3, dtype=torch.complex128)

        def compiled(live):
            leaves = [x.clone().requires_grad_() for x in rows]
            image = Pair(*leaves, j)
            blocks = _earth_cpu.blocks(self.plan, image, ORDER, True, ids, live, workers=1)
            self.assertIsNotNone(blocks)
            return leaves, blocks, blocks.grad_fn.extra[3]

        def stock(*x):
            return soil.sommerfeld(self.plan, Pair(*x, j), ORDER, paired=True)

        # Without a mask every row is evaluated, which gives each its own flag.
        _, _, (_, flagged) = compiled(None)
        self.assertIsNotNone(flagged)
        with patch.object(_earth_cpu, "_values", wraps=_earth_cpu._values) as spy:
            leaves, blocks, (fast, slow) = compiled(self.live)
        self.assertEqual(len(spy.call_args.args[3].j), len(base))
        replayed = [k for k in moving if k in flagged.tolist()]
        self.assertTrue(0 < len(replayed) < len(moving))
        self.assertEqual(slow.tolist(), replayed)
        self.assertEqual(fast.tolist(), [k for k in moving if k not in replayed])
        values = blocks.detach()
        torch.testing.assert_close(values, values[: len(base)].repeat(5, 1, 1), atol=0, rtol=0)
        # Independent seeds: equal geometries take different gradients, and
        # the fixed copies none.
        expected = _pullback(stock, rows, seed)
        fixed = [k for k in range(len(ids)) if k not in moving]
        for slope in expected[1:]:
            slope[fixed] = 0
        self.close([values], expected[:1], VALUE)
        self.close((values, *torch.autograd.grad(blocks, leaves, seed)), expected, SLOPE)

    def test_soil_repeated_backward_with_inference_mode(self):
        compiled, _ = self.soil_rules(True, self.ids, self.live)
        leaves = [x.clone().requires_grad_() for x in self.soil]
        seed = _random(9, len(SOIL), 3, 3, dtype=torch.complex128)
        blocks = compiled(*leaves)
        self.assertIsNotNone(blocks)
        expected = torch.autograd.grad(blocks, leaves, seed, retain_graph=True)
        with torch.inference_mode():
            actual = torch.autograd.grad(blocks, leaves, seed)
        for grad, reference in zip(actual, expected, strict=True):
            torch.testing.assert_close(grad, reference, atol=1e-9, rtol=SLOPE)

    def test_soil_compiler_failure_falls_back_in_forward_and_backward(self):
        from numba.core.errors import TypingError

        from antsolve.solvers.integrals import _earth_batch

        compiled, stock = self.soil_rules(True, self.ids)
        seed = _random(10, len(SOIL), 3, 3, dtype=torch.complex128)
        expected = _pullback(stock, self.soil, seed)
        failure = TypingError("no kernel")
        for moving in (False, True):
            rows = [x.clone().requires_grad_(moving) for x in self.soil]
            with (
                self.subTest(moving=moving),
                patch.object(_earth_batch, "values", side_effect=failure) as values,
            ):
                with self.assertWarnsRegex(RuntimeWarning, "Numba compilation failed"):
                    self.assertIsNone(compiled(*rows))
                # Only the empty compile call ran, so no pair was computed.
                self.assertEqual([call.args[:2] for call in values.call_args_list], [(0, 0)])
        blocks = compiled(*rows)
        self.assertIsNotNone(blocks)
        with patch.object(_earth_batch, "adjoint", side_effect=failure) as adjoint:
            with self.assertWarnsRegex(RuntimeWarning, "Numba compilation failed"):
                actual = torch.autograd.grad(blocks, rows, seed)
        self.assertEqual([call.args[:2] for call in adjoint.call_args_list], [(0, 0)])
        self.close((blocks.detach(), *actual), expected, SLOPE)

    def test_forward_mode_inputs_are_declined(self):
        dual = torch.autograd.forward_ad
        with dual.dual_level():
            delta, *rest = self.soil
            image = Pair(dual.make_dual(delta, torch.ones_like(delta)), *rest, self.j)
            blocks = _earth_cpu.blocks(self.plan, image, ORDER, True, self.ids, workers=1)
            self.assertIsNone(blocks)


if __name__ == "__main__":
    unittest.main()
