"""Automatic CPU dispatch through the solver and smooth wire quadrature."""

import unittest
from types import SimpleNamespace
from unittest.mock import patch

import torch

from antsolve import DefaultSolver
from antsolve.design import Point, Soil, Voltage, mesh_for, wire
from antsolve.solvers.integrals import _cpu, _earth_cpu, assembly, pairs


def layout(gap, radius):
    # Only the driven dipole can move. The parallel rod is a stationary passive wire.
    a, b = Point(-0.01, 0, 0.05), Point(gap, 0, 0.05)
    return {
        "left": wire(Point(-0.25, 0, 0.05), a, radius=radius),
        "right": wire(b, Point(0.25, 0, 0.05), radius=0.001),
        "rod": wire(Point(-0.2, 0.06, 0.05), Point(0.2, 0.06, 0.05), radius=0.001),
    }, Voltage(a, b, radius=0.001)


class AutomaticCpuDispatch(unittest.TestCase):
    def solve(self, mesh, *, live):
        gap, radius = (
            torch.tensor(x, dtype=torch.float64, device="cpu", requires_grad=live)
            for x in (0.01, 0.001)
        )
        wire_map, blocks = assembly.wire_map, _earth_cpu.blocks
        matrices, workers, calls, replayed = [], [], [], []

        def capture_map(*args, **kwargs):
            result = wire_map(*args, **kwargs)
            matrices.append((result[0].detach(), kwargs["active_intervals"]))
            return result

        def capture_blocks(*args, **kwargs):
            result = blocks(*args, **kwargs)
            self.assertIsNotNone(result)
            workers.append(kwargs["workers"])
            # Pairs, whether a mask came along, and whether a graph went in or out.
            graph = result.requires_grad or any(x.requires_grad for x in args[1][:-1])
            calls.append((len(result), len(args) > 5 or "active_intervals" in kwargs, graph))
            return result

        def capture_replay(evaluate, value, *coordinates):
            replayed.append(len(value))
            return replay(evaluate, value, *coordinates)

        threads, replay = torch.get_num_threads(), assembly.replay
        with (
            patch.object(assembly, "wire_map", capture_map),
            patch.object(assembly, "replay", capture_replay),
            patch.object(_earth_cpu, "blocks", capture_blocks),
            torch.set_grad_enabled(live),
        ):
            z = (
                DefaultSolver()
                .solve(
                    *layout(gap, radius),
                    mesh=mesh,
                    frequency_hz=300e6,
                    ground=Soil(13, 0.005),
                    ground_model="sommerfeld",
                )
                .impedance_ohm
            )
        grads = None
        if live:
            grads = torch.stack(
                [
                    torch.stack(torch.autograd.grad(part, (gap, radius), retain_graph=True))
                    for part in (z.real, z.imag)
                ]
            )
        self.assertEqual(torch.get_num_threads(), threads)
        ((matrix, mask),) = matrices
        return SimpleNamespace(
            z=z.detach(),
            matrix=matrix,
            mask=mask,
            grads=grads,
            workers=workers,
            calls=calls,
            replayed=replayed,
        )

    def test_fixed_soil_dispatch(self):
        mesh = mesh_for(*layout(0.01, 0.001), counts={"left": (3,), "right": (3,), "rod": (4,)})
        for live, threshold in ((True, "_GRAD_PAIRS"), (False, "_VALUE_PAIRS")):
            with self.subTest(live=live):
                ref = self.solve(mesh, live=live)
                self.assertEqual(ref.workers, [])
                with patch.object(assembly, threshold, 1):
                    actual = self.solve(mesh, live=live)
                self.assertTrue(actual.workers)
                for workers in actual.workers:
                    self.assertEqual(workers, _cpu.worker_count())
                    self.assertGreaterEqual(workers, 1)
                    self.assertLessEqual(workers, min(6, torch.get_num_threads()))
                scale = ref.matrix.abs().max().item()
                torch.testing.assert_close(actual.matrix, ref.matrix, rtol=1e-9, atol=1e-10 * scale)
                torch.testing.assert_close(actual.z, ref.z, rtol=1e-9, atol=0)
                if live:
                    self.assertIsNotNone(ref.mask)
                    self.assertTrue(ref.mask.any() and not ref.mask.all())
                    torch.testing.assert_close(actual.mask, ref.mask)
                    self.assertGreater(ref.grads.abs().min(), 0)
                    torch.testing.assert_close(actual.grads, ref.grads, rtol=1e-6, atol=1e-8)

    def test_few_live_pairs_share_compiled_values(self):
        # Enough pairs for the tiled replay, far too few live ones for the compiled backward.
        counts = {"left": (8,), "right": (8,), "rod": (10,)}
        mesh = mesh_for(*layout(0.01, 0.001), counts=counts)
        ref = self.solve(mesh, live=True)
        self.assertEqual(ref.workers, [])
        with patch.object(assembly, "_VALUE_PAIRS", 1):
            actual = self.solve(mesh, live=True)
        torch.testing.assert_close(actual.mask, ref.mask)
        self.assertTrue(ref.mask.any() and not ref.mask.all())
        total = len(ref.mask) ** 2
        live = total - int((~ref.mask).sum()) ** 2
        self.assertGreater(total, 512)
        self.assertLess(live, assembly._GRAD_PAIRS)
        # One detached forward of the distinct pairs, without the mask of a backward.
        ((distinct, masked, graph),) = actual.calls
        self.assertLess(distinct, total)
        self.assertFalse(masked or graph)
        self.assertEqual(actual.workers, [_cpu.worker_count()])
        # Only the live rows replay, with or without the compiled values.
        self.assertEqual(sum(ref.replayed), live)
        self.assertEqual(sum(actual.replayed), live)
        scale = ref.matrix.abs().max().item()
        torch.testing.assert_close(actual.matrix, ref.matrix, rtol=1e-9, atol=1e-10 * scale)
        torch.testing.assert_close(actual.z, ref.z, rtol=1e-9, atol=0)
        self.assertGreater(ref.grads.abs().min(), 0)
        torch.testing.assert_close(actual.grads, ref.grads, rtol=1e-6, atol=1e-8)

    def test_smooth_pairs_replay_in_tiles(self):
        # Half lengths and center offsets in radians for three well-separated wire pairs.
        s = torch.tensor([0.06, 0.07, 0.08], dtype=torch.float64, device="cpu", requires_grad=True)
        delta = s.new_tensor([[2.5, 0.8, 0.1], [3.1, 0.6, -0.2], [2.7, -0.5, 0.3]])
        u = s.new_tensor([1.0, 0.0, 0.0]).expand(3, -1)
        v = s.new_tensor([0.6, 0.8, 0.0]).expand(3, -1)
        radius = s.new_full((3,), 0.006).requires_grad_()

        def evaluate():
            value = torch.view_as_real(pairs.integrate(delta, u, v, s, 0.9 * s, radius))
            seed = s.new_tensor([0.7, -0.4]).expand_as(value)
            ordinary = torch.autograd.grad(value, (s, radius), seed, retain_graph=True)
            # The graph is recorded normally, then differentiated in inference mode.
            with torch.inference_mode():
                inference = torch.autograd.grad(value, (s, radius), seed)
            torch.testing.assert_close(inference, ordinary, rtol=1e-12, atol=1e-14)
            return value.detach(), ordinary, inference

        expected = evaluate()
        with (
            patch.multiple(pairs, _REPLAY_SAMPLES=1, _REPLAY_TILE=32),
            patch.object(pairs, "replay", wraps=pairs.replay) as replay,
        ):
            actual = evaluate()
        self.assertEqual(replay.call_count, 2)
        torch.testing.assert_close(actual, expected, rtol=2e-11, atol=2e-13)
