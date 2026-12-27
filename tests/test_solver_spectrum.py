"""Elevated homogeneous-ground tests independent of the production contour."""

import unittest
from dataclasses import replace
from unittest.mock import patch

import numpy as np
import torch

from antsolve import parse_program
from antsolve.kernels import NEC2, Geometry, Plan, somnec
from antsolve.solvers.integrals import assembly, spectrum
from tests.reference.ground import SOMMERFELD, _ray, horizontal

K = NEC2.two_pi
EPS = 13 - 1.8j


def skew():
    a = torch.tensor([[-0.22, 0.05, 0.40], [0.16, 0.11, 0.62], [0, 0, 0.52]], dtype=torch.float64)
    b = torch.tensor([[-0.10, -0.03, 0.54], [0.19, 0.26, 0.6], [0, 0, 0.63]], dtype=torch.float64)
    length = (a - b).norm(dim=1)
    return Geometry(
        (a + b) / 2,
        (b - a) / length[:, None],
        length,
        torch.full_like(length, 0.001),
        a.new_tensor(1.0),
    )


def mixed():
    # Two low adjacent wires between two high wires 1.5 wavelengths apart.
    # All ten pairs share one cell and one height level.
    a = [[0.66, -0.02, 0.23], [0.70, 0.10, 0.26], [-0.04, 0, 0.66], [1.46, 0.02, 0.72]]
    b = [[0.74, 0.03, 0.27], [0.78, 0.06, 0.24], [0.04, 0.03, 0.74], [1.54, -0.02, 0.68]]
    a, b = torch.tensor(a, dtype=torch.float64), torch.tensor(b, dtype=torch.float64)
    length = (a - b).norm(dim=1)
    return replace(
        skew(),
        center=(a + b) / 2,
        direction=(b - a) / length[:, None],
        length=length,
        radius=torch.full_like(length, 0.001),
    )


def intervals(g):
    x, w = np.polynomial.legendre.leggauss(12)
    t = g.length.numpy()[:, None] * x / 2
    z = np.stack((np.ones_like(t), np.sin(K * t), np.cos(K * t) - 1), axis=-1)
    weights = z * (w[None, :] * g.length.numpy()[:, None] / 2)[:, :, None]
    u = g.direction.numpy()
    points = g.center.numpy()[:, None, :] + t[:, :, None] * u[:, None, :]
    return u, points, weights


def image(g):
    u, p, w = intervals(g)
    flip = np.array([1.0, 1.0, -1.0])
    field, _ = _ray(
        (u * flip)[None, None, :, None, :], p[:, :, None, None, :] - flip * p[None, None, :, :, :]
    )
    return np.einsum("irc,icjkz,iz,jkd->irjd", w.transpose(0, 2, 1), field, u, w).reshape(
        3 * len(u), -1
    )


def direct(g, eps=EPS, *, order=24, ends=(0, 1, 2, 3, 3.4, 3.7, 4.5, 6, 9), count=64):
    """Spatial Gauss panels and separate real propagating and evanescent axes."""
    u, points, w = intervals(g)
    x, weights = np.polynomial.legendre.leggauss(order)
    ends = np.asarray(ends)
    widths = np.diff(ends)[:, None] / 2
    mu = np.r_[(1 + x) / 2, -1j * (ends[:-1, None] + widths * (x + 1)).ravel()]
    wt = np.r_[weights / 2, 1j * (widths * weights).ravel()]
    phi = 2 * np.pi * np.arange(count) / count
    e = np.stack((np.cos(phi), np.sin(phi), np.zeros_like(phi)), axis=1)
    z = np.array([0, 0, 1])
    horizontal = np.sqrt(1 - mu**2)
    b = np.sqrt(eps - 1 + mu**2)
    te = (mu - b) / (mu + b)
    tm = (eps * mu - b) / (eps * mu + b)

    def transform(sign):
        delta = sign * horizontal[:, None, None] * e + mu[:, None, None] * z
        phase = np.exp(-1j * K * (delta @ points.reshape(-1, 3).T))
        moment = np.einsum("mfik,ikj->mfij", phase.reshape(len(mu), count, len(u), -1), w)
        s = (np.cross(z, e) @ u.T)[None]
        p = (sign * mu[:, None, None] * e - horizontal[:, None, None] * z) @ u.T
        return tuple((moment * a[..., None]).reshape(len(mu), count, -1) for a in (s, p))

    a, b = transform(1)
    c, d = transform(-1)
    scale = NEC2.eta * K * K / (4 * np.pi * count)

    def product(a, f, b):
        return a.reshape(-1, a.shape[-1]).T @ (b * (wt * f)[:, None, None]).reshape(-1, b.shape[-1])

    return scale * (product(a, te, c) + product(b, tm, d))


def reflect(g, eps=EPS):
    return spectrum.matrix(g, eps, spectrum.fraction(g))


class Spectrum(unittest.TestCase):
    def test_all_nine_moments_in_two_polarizations(self):
        g = skew()
        self.assertTrue((spectrum.fraction(g) == 1).all())
        z = reflect(g)
        torch.testing.assert_close(z, z.mT, rtol=0, atol=0)
        np.testing.assert_allclose(z.numpy(), direct(g), rtol=2e-8, atol=2e-13)

    def test_perfect_image_limit(self):
        g = skew()
        np.testing.assert_allclose(reflect(g, 1 - 1e30j).numpy(), image(g), rtol=1e-8, atol=2e-13)

    def test_angular_convergence_and_distant_members(self):
        g = skew()
        # A height range of several octaves, a pair near the lateral
        # integration limit and a repeat translated by 100 wavelengths.
        center = g.center.clone()
        center[1, 0] = 1.55
        center[2, 2] = 4.6
        g = replace(g, center=center)
        w = spectrum.fraction(g)
        self.assertTrue(((w > 0) & (w < 1)).any())
        z = reflect(g)
        torch.testing.assert_close(z, spectrum.matrix(g, EPS, w, extra=12), atol=2e-10, rtol=1e-8)
        h = replace(
            g,
            center=torch.cat((center, center + center.new_tensor([100, 0, 0]))),
            direction=g.direction.repeat(2, 1),
            length=g.length.repeat(2),
            radius=g.radius.repeat(2),
        )
        torch.testing.assert_close(reflect(h), torch.block_diag(z, z), rtol=2e-9, atol=1e-11)

    def test_mixed_heights_divide_one_block(self):
        g = mixed()
        w = spectrum.fraction(g)
        self.assertTrue((w > 0).all())
        i, j = torch.where(w.triu() > 0)
        limits = spectrum._limits(g)
        groups = spectrum._groups(g.center, i, j, *(c[i, j] for c in limits))
        # The three low pairs leave the seven that reach a high wire.
        self.assertEqual([len(rows) for rows in groups], [3, 7])
        self.assertEqual(torch.cat(groups).sort().values.tolist(), list(range(10)))
        z = reflect(g)
        torch.testing.assert_close(z, z.mT, rtol=0, atol=0)
        torch.testing.assert_close(z, spectrum.matrix(g, EPS, w, extra=12), atol=2e-10, rtol=1e-8)
        # Without the division the whole square uses the common rule.
        low, high, span = limits
        common = low.min().item(), high.max().item(), span.max().item()
        whole = spectrum._square(g, slice(None), EPS, common, 0)
        torch.testing.assert_close(z, whole, atol=2e-10, rtol=1e-8)
        # The division follows the pairs through a permutation and a translation.
        order = torch.tensor([2, 0, 3, 1])
        moved = replace(
            g,
            center=g.center[order] + g.center.new_tensor([100, -40, 0]),
            direction=g.direction[order],
            length=g.length[order],
        )
        index = (3 * order[:, None] + torch.arange(3)).flatten()
        torch.testing.assert_close(reflect(moved), z[index][:, index], atol=2e-10, rtol=1e-8)

    def test_fixed_group_has_no_geometry_graph(self):
        # Only the last high wire moves. The block of the two low wires is fixed.
        g = mixed()
        w = spectrum.fraction(g)
        active = torch.tensor([False, False, False, True])
        move = active[:, None].to(g.center.dtype)
        square = spectrum._square

        def run(hint):
            x = g.center.new_zeros(7, requires_grad=True)
            q = replace(
                g,
                center=g.center + move * x[4:],
                direction=g.direction + move * x[:3],
                length=g.length * (1 + move[:, 0] * x[3]),
            )
            graphs = []

            def record(*args, **kwargs):
                block = square(*args, **kwargs)
                graphs.append(block.requires_grad)
                return block

            with patch.object(spectrum, "_square", record):
                z = spectrum.matrix(q, EPS, w, active_intervals=hint)
            s = torch.view_as_real(z).flatten()
            probe = torch.linspace(-1, 1, s.numel(), dtype=s.dtype)
            return z.detach(), torch.autograd.grad(s @ probe, x)[0], graphs

        z, grad, full = run(None)
        same, hinted, pruned = run(active)
        # Without the hint every block is differentiated. With it, a block
        # needs no backward work, while the moving wire's block still does.
        self.assertTrue(all(full))
        self.assertTrue(any(pruned))
        self.assertFalse(all(pruned))
        torch.testing.assert_close(same, z, rtol=1e-10, atol=1e-13)
        self.assertTrue((grad != 0).all())
        torch.testing.assert_close(hinted, grad, rtol=1e-10, atol=0)

    def test_wide_batches_only_for_large_cpu_blocks_that_still_replay(self):
        cpu = torch.device("cpu")
        self.assertEqual(spectrum._rays(4, 10**6, cpu), 16384)
        self.assertEqual(spectrum._rays(256, 10**6, cpu), 256)
        self.assertEqual(spectrum._rays(1000, 1000, cpu), 196)
        # Too few rays to fill a wide batch: the ordinary batches and their replay stay.
        self.assertEqual(spectrum._rays(1000, 196, cpu), 65)
        self.assertEqual(spectrum._rays(1000, 1000, torch.device("cuda")), 65)
        self.assertEqual(spectrum._rays(10**6, 10, cpu), 1)

    def test_span_split_keeps_pairs_values_and_derivatives(self):
        g = mixed()
        w = spectrum.fraction(g)
        i, j = torch.where(w.triu() > 0)
        limits = [c[i, j] for c in spectrum._limits(g)]
        square = spectrum._square

        def run():
            x = g.center.new_zeros((4, 7), requires_grad=True)
            q = replace(
                g,
                center=g.center + x[:, 4:],
                direction=g.direction + x[:, :3],
                length=g.length * (1 + x[:, 3]),
            )
            calls = []

            def record(*args, **kwargs):
                calls.append(args[1])
                return square(*args, **kwargs)

            with patch.object(spectrum, "_square", record):
                z = spectrum.matrix(q, EPS, w)
            s = torch.view_as_real(z).flatten()
            probe = torch.linspace(-1, 1, s.numel(), dtype=s.dtype)
            return z.detach(), torch.autograd.grad(s @ probe, x)[0], len(calls)

        plain = spectrum._groups(g.center, i, j, *limits)
        z, grad, blocks = run()
        self.assertEqual(blocks, len(plain))
        # Thresholds small enough for ten pairs, and wide ray batches short enough to replay.
        small = patch.multiple(spectrum, _LARGE=2, _SMALL=1, _WIDE=2048, _ROWS=10**6)
        with small:
            self.assertEqual(spectrum._rays(4, 10**6, g.center.device), 512)
            parts = spectrum._groups(g.center, i, j, *limits)
            divided, slope, blocks = run()
        # The far pair of high wires leaves the block that reaches a high wire.
        self.assertGreater(len(parts), len(plain))
        self.assertEqual(blocks, len(parts))
        self.assertEqual(torch.cat(parts).sort().values.tolist(), list(range(10)))
        torch.testing.assert_close(divided, divided.mT, rtol=0, atol=0)
        torch.testing.assert_close(divided, z, atol=2e-10, rtol=1e-8)
        self.assertTrue((grad != 0).all())
        torch.testing.assert_close(slope, grad, rtol=1e-6, atol=1e-8)

    def test_table_overlap_and_explicit_cutoff(self):
        event = parse_program(horizontal(0.20, SOMMERFELD)).executions[0]
        table = somnec.generate(13, 0.005, 299.8)
        plan = Plan(event.model, kh=None, ground_table=table)
        g = plan.geometry()
        w = spectrum.fraction(g)
        self.assertTrue(((w > 0) & (w < 1)).all())
        old = assembly.fields(plan, g, spectral=False)[1]
        new = reflect(g, plan.sommerfeld.epsc)
        self.assertGreater((new - old).norm().item(), 1e-5)
        full = assembly.fields(plan, g, spectral=True)[1]
        blend = w.repeat_interleave(3, dim=0).repeat_interleave(3, dim=1)
        torch.testing.assert_close(full, old * (1 - blend) + new * blend)

        def shift(dz):
            changed = replace(g, center=g.center + dz * g.center.new_tensor([0, 0, 1]))
            return assembly.fields(plan, changed, spectral=True)[1][::3, ::3].real.sum()

        dz = g.center.new_zeros((), requires_grad=True)
        grad = torch.autograd.grad(shift(dz), dz)[0]
        diff = (shift(1e-6) - shift(-1e-6)) / 2e-6
        torch.testing.assert_close(grad, diff, rtol=2e-6, atol=2e-7)
        cutoff = Plan(event.model, kh=0.42, ground_table=table)
        torch.testing.assert_close(
            assembly.fields(cutoff, g, spectral=True)[1],
            assembly.fields(cutoff, g, spectral=False)[1],
            rtol=0,
            atol=0,
        )

    def test_partial_product_with_independent_equal_shapes(self):
        # Six intervals of two shapes. Equal shapes still move independently.
        base, shape = skew(), torch.tensor([0, 1, 0, 0, 1, 1])
        center = [[-0.2, 0, 0.5], [0.1, 0.1, 0.6], [0.05, -0.15, 0.55]]
        center += [[-0.1, 0.2, 0.65], [0.25, -0.05, 0.5], [0, 0.3, 0.7]]
        g = replace(
            base,
            center=base.center.new_tensor(center),
            direction=base.direction[shape],
            length=base.length[shape],
            radius=base.radius[shape],
        )
        low, high, span = spectrum._limits(g)
        limits = low.min().item(), high.max().item(), span.max().item()
        keep = torch.zeros(6, 6, dtype=torch.bool)
        keep[[0, 0, 1, 2, 3], [0, 2, 4, 5, 5]] = True
        mask = (keep | keep.T).repeat_interleave(3, 0).repeat_interleave(3, 1)

        def value(t, tiled=True):
            q = replace(
                g,
                center=g.center + t[:, 4:],
                direction=g.direction + t[:, :3],
                length=g.length * (1 + t[:, 3]),
            )
            # As in matrix(), the pairs derive from the differentiated geometry.
            pairs = torch.stack(torch.where((spectrum.fraction(q) > 0) & keep))
            z = spectrum._square(q, slice(None), EPS, limits, 0, pairs if tiled else None)
            return torch.view_as_real(z[mask]).flatten()

        t = g.center.new_zeros((6, 7))
        v = 0.2 * torch.arange(1.0, 43, dtype=t.dtype).sin().view(6, 7)
        dense, slope = torch.func.jvp(lambda t: value(t, False), (t,), (v,))
        d = (value(t + v * 1e-5, False) - value(t - v * 1e-5, False)) / 2e-5
        torch.testing.assert_close(slope, d, rtol=2e-6, atol=1e-9)
        with patch.object(spectrum, "_TILE", 1), patch.object(spectrum, "_BATCH", 512):
            self.assertIsNotNone(spectrum._tiles(6, torch.stack(torch.where(keep))))
            torch.testing.assert_close(value(t), dense, rtol=1e-9, atol=1e-12)
            sparse, fwd = torch.func.jvp(value, (t,), (v,))
            x = t.clone().requires_grad_()
            probe = torch.linspace(-1, 1, dense.numel(), dtype=t.dtype)
            grad = torch.autograd.grad(value(x) @ probe, x)[0]
        torch.testing.assert_close(sparse, dense, rtol=1e-9, atol=1e-12)
        torch.testing.assert_close(fwd, slope, rtol=1e-9, atol=1e-11)
        torch.testing.assert_close((grad * v).sum(), slope @ probe, rtol=1e-9, atol=1e-11)

    def test_geometry_derivatives(self):
        g = skew()

        def value(t):
            angle = t[0]
            c, s = angle.cos(), angle.sin()
            direction = g.direction[0]
            x, y, z = direction.unbind()
            axis = torch.stack((c * x - s * z, y, s * x + c * z))
            u = torch.cat((axis[None], g.direction[1:]))
            q = replace(
                g, center=g.center + t[1] * g.direction, direction=u, length=g.length * t[2]
            )
            return torch.view_as_real(reflect(q)[0:3, 3:9]).flatten()

        t = g.center.new_tensor([0.0, 0.0, 1.0], requires_grad=True)
        v = g.center.new_tensor([0.3, -0.21, 0.5])
        d = (value(t.detach() + v * 1e-5) - value(t.detach() - v * 1e-5)) / 2e-5
        _, fwd = torch.func.jvp(value, (t.detach(),), (v,))
        with patch.object(spectrum, "_BATCH", 512):
            s = value(t)
        probe = torch.linspace(-1, 1, s.numel(), dtype=t.dtype)
        grad = torch.autograd.grad(s @ probe, t)[0]
        torch.testing.assert_close(fwd, d, rtol=2e-6, atol=1e-9)
        torch.testing.assert_close(grad @ v, d @ probe, rtol=2e-7, atol=1e-9)
