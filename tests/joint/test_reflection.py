"""Reciprocity, work and live translations of reflected surface operators."""

import unittest
from dataclasses import replace
from unittest.mock import patch

import numpy as np
import torch

from antsolve.solvers.joint import _reflection as reflect
from antsolve.solvers.joint import _spectrum, coupling, mixed, round
from antsolve.solvers.joint.types import ETA, K_PER_HZ
from tests.joint.fixtures import tetrahedron, tile
from tests.joint.quadrature import samples

K = K_PER_HZ * 300e6
SOIL = complex(13, -59.96 * (299.8 / 300) * 0.005)
SEA = complex(81, -59.96 * (299.8 / 300) * 5)
MIRROR = np.array([1.0, 1.0, -1.0])


def panels():
    """The prescribed flat and tilted currents from the detached-panel study."""
    result = []
    for origin, a, b in [
        ([-17, -12, 12], [15, 0, 0], [0, 15, 0]),
        ([5, -8, 12], [12, 4, 3], [-3, 11, 9]),
    ]:
        base = tile()
        points = (origin + base.points[:, :2] @ np.array([a, b])) * 0.001
        result.append(replace(base, points=points))
    return tuple(result)


def free_work(bodies):
    """Real free-space resistance matrix from independent all-sky integration."""
    z, w = np.polynomial.legendre.leggauss(10)
    phi = 2 * np.pi * np.arange(20) / 20
    z, phi = np.repeat(z, len(phi)), np.tile(phi, len(z))
    rho = np.sqrt(1 - z * z)
    dirs = np.stack([rho * np.cos(phi), rho * np.sin(phi), z], axis=1)
    fields = []
    for body in bodies:
        x, j = samples(body, np.ones(1))
        a = np.exp(1j * K * (dirs @ x.T)) @ j
        fields.append(a - dirs * np.sum(a * dirs, axis=1, keepdims=True))
    f = np.stack(fields)
    scale = ETA * (K / (4 * np.pi)) ** 2 * (2 * np.pi / 20)
    return scale * np.einsum("iqd,jqd,q->ij", f.conj(), f, np.repeat(w, 20)).real


def image(body):
    """Geometrically reflect a conductor, and return its electric image signs."""
    sign = -np.ones(body.n)
    if not isinstance(body, round.RoundTube):
        return replace(body, points=body.points * MIRROR), sign
    mirror = replace(
        body,
        origin=body.origin * MIRROR,
        tangent=body.tangent * MIRROR,
        e1=body.e1 * MIRROR,
        e2=-body.e2 * MIRROR,
        curvature=body.curvature * [1, -1],
    )
    if body.m:
        # The reflected right-handed frame reverses phi. Axial and charge
        # coefficients change sign except sine modes. The mean hoop stays.
        p = 2 * body.m + 1
        modes = sign[: -body.panels].reshape(-1, p)
        modes[:, 2::2] = 1
        modes[body.panels - 1 :, 0] = 1
    return mirror, sign


def airborne():
    tube = (
        round.Path([-0.07, 0.02, 0.16], [1, 0, 0], [0, 1, 0])
        .line(0.08, 2)
        .arc(0.02, [0, 0.8, 0.6], 1)
        .tube(0.003, m=1)
    )
    sheet = replace(tile(), points=tile().points * 0.06 + [0.04, -0.06, 0.19])
    return tube, sheet


def dense(mapping):
    return torch.cat(
        [
            torch.cat([mapping[0, 0], mapping[1, 0].T], 1),
            torch.cat([mapping[1, 0], mapping[1, 1]], 1),
        ]
    )


class Reflection(unittest.TestCase):
    def test_explicit_images_and_correlated_shifts(self):
        bodies = airborne()
        positions = torch.tensor([[0.01, 0.03, 0.02], [-0.005, 0.01, -0.03]], dtype=torch.float64)
        direction = torch.tensor([[0.2, -0.1, 0.5], [-0.6, 0.7, -0.4]], dtype=torch.float64)

        def function(x):
            return reflect.blocks(bodies, K, None, tuple(x), 10)

        z, dz = torch.func.jvp(function, (positions,), (direction,))
        for i, j in z:
            source, sign = image(bodies[j])
            offset = positions[i].numpy() - MIRROR * positions[j].numpy()
            step = direction[i].numpy() - MIRROR * direction[j].numpy()
            kernel = mixed if isinstance(source, round.RoundTube) else coupling
            value = kernel.mutual(bodies[i], source, K, offset, order=9)
            slope = kernel.mutual(bodies[i], source, K, offset, order=9, derivative=True)
            np.testing.assert_allclose(z[i, j].numpy(), value * sign, rtol=2e-6, atol=2e-9)
            np.testing.assert_allclose(
                dz[i, j].numpy(),
                (step @ slope.reshape(3, -1)).reshape(value.shape) * sign,
                rtol=3e-6,
                atol=3e-8,
            )

    def test_all_drive_work_and_reciprocity(self):
        bodies = panels()
        x = torch.zeros((2, 3), dtype=torch.float64)
        work = free_work(bodies)
        for eps in (None, SOIL, SEA):
            z = dense(reflect.blocks(bodies, K, eps, tuple(x), 10)).numpy()
            reverse = dense(reflect.blocks(bodies[::-1], K, eps, tuple(x), 10)).numpy()
            np.testing.assert_allclose(z, reverse[::-1, ::-1], rtol=1e-12, atol=1e-12)
            eig = np.linalg.eigvalsh(work + 0.5 * (z + z.conj().T))
            self.assertGreater(eig.min(), 1e-5)

    def test_reverse_and_forward_with_complex_seeds(self):
        bodies = airborne()
        x = torch.zeros((2, 3), dtype=torch.float64, requires_grad=True)
        direction = torch.tensor([[0.2, -0.1, 0.5], [-0.6, 0.7, -0.4]], dtype=torch.float64)

        def function(p):
            return reflect.blocks(bodies, K, SOIL, tuple(p), 10)

        value, tangent = torch.func.jvp(function, (x,), (direction,))
        # A nonsymmetric cotangent is particularly sensitive to the
        # opposite-ray reduction used on the diagonal.
        generator = torch.Generator().manual_seed(12037)
        seeds = {
            key: torch.randn(z.shape, dtype=z.dtype, generator=generator)
            for key, z in value.items()
        }
        output = function(x)
        (grad,) = torch.autograd.grad(tuple(output.values()), x, tuple(seeds.values()))
        predicted = sum((seeds[key].conj() * y).real.sum() for key, y in tangent.items())
        torch.testing.assert_close((grad * direction).sum(), predicted, rtol=2e-12, atol=1e-11)
        torch.testing.assert_close(
            grad[:, :2].sum(0), torch.zeros(2, dtype=x.dtype), rtol=0, atol=1e-12
        )
        with torch.no_grad():
            h = 2e-6
            a, b = function(x + h * direction), function(x - h * direction)
            for key, y in tangent.items():
                fd = (a[key] - b[key]) / (2 * h)
                self.assertLess((torch.linalg.norm(y - fd) / torch.linalg.norm(y)).item(), 1e-5)
            common = torch.tensor([0.3, -0.2, 0.0], dtype=x.dtype).expand_as(x)
            _, same = torch.func.jvp(function, (x,), (common,))
            for y in same.values():
                self.assertEqual(torch.count_nonzero(y).item(), 0)

    def test_torch_transforms_and_inactive_blocks(self):
        bodies = panels()

        def measure(x):
            pair = reflect.blocks(bodies, K, SEA, tuple(x), 6)[1, 0]
            return torch.view_as_real(pair[0, 0])

        p = torch.zeros((2, 3), dtype=torch.float64)
        with patch.object(
            reflect._ground_modes, "transform", wraps=reflect._ground_modes.transform
        ) as modes:
            forward = torch.func.jacfwd(measure)(p)
            count = modes.call_count
            modes.reset_mock()
            reverse = torch.func.jacrev(measure)(p)
            self.assertEqual(modes.call_count, count)
        torch.testing.assert_close(reverse, forward, rtol=2e-11, atol=1e-10)
        x = p.clone().requires_grad_()
        (grad,) = torch.autograd.grad(measure(x).sum(), x, create_graph=True)
        with self.assertRaisesRegex(NotImplementedError, "first derivatives only"):
            torch.autograd.grad(grad.sum(), x)
        with self.assertRaisesRegex(NotImplementedError, "first derivatives only"):
            torch.func.hessian(lambda s: measure(s)[1])(p)
        with self.assertRaisesRegex(NotImplementedError, "one surface"):
            torch.vmap(measure)(torch.stack([p, p]))

    def test_common_horizontal_origin_cancels_before_phases(self):
        def matrix(x):
            return dense(reflect.blocks(panels(), K, SOIL, tuple(x), 6))

        origin = torch.zeros((2, 3), dtype=torch.float64)
        away = origin + torch.tensor([2.0**31, -(2.0**32), 0.0], dtype=torch.float64)
        step = torch.tensor([[0.15, 0.3, 0.7], [-0.2, 0.0, 0.2]], dtype=torch.float64)
        here = torch.func.jvp(matrix, (origin,), (step,))
        there = torch.func.jvp(matrix, (away,), (step,))
        torch.testing.assert_close(here, there, rtol=0, atol=0)

    def test_air_and_clearance(self):
        x = torch.zeros(3, dtype=torch.float64, requires_grad=True)
        with patch.object(reflect._ground_modes, "transform", side_effect=AssertionError):

            def air(p):
                return reflect.blocks(panels()[:1], K, 1 + 0j, (p,), 10)[0, 0]

            value, slope = torch.func.jvp(air, (x,), (torch.ones_like(x),))
            self.assertEqual(value.item(), 0j)
            self.assertEqual(slope.item(), 0j)
            self.assertEqual(torch.count_nonzero(torch.autograd.grad(air(x).real.sum(), x)[0]), 0)
            with self.assertRaises(ValueError):
                air(x - 0.02)
            base = panels()[0]
            mapping = base.mapping.copy()
            mapping[0, 1] = np.iinfo(np.int32).max
            with self.assertRaisesRegex(ValueError, "edge label"):
                reflect.blocks((replace(base, mapping=mapping),), K, 1 + 0j, (x,), 10)

    def test_cropped_evanescent_columns_and_row_strips(self):
        rng = np.random.default_rng(31)
        opposite = np.array([3, 7, 5, 0, 6, 2, 4, 1])
        mu = np.full(8, -0.5j)
        d = np.array(
            [[1, 0], [0, 1], [0.6, 0.8], [-1, 0], [-0.8, 0.6], [-0.6, -0.8], [0.8, -0.6], [0, -1.0]]
        )
        batch = _spectrum.Batch(mu, np.full(8, np.sqrt(1.25)), d, np.full(8, 0.125), opposite, True)
        b = rng.normal(size=(8, 2, 90)) + 1j * rng.normal(size=(8, 2, 90))
        b[:, :, 12:68] = 0
        rows = reflect._runs(b, True)
        self.assertEqual(rows, (slice(0, 12), slice(68, 90)))
        weight = reflect._weights(batch, K, SOIL)
        expected = (weight[:, :, None] * b[opposite]).reshape(-1, 90).T @ b.reshape(-1, 90)
        output = torch.zeros((90, 90), dtype=torch.complex128)
        with patch.object(reflect, "_ROWS", 9):
            reflect._pair([(b, rows)], batch, weight, reflect._phase(batch, K), 0, 0, result=output)
            reflect._complete_self(output)
            seed = rng.normal(size=output.shape) + 1j * rng.normal(size=output.shape)
            adjoint = reflect._pair(
                [(b, rows)],
                batch,
                weight,
                reflect._phase(batch, K),
                0,
                0,
                seed=torch.from_numpy(seed),
            )
        # All rays have mu=-i/2. Translating both ends gives -k times the value.
        np.testing.assert_allclose(
            2 * adjoint[2].item(), np.vdot(seed, -K * expected).real, rtol=1e-11
        )
        np.testing.assert_allclose(output.numpy(), expected, rtol=2e-12, atol=2e-10)


def solid_pair():
    base = tetrahedron()
    a = replace(base, points=base.points * [0.05, 0.04, 0.03] + [0.16, 0.05, 0.14])
    b = replace(base, points=base.points * [0.03, 0.06, 0.05] + [-0.12, 0.09, 0.22])
    return a, b


def equivalent_images():
    bodies = (*airborne(), *solid_pair())
    x = torch.zeros((4, 3), dtype=torch.float64)
    v = torch.tensor(
        [[0.2, 0.1, 0.4], [-0.2, 0.23, -0.1], [0.7, 0.6, -0.4], [0.6, -0.9, 0.3]], dtype=x.dtype
    )

    def evaluate(p):
        return reflect.blocks(bodies, K, None, tuple(p), 10, solids=2)

    z, dz = torch.func.jvp(evaluate, (x,), (v,))
    for i, j in z:
        if i < 2:
            continue
        source, sign = image(bodies[j])
        # Mirroring the coordinates alone maps a polar vector through
        # R=diag(1,1,-1). A PEC image uses -R for J and +R for M.
        if j >= 2:
            sign = np.r_[sign, -sign]
        kwargs = dict(dielectric=True, order=9)
        kernel = mixed if isinstance(source, round.RoundTube) else coupling
        if j >= 2:
            kwargs["source_dielectric"] = True
        explicit = kernel.mutual(bodies[i], source, K, [0, 0, 0], **kwargs)
        derivative = kernel.mutual(bodies[i], source, K, [0, 0, 0], derivative=True, **kwargs)
        step = v[i].numpy() - v[j].numpy() * MIRROR
        yield i, j, "reaction", z[i, j].numpy(), explicit * sign
        yield i, j, "slope", dz[i, j].numpy(), np.einsum("d,dij->ij", step, derivative) * sign


class EquivalentCurrents(unittest.TestCase):
    def test_electric_and_magnetic_images(self):
        for i, j, name, test, ref in equivalent_images():
            with self.subTest(target=i, source=j, quantity=name):
                np.testing.assert_allclose(
                    test, ref, rtol=5e-6, atol=1e-8 if name == "reaction" else 1e-7
                )

    def test_dual_reciprocity_and_gradients(self):
        bodies = solid_pair()
        sign = torch.tensor([1.0] * 6 + [-1.0] * 6, dtype=torch.float64)
        x = torch.tensor(
            [[0.02, 0.01, -0.02], [0.01, -0.01, 0.015]], dtype=sign.dtype, requires_grad=True
        )
        v = torch.tensor([[0.2, -0.3, 0.8], [-0.8, 0.2, -0.3]], dtype=x.dtype)

        def blocks(p, reverse=False):
            return reflect.blocks(
                bodies[::-1] if reverse else bodies, K, SOIL, tuple(p), 10, solids=2
            )

        z, dz = torch.func.jvp(blocks, (x,), (v,))
        other = blocks(x.flip(0), True)
        for i, j in z:
            test = other[1 - j, 1 - i]
            torch.testing.assert_close(
                z[i, j], sign[:, None] * test.T * sign, rtol=2e-11, atol=1e-12
            )
        gen = torch.Generator().manual_seed(7631)
        seeds = tuple(torch.randn(q.shape, dtype=q.dtype, generator=gen) for q in z.values())
        (adjoint,) = torch.autograd.grad(tuple(blocks(x).values()), x, seeds)
        slope = sum(
            (seed.conj() * y).real.sum() for seed, y in zip(seeds, dz.values(), strict=True)
        )
        torch.testing.assert_close((adjoint * v).sum(), slope, rtol=1e-11, atol=2e-11)
        h = 1e-6
        a = blocks(x.detach() + h * v)
        b = blocks(x.detach() - h * v)
        for pair, d in dz.items():
            torch.testing.assert_close((a[pair] - b[pair]) / (2 * h), d, rtol=2e-5, atol=5e-8)

    def test_reject_open_or_round_solid(self):
        shift = (torch.zeros(3, dtype=torch.float64),)
        for body in airborne():
            with self.assertRaises(ValueError):
                reflect.blocks((body,), K, None, shift, 10, solids=1)
        for count in (-1, 2, True):
            with self.assertRaises(ValueError):
                reflect.blocks(panels()[:1], K, None, shift, 10, solids=count)
