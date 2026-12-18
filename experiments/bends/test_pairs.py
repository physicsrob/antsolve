"""Check swept-panel integration in Cartesian coordinates."""

from dataclasses import replace
from importlib.util import find_spec
from itertools import product
from math import pi
import unittest

import numpy as np

from experiments.bends import geometry

if find_spec("scipy"):
    from scipy.spatial.distance import cdist
    from scipy.spatial.transform import Rotation

    from experiments.bends import surface


def _panels(tube, which):
    """Restrict assembly to a few panel pairs. No solve uses these disconnected indices."""
    return replace(
        tube,
        **{
            name: field[which]
            for name, field in vars(tube).items()
            if isinstance(field, np.ndarray)
        },
    )


def _surface(tube, i, m, u, angle):
    """Physical points, vector shapes and divergence shapes."""
    tangent = tube.tangent[i]
    first, second = tube.e1[i], tube.e2[i]
    c = tube.curvature[i]
    radial = np.outer(np.cos(angle), first) + np.outer(np.sin(angle), second)
    hoop = np.cross(tangent, radial)
    curvature = np.linalg.norm(c)
    h = 1.0 - tube.a * (c[0] * np.cos(angle) + c[1] * np.sin(angle))
    offset = tube.a * radial
    s = tube.length[i] * u
    if curvature:
        normal = (c[0] * first + c[1] * second) / curvature
        axis = np.cross(tangent, normal)
        rotate = Rotation.from_rotvec(np.outer(s * curvature, axis)).apply
        xyz = tube.origin[i] + normal / curvature + rotate(offset - normal / curvature)
        hoop = rotate(hoop)
        axial = rotate(np.outer(h, tangent))
    else:
        xyz = tube.origin[i] + np.outer(s, tangent) + offset
        axial = np.outer(h, tangent)
    modes = np.outer(angle, np.arange(1, m + 1))
    basis = np.column_stack(
        [np.ones_like(u), np.stack((np.cos(modes), np.sin(modes)), axis=-1).reshape(len(u), -1)]
    )
    # Basis vectors include the area factor for the transported current.
    # The scalar block represents divergence with the area factor absorbed.
    t = axial[..., None] * basis[:, None, :]
    v = np.concatenate(
        (
            t * (1 - u[:, None, None]),
            t * u[:, None, None],
            hoop[..., None] * basis[:, None, :],
            (axial * (4 * u * (1 - u))[:, None])[..., None],
        ),
        axis=-1,
    )
    d = np.column_stack([basis, 1 - 2 * u])
    return xyz, v, d


def _uniform(tube, i, m, order, n):
    nodes, w = np.polynomial.legendre.leggauss(order)
    u = np.repeat(0.5 * (nodes + 1), n)
    angle = np.tile((2 * pi / n) * np.arange(n), order)
    return (*_surface(tube, i, m, u, angle), np.repeat(w * tube.length[i] / (2 * n), n))


def _direct(tube, i, j, m=2, order=14, n=24):
    x, v, d, wi = _uniform(tube, i, m, order, n)
    y, w, f, wj = _uniform(tube, j, m, order, n)
    r = cdist(x, y)
    g = np.exp(-1j * tube.k * r) / (4 * pi * r) * wi[:, None] * wj
    return sum(v[:, k].T @ (g @ w[:, k]) for k in range(3)), d.T @ (g @ f)


def _gram(pairs, m=2):
    for dims in (3, 1):
        a = surface._gram(pairs, dims, 2 * m + 1, True)
        size = dims * (2 * m + 1) + 1
        yield a.reshape(pairs.tube.n, size, pairs.tube.n, size)


def _coincident(tube, i, j, m=2, order=12, nphi=20):
    # Split near (x,y,delta)=(0,0,0) into three pyramids by largest variable.
    # Self pairs have only two singular coordinates. Integrate the third
    # (shared position along the panel) with three points exactly.
    p, wp = np.polynomial.legendre.leggauss(order)
    p = (p + 1) / 2
    wp *= 0.5
    same = i == j
    q, wq = np.polynomial.legendre.leggauss(3 if same else order)
    q = (q + 1) / 2
    wq *= 0.5
    phi = 2 * pi * np.arange(nphi) / nphi
    a, b, c, g = [v.ravel() for v in np.meshgrid(p, p, q, phi, indexing="ij")]
    weight = np.einsum("i,j,k,l->ijkl", wp, wp, wq, np.ones(nphi)).ravel()
    weight *= tube.length[i] * tube.length[j] / (2 * nphi)
    vector = scalar = 0
    # Axis and angular differences are scaled together for regularity.
    for face, sign in product(range(4 if same else 3), (-1, 1)):
        if same:
            u, t = (a, a * b) if face % 2 else (a * b, a)
            y = (1 - u) * c
            x = y + u
            if face >= 2:
                x, y = y, x
            jacobian = a * (1 - u)
        else:
            z = [a * b, a * c]
            z.insert(face, a)
            x, y, t = z
            x = 1 - x
            jacobian = a * a
        r, v, d = _surface(tube, i, m, x, g)
        s, w, f = _surface(tube, j, m, y, g + sign * pi * t)
        dist = np.linalg.norm(r - s, axis=1)
        factor = jacobian * weight * np.exp(-1j * tube.k * dist) / (4 * pi * dist)
        scalar += d.T @ (factor[:, None] * f)
        vector += sum(v[:, k].T @ (factor[:, None] * w[:, k]) for k in range(3))
    return vector, scalar


@unittest.skipUnless(find_spec("scipy"), "live panel checks require SciPy")
class CartesianChecks(unittest.TestCase):
    def check_pairs(self, tube, checks, tolerances):
        # Each block contains every Fourier pair, including cross terms
        # with hoop current and the mean quadratic axial correction.
        for order, tolerance in tolerances:
            gram = list(_gram(surface.integrate(tube, 2, order=order)))
            for (i, j), expected in checks.items():
                for label, block, ref in zip(("vector", "scalar"), gram, expected, strict=True):
                    with self.subTest(order=order, i=i, j=j, block=label):
                        scale = np.max(abs(ref))
                        error = np.max(abs(block[i, :, j, :] - ref))
                        self.assertLess(error / scale, tolerance)

    def test_smooth_pairs(self):
        # For the 2 mm turn, include the first and third curved panels and
        # each kind of straight panel. The doublet supplies a second bend
        # plane, opposite uprights, and two elbows with different frames.
        # Rows are the two zero-based indices and the direct axial and angular orders.
        cases = (
            (
                geometry.bend(radius=0.002),
                [
                    (16, 18, 14, 72),
                    (15, 17, 26, 52),
                    (14, 17, 18, 24),
                    (15, 19, 16, 24),
                    (12, 10, 12, 16),
                ],
            ),
            (
                geometry.doublet(),
                [(44, 46, 12, 20), (18, 45, 12, 16), (19, 79, 12, 16), (23, 74, 24, 16)],
            ),
            (geometry.straight(12, 3, pair=True), [(5, 32, 22, 16)]),
        )
        for tube, pairs in cases:
            ids = sorted({i for pair in pairs for i in pair[:2]})
            checks = {
                (ids.index(i), ids.index(j)): _direct(tube, i, j, order=q, n=n)
                for i, j, q, n in pairs
            }
            self.check_pairs(_panels(tube, ids), checks, [(8, 3e-8), (12, 1e-10)])

    def test_singular_pairs(self):
        # First curved panel of the tightest elbow, then the junction of a
        # straight upright and the first rounded panel at the bottom.
        turn = _panels(geometry.bend(radius=0.002), [16])
        join = _panels(geometry.doublet(), [43, 44])
        for tube, i, j, q, n in ((turn, 0, 0, 18, 28), (join, 0, 1, 12, 20)):
            checks = {(i, j): _coincident(tube, i, j, order=q, nphi=n)}
            self.check_pairs(tube, checks, [(8, 2e-8), (12, 2e-9)])

    def test_continuity_and_radiation_for_unsolved_current(self):
        """Test the current mapping and radiation operator without using the drive or solver."""
        tube = geometry.bend(radius=0.002)
        m = 2
        pairs = surface.integrate(tube, m)
        size = 2 * m + 1
        v, d = surface._maps(tube, m, True)
        rng = np.random.default_rng(918)
        trial = rng.normal(size=v.shape[1]) + 1j * rng.normal(size=v.shape[1])
        current = (v @ trial).reshape(tube.n, -1)
        div = (d @ trial).reshape(tube.n, -1)
        # Derive divergence directly from the current shape coefficients.
        fc = current[:, 2 * size : 3 * size] / tube.a
        dc = (current[:, size : 2 * size] - current[:, :size]) / tube.length[:, None]
        dc[:, 1::2] += np.arange(1, m + 1) * fc[:, 2::2]
        dc[:, 2::2] -= np.arange(1, m + 1) * fc[:, 1::2]
        dc = np.column_stack((dc, 4 * current[:, -1] / tube.length))
        np.testing.assert_allclose(dc, tube.k * div, atol=2e-10, rtol=0)
        # With the common factor eta/2 removed, the radiating part of j*k*G
        # is -k*Im(G). Include both the vector and divergence terms.
        A = surface._gram(pairs, 3, size, True).imag
        B = surface._gram(pairs, 1, size, True).imag
        accepted = -tube.k * (np.vdot(current, A @ current.ravel()) - np.vdot(div, B @ div.ravel()))
        mu, w = np.polynomial.legendre.leggauss(12)
        phi = np.arange(24) * pi / 12
        sine = np.sqrt(1 - mu**2)
        nxyz = np.column_stack(
            (
                np.outer(sine, np.cos(phi)).ravel(),
                np.outer(sine, np.sin(phi)).ravel(),
                np.repeat(mu, len(phi)),
            )
        )
        integral = np.zeros_like(nxyz, dtype=complex)
        divergence = np.zeros(len(nxyz), complex)
        for i in range(tube.n):
            xyz, vp, dp, weights = _uniform(tube, i, m, 8, 12)
            phase = np.exp(1j * tube.k * (nxyz @ xyz.T)) * weights
            integral += phase @ (vp @ current[i])
            divergence += phase @ (dp @ div[i])
        dot = (nxyz * integral).sum(1)
        transverse = integral - nxyz * dot[:, None]
        power = (
            tube.k**2 / (8 * pi * len(phi)) * np.repeat(w, len(phi)) @ (abs(transverse) ** 2).sum(1)
        )
        # Integration by parts on the whole open sheet gives this identity when
        # end currents vanish, joint fluxes match and azimuth is periodic.
        np.testing.assert_allclose(divergence, -1j * dot, atol=1e-12, rtol=0)
        self.assertLess(abs(accepted / power - 1), 1e-11)
