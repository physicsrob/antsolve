"""Feed-free Galerkin test on a shorted coax, with the exact cylindrical surfaces.

The meridian runs up the inner conductor, out, down and in. Each nodal
coefficient is total current in A through a ring, continuous around the corner.
"""

from dataclasses import dataclass
from math import pi

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import ellipe, ellipkm1, j0, j1


ETA = 376.730313668


def gauss(n):
    x, w = leggauss(n)
    return (1 + x) / 2, w / 2


def _pair_rule(n, relation):
    """Coordinates on two unit panels, resolving the ring's logarithmic singularity."""
    x, w = gauss(n)
    u, v = np.meshgrid(x, x)
    u, v, w = u.ravel(), v.ravel(), np.outer(w, w).ravel()
    if relation == "apart":
        return u, v, w
    if relation == "equal":
        # Distance along a panel is u**3*v**4 in either triangle.
        s, t = u**3, u**3 * (1 - v**4)
        w = w * 12 * u**5 * v**3
    else:
        # Coordinates measured from the common vertex of adjacent panels.
        s, t = u**3, u**3 * v
        w = w * 3 * u**5
    s, t, w = np.r_[s, t], np.r_[t, s], np.r_[w, w]
    if relation == "next":
        s = 1 - s
    elif relation == "wrap":
        t = 1 - t
    return s, t, w


def _rings(a, b, k, angle, near2=None):
    """Fourier orders 0 and 1 of exp(-jkR)/(4πR), averaged over relative angle."""
    rho, other = a[..., 0], b[..., 0]
    if near2 is None:
        near2 = ((a - b) ** 2).sum(-1)
    span = 4 * rho * other
    far2 = near2 + span
    m = span / far2
    K = ellipkm1(near2 / far2)
    factor = 2 / (pi * np.sqrt(far2))
    static0 = factor * K
    static1 = factor * ((2 / m - 1) * K - 2 * ellipe(m) / m)
    # Symmetry halves the interval. Squaring the angle parameter clusters
    # samples near the coincident azimuth, where the bounded remainder turns.
    x, w = angle
    phi = pi * x * x
    r = np.sqrt(near2[..., None] + span[..., None] * np.sin(phi / 2) ** 2)
    remainder = (-2 * np.sin(k * r / 2) ** 2 - 1j * np.sin(k * r)) / r
    reg0 = remainder @ (2 * x * w)
    reg1 = remainder @ (2 * x * w * np.cos(phi))
    return (static0 + reg0) / (4 * pi), (static1 + reg1) / (4 * pi)


@dataclass(frozen=True)
class Cavity:
    axial: int = 16
    support: float = 0.003
    radial: int = 5
    a: float = 0.0008
    outer: float = 0.015
    length: float = 0.060

    @property
    def k(self):
        return pi / self.length

    @property
    def panels(self):
        z = np.linspace(0, self.length, self.axial + 1)
        rho = np.r_[self.a, np.linspace(self.support, self.outer, self.radial)]
        assert self.a < self.support < self.outer and self.radial > 1
        points = np.stack(
            (
                np.r_[z[:-1] * 0 + self.a, rho[:-1], z[1:] * 0 + self.outer, rho[:0:-1]],
                np.r_[z[:-1], rho[:-1] * 0 + self.length, z[:0:-1], rho[:0:-1] * 0],
            ),
            1,
        )
        diff = np.roll(points, -1, 0) - points
        length = np.linalg.norm(diff, axis=1)
        return points, length, diff / length[:, None]

    @property
    def projected(self):
        return np.cos(self.k * self.panels[0][:, 1])

    @property
    def weights(self):
        length = self.panels[1]
        return (length + np.roll(length, 1)) / 2

    def impedance(self, order=8, angle=20):
        """Galerkin matrix in ohms. A nodal test integrates the negative tangential E."""
        points, length, tan = self.panels
        count = len(points)
        matrix = np.zeros((count, count), complex)
        x = gauss(angle)
        i, j = np.triu_indices(count)
        # Build local 2-by-2 blocks, then scatter to shared ring nodes.
        for relation, mask in (
            ("equal", i == j),
            ("next", i + 1 == j),
            ("wrap", j - i == count - 1),
            ("apart", (i + 1 < j) & (j - i < count - 1)),
        ):
            ix, jx = i[mask], j[mask]
            s, t, w = _pair_rule(order, relation)
            basis = np.stack((1 - s, s), 1)[:, :, None] * np.stack((1 - t, t), 1)[:, None, :]
            basis = (w[:, None, None] * basis).reshape(len(w), 4)
            div = np.array([1, -1, -1, 1])
            for start in range(0, len(ix), 96):
                u, v = ix[start : start + 96], jx[start : start + 96]
                left = points[u, None] + (length[u, None] * s)[..., None] * tan[u, None]
                right = points[v, None] + (length[v, None] * t)[..., None] * tan[v, None]
                near2 = (length[u, None] * (s - t)) ** 2 if relation == "equal" else None
                g0, g1 = _rings(left, right, self.k, x, near2)
                radial, axial = (tan[u] * tan[v]).T
                vector = radial[:, None] * g1 + axial[:, None] * g0
                term = (self.k**2 * length[u] * length[v])[:, None] * (vector @ basis)
                term -= (g0 @ w)[:, None] * div
                row = ((u[:, None] + [0, 0, 1, 1]) % count).ravel()
                col = ((v[:, None] + [0, 1, 0, 1]) % count).ravel()
                np.add.at(matrix, (row, col), term.ravel())
                if relation != "equal":
                    np.add.at(matrix, (col, row), term.ravel())
        return 1j * ETA / self.k * matrix

    def samples(self, current, order=8):
        x, w = gauss(order)
        points, length, tan = self.panels
        location = points[:, None] + (length[:, None] * x)[..., None] * tan[:, None]
        q = current[:, None] * (1 - x) + np.roll(current, -1)[:, None] * x
        moments = (q * w * length[:, None])[..., None] * tan[:, None]
        return location.reshape(-1, 2).T, moments.reshape(-1, 2).T

    def radiation(self, current, order=20, collapse=False):
        """Twice the total outgoing power by continuous azimuthal integration."""
        (rho, z), (jr, jz) = self.samples(current)
        if collapse:
            rho[(rho == self.a) & (jz != 0)] = 0
        mu, w = leggauss(order)
        st = np.sqrt(1 - mu**2)
        x = self.k * st[:, None] * rho
        transverse = 1j * mu[:, None] * j1(x) * jr - st[:, None] * j0(x) * jz
        wave = (np.exp(1j * self.k * mu[:, None] * z) * transverse).sum(1)
        field = -1j * ETA * self.k / (4 * pi) * wave
        return 2 * pi / ETA * (w @ abs(field) ** 2)

    def fields(self, current, site, collapse=False):
        """Direct 3D electric dyadic and curl integrals away from source surfaces."""
        (rho, z), (jr, jz) = self.samples(current, order=12)
        if collapse:
            rho[(rho == self.a) & (jz != 0)] = 0
        x, w = gauss(48)
        cos, sin = np.cos(pi * x), np.sin(pi * x)
        # Meridional observers at y=0. Odd components integrate to zero.
        d = np.stack(
            (site[0] - rho[:, None] * cos, -rho[:, None] * sin, (site[1] - z[:, None]) + 0 * x), -1
        )
        j = np.stack((jr[:, None] * cos, jr[:, None] * sin, jz[:, None] + 0 * x), -1)
        r = np.linalg.norm(d, axis=-1)
        u = d / r[..., None]
        kr = self.k * r
        g = np.exp(-1j * kr) * w / (4 * pi * r)
        a = (kr**2 - 1 - 1j * kr)[..., None] * j
        b = (3 - kr**2 + 3j * kr)[..., None] * u * (u * j).sum(-1, keepdims=True)
        e = -1j * ETA / self.k * ((g / r**2)[..., None] * (a + b)).sum((0, 1))
        h = (-g * (1 + 1j * kr) / r * np.cross(u, j)[..., 1]).sum()
        return np.array([e[0], e[2], ETA * h])


def measure(c, order=12, angle=20):
    # One ampere on the inner conductor at the lower rim. Normalize the
    # weak trace and exterior probes by a representative interior field.
    z = c.impedance(order, angle)
    q = c.projected
    e_ref = ETA / (2 * pi * 0.0075)
    scale = 1 / (c.weights * e_ref)
    _, singular, vh = np.linalg.svd(z)
    mode = vh[-1].conj()
    mode /= mode[0]
    # Optical check with non-resonant, complex currents. Around the null
    # mode subtractive cancellation corrupts an impedance-only power sum.
    rng = np.random.default_rng(5)
    random = rng.normal(size=len(q)) + 1j * rng.normal(size=len(q))
    optical = abs(np.vdot(random, z @ random).real / c.radiation(random) - 1)
    inside = []
    for site in ((0.0045, 0.011), (0.0075, 0.020), (0.0115, 0.050)):
        rho, height = site
        reference = (
            ETA / (2 * pi * rho) * np.array([-1j * np.sin(c.k * height), 0, np.cos(c.k * height)])
        )
        inside.append(np.linalg.norm(c.fields(q, site) - reference) / np.linalg.norm(reference))
    outside = [np.linalg.norm(c.fields(q, p)) / e_ref for p in ((0.025, 0.023), (0.0075, 0.069))]
    cut = q.copy()
    cut[0] = 0
    return dict(
        axial=c.axial,
        radial=c.radial,
        support_mm=1000 * c.support,
        order=order,
        angle=angle,
        trace_max=max(abs(z @ q) * scale),
        interior=max(inside),
        exterior=max(outside),
        radiation_nW=0.5e9 * c.radiation(q),
        line_only_nW=0.5e9 * c.radiation(q, collapse=True),
        sv_last_ohm=singular[-1],
        sv_next_ohm=singular[-2],
        mode_error=max(abs(mode - q)),
        cut_trace_max=max(abs(z @ cut) * scale),
        cut_sv_last_ohm=np.linalg.svd(z[1:, 1:], compute_uv=False)[-1],
        cut_nW=0.5e9 * c.radiation(cut),
        optical_error=optical,
        transpose_error=np.max(abs(z - z.T)) / np.max(abs(z)),
    )
