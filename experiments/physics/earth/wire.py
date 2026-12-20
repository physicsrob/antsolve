"""Two independent 3×3 reflected axial-current blocks for finite straight intervals.

Distances are in fixed units of the baseline wavelength. Move the second
interval vertically, yaw it, change log frequency at fixed conductivity,
and slide it along x through a coincident horizontal projection.
"""

from dataclasses import dataclass

import numpy as np
from scipy.special import roots_legendre

from .kernel import image, residual


ETA = 376.73
K = 2 * np.pi


@dataclass(frozen=True)
class Pair:
    test: tuple
    source: tuple
    lengths: tuple
    yaw: float
    tilt: float
    eps: complex

    def geometry(self, height=0.0, yaw=0.0, logf=0.0, slide=0.0):
        ang = self.yaw + yaw
        ct = np.cos(self.tilt)
        u = np.array([1.0, 0.0, 0.0])
        v = np.array([ct * np.cos(ang), ct * np.sin(ang), np.sin(self.tilt)])
        eps = self.eps.real + 1j * self.eps.imag * np.exp(-logf)
        return (
            np.array(self.test),
            self.source + np.array([slide, 0, height]),
            u,
            v,
            K * np.exp(logf),
            eps,
        )


PAIRS = {
    "skew": Pair((-0.02, 0, 0.05), (0.04, 0.01, 0.05), (0.04, 0.04), 0.5, 0.25, 13 - 0.2998j),
    "cross": Pair((0, 0, 0.003), (0, 0, 0.006), (0.016, 0.022), 0.6, 0.09, 13 - 0.2998j),
    "conductive": Pair(
        (-0.01, 0, 0.008), (0.014, 0.012, 0.004), (0.018, 0.026), -0.44, 0.12, 80 - 5064j
    ),
}


def project(a, b, displacement, dr, u, v, dv):
    """Radial projection and horizontal motion, including vertical separation."""
    rho = b / K
    denom = np.where(rho == 0, 1, rho)[..., None]
    n = displacement / denom
    scalar = np.sum(n * dr, -1)
    dn = (dr - scalar[..., None] * n) / denom
    s, t = n @ u[:2], n @ v[:2]
    ds, dt = dn @ u[:2], dn @ v[:2] + n @ dv[:2]
    r, rz = s * t, s * v[2] - t * u[2]
    rd, rzd = s * dt + t * ds, ds * v[2] - dt * u[2]
    dots = np.stack([r, u[:2] @ v[:2] - r, np.full_like(a, u[2] * v[2]), rz], -1)
    deriv = np.stack([rd, u @ dv - rd, np.zeros_like(a), rzd], -1)
    radial = K * scalar[..., None] * dots
    # At b=0, rr=φφ and rz is linear in b. Continue without choosing a ray.
    radial[..., 3] += np.where(rho == 0, K * (dr @ (u[:2] * v[2] - v[:2] * u[2])), 0)
    return dots, deriv, radial


def spatial(pair, order=15, *, spec_order=18, cutoff=34):
    """Gauss in the two physical lengths. Differentiate the local basis too."""
    p, q, u, v, k, eps = pair.geometry()
    x, w = roots_legendre(order)

    def interval(length):
        t = (length / 2) * x
        h = k * t
        j = np.stack([np.ones_like(x), np.sin(h), -2 * np.sin(h / 2) ** 2], 1)
        dj = np.stack([np.zeros_like(x), h * np.cos(h), -h * np.sin(h)], 1)
        return t, (length / 2) * j * w[:, None], (length / 2) * dj * w[:, None]

    tx, wt, dwt = interval(pair.lengths[0])
    sy, ws, dws = interval(pair.lengths[1])
    test, src = p + tx[:, None] * u, q + sy[:, None] * v
    dr = test[:, None, :2] - src[None, :, :2]
    a = k * (test[:, None, 2] + src[None, :, 2])
    b = k * np.linalg.norm(dr, axis=2)
    if min(test[:, 2].min(), src[:, 2].min()) <= 0:
        raise ValueError("axis must stay strictly above ground")
    dv = np.array([-v[1], v[0], 0])
    dots, deriv, radial = project(a, b, dr, -sy[:, None] * dv[:2], u, v, dv)
    _, dx, rx = project(a, b, dr, np.array([-1, 0]), u, v, np.zeros(3))
    options = dict(order=spec_order, cutoff=cutoff / a.min(), scale=min(1, 6 / np.sqrt(abs(eps))))
    pic = image(a, b)
    z = residual(a, b, eps, **options) + (eps - 1) / (eps + 1) * pic
    ze = residual(a, b, eps, **options, material=True)[..., 0, :] + (
        2 / (eps + 1) ** 2 * pic[..., 0, :]
    )
    base, da, db = np.moveaxis(np.einsum("...ij,...j->...i", z, dots), -1, 0)
    yaw = np.sum(z[..., 0, :] * deriv + z[..., 2, :] * radial, axis=-1)
    slide = np.sum(z[..., 0, :] * dx + z[..., 2, :] * rx, axis=-1)
    df = 2 * base + a * da + b * db - 1j * eps.imag * np.sum(ze * dots, axis=-1)
    return (ETA * k**2 / (4 * np.pi)) * np.stack(
        [
            wt.T @ base @ ws,
            wt.T @ (k * da) @ ws,
            wt.T @ yaw @ ws,
            wt.T @ df @ ws + dwt.T @ base @ ws + wt.T @ base @ dws,
            wt.T @ slide @ ws,
        ]
    )


def rays(order, eps, xmax, step=None):
    """Positive-clearance reference with direct Fresnel factors and no image split."""
    t, w = roots_legendre(order)

    def panels(edges):
        e = np.unique(edges)
        r = np.diff(e)[:, None] / 2
        return (e[:-1, None] + (t + 1) * r).ravel(), (r * w).ravel()

    small = [0, 0.02, 0.08, 0.25, 0.5, 1]
    y, wy = panels(small)
    branch = np.sqrt(eps.real - 1)
    edges = small + list(2.0 ** np.arange(1, np.log2(xmax))) + [xmax]
    if step:
        edges.extend(np.arange(step, xmax, step))
    if eps.imag == 0:
        raise ValueError("ray reference assumes a lossy soil")
    if abs(eps.imag) < 0.2 * branch**2:
        d = abs(eps.imag) / (2 * branch)
        edges.append(branch)
        while d < branch:
            edges.extend([branch - d, branch + d])
            d *= 4
    x, wx = panels(edges)
    mu = np.r_[y, -1j * x]
    soil = np.sqrt(eps - 1 + mu**2)
    rs = (mu - soil) / (mu + soil)
    rp = (mu * eps - soil) / (mu * eps + soil)
    return mu, np.sqrt(1 - mu**2).real, np.r_[wy, 1j * wx], rs, rp


def spectral(pair, *, order=20, tail=48, height=0, yaw=0, logf=0, slide=0):
    """Direct plane-wave product, analytic in both axial lengths, full azimuth."""
    p, q, u, v, k, eps = pair.geometry(height, yaw, logf, slide)
    lt, ls = pair.lengths
    low = p[2] + q[2] - abs(v[2]) * ls / 2
    span = np.linalg.norm(p[:2] - q[:2]) + (lt + ls) / 2
    mu, radial, weight, rs, rp = rays(order, eps, tail / (k * low))
    count = 2 * np.ceil(order + 0.7 * k * span * radial).astype(int)
    idx = np.repeat(np.arange(len(mu)), count)
    phi = 2 * np.pi * (np.arange(len(idx)) - (np.cumsum(count) - count)[idx]) / count[idx]
    c, s, m, r = np.cos(phi), np.sin(phi), mu[idx], radial[idx]

    def transform(direction, length, sign):
        along = c * direction[0] + s * direction[1]
        te = c * direction[1] - s * direction[0]
        tm = sign * m * along - r * direction[2]
        h = k * length / 2
        x = h * (sign * r * along + m * direction[2])
        z = np.sinc(x / np.pi)
        plus, minus = np.sinc((x + h) / np.pi), np.sinc((x - h) / np.pi)
        basis = np.column_stack([z, 0.5j * (plus - minus), (plus + minus) / 2 - z])
        return te, tm, length * basis

    ste, stm, st = transform(u, lt, 1)
    tte, ttm, ts = transform(v, ls, -1)
    phase = k * (r * (c * (p[0] - q[0]) + s * (p[1] - q[1])) + m * (p[2] + q[2]))
    factor = (weight / count)[idx] * np.exp(-1j * phase)
    factor *= rs[idx] * ste * tte + rp[idx] * stm * ttm
    return (ETA * k**2 / (4 * np.pi)) * st.T @ (factor[:, None] * ts)


def differences(pair, *, order=20, tail=48, step=1.0):
    """Centered differences and both one-sided second-order derivatives."""

    def block(**options):
        return spectral(pair, order=order, tail=tail, **options)

    z = block()
    result = [[z], [z], [z]]
    for key, h in zip(("height", "yaw", "logf", "slide"), (8e-8, 1e-5, 2e-5, 8e-8)):
        g = step * h
        plus, minus = block(**{key: g}), block(**{key: -g})
        result[0].append((plus - minus) / (2 * g))
        result[1].append((4 * plus - 3 * z - block(**{key: 2 * g})) / (2 * g))
        result[2].append((3 * z - 4 * minus + block(**{key: -2 * g})) / (2 * g))
    return np.stack(result)
