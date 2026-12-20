"""Separated wires across a planar interface. SI, exp(+jωt), peak phasors."""

from dataclasses import dataclass
from math import pi

import numpy as np
from scipy.special import j0, j1, jv, roots_legendre

ETA = 376.73
K = 2 * pi * 7 / 299.8
SOIL = 13 - 1j * 0.005 * ETA / K
Z = np.array([0.0, 0.0, 1.0])


@dataclass
class Wire:
    """Endpoints in vacuum wavelengths, represented internally in metres."""

    a: tuple
    b: tuple

    def __post_init__(self):
        a, b = np.array([self.a, self.b]) * (2 * pi / K)
        self.center = (a + b) / 2
        self.length = np.linalg.norm(b - a)
        self.axis = (b - a) / self.length
        self.side = int(np.sign(a[2]))
        if self.side * b[2] <= 0:
            raise ValueError("Separated wires must stay strictly on one side")

    def samples(self, order):
        x, w = roots_legendre(order)
        s = self.length * x / 2
        phase = K * s
        basis = np.stack((np.ones_like(x), np.sin(phase), -2 * np.sin(phase / 2) ** 2), 1)
        return self.center + s[:, None] * self.axis, basis * (w[:, None] * self.length / 2)

    def transform(self, direction):
        phase = K * (direction @ self.axis) * self.length / 2
        a = np.sinc(phase / pi)
        plus = np.sinc((phase + K * self.length / 2) / pi)
        minus = np.sinc((phase - K * self.length / 2) / pi)
        moment = np.stack((a, 0.5j * (plus - minus), (plus + minus) / 2 - a), -1)
        return self.length * moment * np.exp(-1j * K * (direction @ self.center))[..., None]


AIR_WIRE = Wire((-0.09, 0.02, 0.12), (0.03, -0.06, 0.23))
SOIL_WIRE = Wire((0.09, -0.01, -0.09), (0.13, 0.11, -0.16))


def panel(order, edges):
    x, w = roots_legendre(order)
    half = np.diff(edges)[:, None] / 2
    return (np.asarray(edges[:-1])[:, None] + half * (1 + x)).ravel(), (half * w).ravel()


def contour(test, src, eps, order, angles, *, depth_derivative=False):
    """Unsymmetrized analytical wire transforms on the deformed Weyl path."""
    if src.side == test.side:
        raise ValueError("A transmission block needs one wire on each side")
    t, wt = panel(order, [0, 0.5, 1, 2, 4, 8, 16, 32, 48])
    air = 1 - 1j * t[:, None]
    soil = np.sqrt(eps - 1 + air**2)
    u = np.sqrt(1 - air**2)
    phi = 2 * pi * np.arange(angles) / angles
    h = np.column_stack((np.cos(phi), np.sin(phi), np.zeros_like(phi)))
    b = np.cross(Z, h)
    horizontal = u[..., None] * h

    def waves(wire, sign):
        # sign reverses horizontal phase at the source. Both vertical phases decay.
        w = air if wire.side == 1 else soil
        phase = sign * horizontal + (wire.side * w)[..., None] * Z
        p = sign * wire.side * w * (h @ wire.axis) - u * wire.axis[2]
        moments = wire.transform(phase)
        return moments * (b @ wire.axis)[:, None], moments * p[..., None]

    a, c = waves(test, 1)
    bsrc, d = waves(src, -1)
    weight = 1j * air * wt[:, None] * ETA * K**2 / (4 * pi * angles)
    if depth_derivative:
        weight *= -1j * K * soil
    te = 2 * weight / (air + soil)
    tm = 2 * weight / (eps * air + soil)
    return a.reshape(-1, 3).T @ (bsrc * te[..., None]).reshape(-1, 3) + c.reshape(-1, 3).T @ (
        d * tm[..., None]
    ).reshape(-1, 3)


def uniform(delta, axis, eps):
    """Return −E and −η₀ H of an electric current element of 1 A m."""
    r = np.linalg.norm(delta, axis=-1)
    ray = delta / r[..., None]
    n = np.sqrt(eps)
    inv = 1 / (K * n * r)
    scalar = ETA * np.exp(-1j * K * n * r) / (4 * pi * r)
    a = 1 - 1j * inv - inv**2
    b = -1 + 3j * inv + 3 * inv**2
    electric = (1j * K * scalar)[..., None] * (
        a[..., None] * axis + (b * (ray @ axis))[..., None] * ray
    )
    magnetic = (scalar * (1j * K * n + 1 / r))[..., None] * np.cross(ray, axis)
    return electric, magnetic


def real_path(eps, order, propagating_only):
    """Real u, returning u, u du, and both vertical roots on the outgoing branch."""
    mu, wt = panel(order, [0, 0.1, 0.5, 1])
    u = np.sqrt(1 - mu**2)
    v = np.sqrt(eps - u**2 + 0j)
    if propagating_only:
        return u, wt * mu, mu, v
    # Split at the projected soil branch point even in the lossy case.
    a = np.sqrt(eps.real - 1)
    x, wx = panel(order, [0, 1, 2, 4, 8, 16, 32, 64])
    if a > 0:
        phi, wp = panel(order, [0, 0.025, 0.1, 0.3, pi / 4, pi / 2])
        y = np.r_[a * np.sin(phi), np.sqrt(a * a + x**2)]
        wy = np.r_[wp * a**2 * np.sin(phi) * np.cos(phi), wx * x]
        soil_root = np.r_[a**2 * np.cos(phi) ** 2, -(x**2)]
    else:
        y, wy, soil_root = x, x * wx, -(x**2)
    soil = np.sqrt(soil_root + 1j * eps.imag)
    soil = np.where(soil.imag > 0, -soil, soil)
    return np.r_[u, np.hypot(1, y)], np.r_[wt * mu, wy], np.r_[mu, -1j * y], np.r_[v, soil]


def scattered(test, test_side, src, src_side, axis, eps, order, *, propagating_only=False):
    """Real-axis scattered fields. Solve for tangential E amplitudes independently.

    test and src are matching arrays of three-vectors. Same side means reflection
    alone. Opposite sides means the entire transmission. Returns −E, −η₀ H.
    """
    u, wt, air, soil = real_path(eps, order, propagating_only)
    ws, es, wo, eo = (air, 1, soil, eps) if src_side == 1 else (soil, eps, air, 1)
    reflect = src_side == test_side
    w = ws if reflect else wo
    delta = test - src
    shape = delta.shape
    rho = np.linalg.norm(delta[..., :2], axis=-1).ravel()
    theta = np.arctan2(delta[..., 1], delta[..., 0]).ravel()
    vertical = (
        ws[:, None] * src_side * src[..., 2].ravel() + w[:, None] * test_side * test[..., 2].ravel()
    )
    weight = (ETA * K**2 / (4 * pi) * wt / ws)[:, None] * np.exp(-1j * K * vertical)
    q = K * u[:, None] * rho
    m0, m1, m2 = j0(q), -2j * j1(q), -2 * jv(2, q)
    electric = np.zeros((rho.size, 3), dtype=complex)
    magnetic = np.zeros_like(electric)

    def coefficient(ys, yo):
        return (ys - yo if reflect else 2 * ys) / (ys + yo)

    te = coefficient(ws, wo)
    tm = coefficient(es / ws, eo / wo)
    # The Cartesian amplitudes contain azimuthal harmonics only through order 2.
    for phi in 2 * pi * np.arange(5) / 5:
        h = np.array([np.cos(phi), np.sin(phi), 0.0])
        b = np.cross(Z, h)
        norm = u * (h @ axis) - src_side * ws * axis[2]
        eh = tm * (h @ axis - u * norm / es)
        eb = te * (b @ axis)
        e = eh[:, None] * h + eb[:, None] * b - (u * eh / (test_side * w))[:, None] * Z
        d = u[:, None] * h + (test_side * w)[:, None] * Z
        harmonic = (m0 + m1 * np.cos(phi - theta) + m2 * np.cos(2 * (phi - theta))) / 5
        factors = (weight * harmonic).T
        electric += factors @ e
        magnetic += factors @ np.cross(d, e)
    return electric.reshape(shape), magnetic.reshape(shape)


def spatial(test, src, eps, order, nodes, *, homogeneous=False, propagating_only=False):
    """Independent spatial integration of every local moment."""
    x, a = test.samples(nodes)
    y, b = src.samples(nodes)
    rx, tx = np.broadcast_arrays(x[:, None, :], y[None, :, :])
    if homogeneous:
        e, _ = uniform(rx - tx, src.axis, eps)
    else:
        e, _ = scattered(
            rx, test.side, tx, src.side, src.axis, eps, order, propagating_only=propagating_only
        )
    return a.T @ (e @ test.axis) @ b


def boundary(src, eps, order):
    """Relative jumps in tangential E, tangential H, normal εE, and normal H."""
    points = np.array([[0.02, 0.04, 0], [-0.08, 0.06, 0], [0.13, -0.11, 0]]) * (2 * pi / K)
    y, basis = src.samples(12)
    rx, tx = np.broadcast_arrays(points[:, None, :], y[None, :, :])
    es, eo = (1, eps) if src.side == 1 else (eps, 1)
    primary = uniform(rx - tx, src.axis, es)
    reflected = scattered(rx, src.side, tx, src.side, src.axis, eps, order)
    transmitted = scattered(rx, -src.side, tx, src.side, src.axis, eps, order)

    def integrated(field):
        return np.einsum("pic,im->pmc", field, basis)

    first = [integrated(a + b) for a, b in zip(primary, reflected)]
    second = [integrated(c) for c in transmitted]
    first[0][..., 2] *= es
    second[0][..., 2] *= eo
    return np.array(
        [
            np.linalg.norm(x[..., idx] - y[..., idx]) / np.linalg.norm(y[..., idx])
            for idx in (slice(0, 2), 2)
            for x, y in zip(first, second)
        ]
    )
