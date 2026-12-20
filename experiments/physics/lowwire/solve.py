"""Solve the even longitudinal modes. Compare feed work with the two outgoing fluxes."""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy import special

from ...galerkin import earth_reference as old
from ...galerkin import reference as tube

from .spectrum import A, K, panels


@dataclass(frozen=True)
class Result:
    z: complex
    field: np.ndarray
    air: float
    slope: complex
    soil: float
    near: float

    @property
    def accepted(self):
        return (1 / self.z).real / 2

    @property
    def balance(self):
        return (self.air + self.soil + self.near) / self.accepted - 1

    def errors(self, ref):
        return dict(
            z=abs(self.z / ref.z - 1),
            field=np.linalg.norm(self.field - ref.field) / np.linalg.norm(ref.field),
            air=abs(self.air / ref.air - 1),
            slope=abs(self.slope / ref.slope - 1),
            soil=(self.accepted - self.air - ref.near - ref.soil) / ref.accepted,
        )


def far(h, eps, transform, order=16, *, ring=True):
    """Independent polar quadrature for air power and propagating transmission.

    transform returns the one-dimensional Fourier transform of the current.
    Sample E_phi(60,90) and E_theta(37,0) with origin on the ground.
    """
    mu, weights = panels(order, [0, 0.02, 0.08, 0.25, 0.5, 1])
    phi = (np.arange(order) + 0.5) * np.pi / (2 * order)
    scale = tube.ETA * K**2 / (16 * np.pi)

    def fields(v, cos):
        te, tm = old.fresnel(v, eps)
        phase = np.exp(1j * K * h * v)
        q = K * np.sqrt(1 - v**2) * cos
        axial = transform(q)
        if ring:
            axial *= special.j0(A * np.sqrt(K**2 - q**2))
        return axial, te, tm, phase

    m, c = mu[:, None], np.cos(phi)
    current, rs, rp, u = fields(m, c)
    te, tm = 1 - c**2, (m * c) ** 2
    sky = te * abs(u + rs / u) ** 2 + tm * abs(u - rp / u) ** 2
    soil = te * (1 - abs(rs) ** 2) + tm * (1 - abs(rp) ** 2)

    def power(density):
        return scale * (weights @ (abs(current) ** 2 * density).mean(axis=1))

    m = np.cos(np.deg2rad([60, 37]))
    sample, rs, rp, u = fields(m, np.array([0.0, 1.0]))
    field = 1j * tube.ETA * K / (4 * np.pi) * sample
    field[0] *= u[0] + rs[0] / u[0]
    field[1] *= -m[1] * (u[1] - rp[1] / u[1])
    return field, power(sky), power(soil)


def modes_far(c):
    # No orders above 49 contribute appreciably at |q| <= K.
    n = tube.orders(min(len(c), 25))

    def transform(q):
        x = q.ravel()[:, None]
        angles = (np.pi / 2) * (special.jv(n - 1, x) + special.jv(n + 1, x))
        return (angles @ c[: len(n)]).reshape(q.shape)

    return transform


@lru_cache(maxsize=2)
def free(modes, cutoff=16384):
    high = tube.high_integral(K, modes, cutoff, tube.PANEL_ORDER)
    return tube.operator(K, high, tube.BRANCH_ORDER)


def modes_at(q, count):
    n = tube.orders(count)
    return tube.odd_bessels(count, q) * n[:, None] * (np.pi / q)


def matrix(b, f):
    """Use real products for the even transforms. Reciprocity uses transpose."""
    return (b * f.real) @ b.T + 1j * ((b * f.imag) @ b.T)


def solve(h, eps, spec, basis, own, drive, radiation, method="ring", *, levels=(), order=16):
    """Hold the drive and direct block fixed while replacing the reflected reaction."""
    f, df = getattr(spec, method)
    z = own + matrix(basis, f)
    cases = [*levels, len(z)]
    for n in cases:
        v = drive[:n]
        c = np.linalg.solve(z[:n, :n], v)
        impedance = 1 / (v @ c)
        wave = c.real @ basis[:n] + 1j * (c.imag @ basis[:n])
        slope = impedance**2 * (wave**2 @ df)
        near = abs(wave) ** 2 @ spec.evanescent
        field, air, soil = far(h, eps, radiation(c), order)
        yield Result(impedance, field, air, slope, soil, near)


def reference(h, eps, spec, own, *, levels=(), order=16):
    n = len(own)
    basis = modes_at(spec.q, n)
    return list(
        solve(h, eps, spec, basis, own, tube.excitation(n), modes_far, levels=levels, order=order)
    )
