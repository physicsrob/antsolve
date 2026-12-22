"""Evaluate the two electric traces from solved currents on an unforced straight leg."""

from dataclasses import dataclass
from math import pi

import numpy as np

from antsolve.solvers.joint import curved, round_fields
from antsolve.solvers.joint.types import ETA

from .modal import moments

E_SCALE = -1j * ETA / (4 * pi)


def basis(phi, m):
    out = np.ones((len(phi), 2 * m + 1))
    angles = np.asarray(phi)[:, None] * np.arange(1, m + 1)
    out[:, 1::2], out[:, 2::2] = np.cos(angles), np.sin(angles)
    return out


def rotate(c):
    """Azimuthal derivative divided by harmonic number. Annihilate the mean."""
    out = np.zeros_like(c)
    out[..., 1::2], out[..., 2::2] = c[..., 2::2], -c[..., 1::2]
    return out


@dataclass
class Leg:
    """Ascending global z. All angles measured from global x toward y."""

    a: float
    k: float
    cuts: np.ndarray
    low: np.ndarray  # I at lower end, in amperes
    high: np.ndarray  # I at upper end
    bubble: np.ndarray  # mean I coefficient of 4u(1-u)
    hoop: np.ndarray  # a H
    charge: np.ndarray  # q = 2 pi a div_S(J) / k at the panel midpoint
    linear: np.ndarray  # mean q coefficient of (1-2u)

    @property
    def m(self):
        return self.charge.shape[1] // 2

    @property
    def lengths(self):
        return np.diff(self.cuts)

    @property
    def jumps(self):
        # q above minus q below each cut. Include the two bounding rings
        # of the selected straight part. The rest of the tube is evaluated
        # separately with the original source moments.
        value = np.zeros((len(self.cuts), 2 * self.m + 1), complex)
        value[:-1] += self.charge
        value[1:] -= self.charge
        value[:-1, 0] += self.linear
        value[1:, 0] += self.linear
        return value

    @property
    def log_amplitudes(self):
        return E_SCALE * self.jumps / (pi * self.a)

    def predict_hoop_slope(self, panels):
        """Leading interior hoop residual for a locally linear charge profile."""
        i = np.asarray(panels)
        if (i <= 0).any() or (i >= len(self.charge) - 1).any():
            raise ValueError("the centered difference requires two adjacent straight panels")
        z = (self.cuts[1:] + self.cuts[:-1]) / 2
        diff = (self.charge[i + 1] - self.charge[i - 1]) / (z[i + 1] - z[i - 1])[..., None]
        return -E_SCALE / self.a * rotate(diff)

    def coefficients(self, z, h=0.0, **options):
        """Return Fourier coefficients for axial and hoop fields at one radius."""
        # x is source z' minus observation z. All panel integrals are
        # differences of primitive values at the same list of cuts.
        x = self.cuts[None, :] - np.asarray(z)[:, None]
        prim, rings = moments(x, self.a, h, self.k, self.m + 2, **options)
        p0, p1, p2 = np.diff(prim, axis=1).transpose(3, 0, 1, 2)
        length = self.lengths[None, :, None]
        origin = x[:, :-1, None]
        u = (p1 - origin * p0) / length
        u2 = (p2 - 2 * origin * p1 + origin**2 * p0) / length**2
        mode = (np.arange(2 * self.m + 1) + 1) // 2
        current = (p0 - u)[:, :, mode] * self.low + u[:, :, mode] * self.high
        current[:, :, 0] += 4 * (u - u2)[:, :, 0] * self.bubble
        axial = self.k * current.sum(axis=1)
        # Integrating the axial derivative of G by parts gives the charge
        # jumps at the cuts and the smooth, purely mean charge derivative.
        axial += (rings[:, :, mode] * self.jumps).sum(axis=1)
        axial[:, 0] -= (2 * self.linear / self.lengths * p0[:, :, 0]).sum(axis=1)

        # The scalar term differentiates q around a periodic ring. The
        # vector term projects source onto observer hoop direction.
        projected = (p0[:, :, abs(mode - 1)] + p0[:, :, mode + 1]) / 2
        hoop = self.k * (projected * self.hoop).sum(axis=1)
        hoop += (p0[:, :, mode] * rotate(self.charge)).sum(axis=1) * (mode / (self.a + h))
        return E_SCALE * np.stack((axial, hoop), axis=-1)


def _pack(body, k):
    """Map the solved degrees of freedom once with the installed lifts."""
    if body.m is not None or np.any(body.shift.detach().numpy()):
        raise ValueError("this study uses fixed, untranslated metal tubes")
    tube = body.surface
    mesh, *triples = curved.pack(tube, k)
    p = 2 * tube.m + 1

    def apply(entries, stride):
        mapped = round_fields._map(entries, len(mesh) * stride, body.j)
        return mapped.detach().numpy().reshape(len(mesh), stride)

    return mesh, apply(triples[:3], 3 * p + 1), apply(triples[3:], p + 1)


def _leg(tube, k, which, vector, scalar):
    """Transform path coefficients into global cylindrical coordinates."""
    p = 2 * tube.m + 1
    selected = np.flatnonzero(which)
    if not len(selected):
        raise ValueError("no straight feeder panels")
    positive = tube.tangent[selected[0], 2] > 0
    sign = 1 if positive else -1
    if not positive:
        selected = selected[::-1]
    e1 = tube.e1[selected]
    angle = np.arctan2(e1[:, 1], e1[:, 0])[:, None] * np.arange(1, tube.m + 1)
    cs, sn = np.cos(angle), np.sin(angle)

    def global_coeff(c):
        # local azimuth is sign * (theta - angle of the local first axis).
        x, y = c[:, 1::2], sign * c[:, 2::2]
        result = c.copy()
        result[:, 1::2], result[:, 2::2] = cs * x - sn * y, sn * x + cs * y
        return result

    starts, lengths = tube.origin[selected, 2], tube.length[selected]
    lo = starts if positive else starts - lengths
    np.testing.assert_allclose(lo[:-1] + lengths[:-1], lo[1:], rtol=0, atol=2e-13)
    cuts = np.r_[lo, lo[-1] + lengths[-1]]
    v = sign * vector[selected]
    left, right, hoop = (global_coeff(c) for c in np.split(v[:, : 3 * p], 3, axis=1))
    low, high = (left, right) if positive else (right, left)
    q = scalar[selected]
    return Leg(tube.a, k, cuts, low, high, v[:, -1], hoop, global_coeff(q[:, :p]), sign * q[:, -1])


@dataclass
class Remote:
    """The unmodified exterior quadrature on panels away from the selected leg."""

    mesh: np.ndarray
    vector: np.ndarray
    scalar: np.ndarray
    a: float
    m: int

    def exterior(self, k, points, order):
        q = curved._gauss(order)
        phases = round_fields._angles(self.m, k * self.a) + 1
        out = np.zeros((len(points), 2, 3), dtype=np.complex128)
        status = round_fields._kernel()(
            len(self.mesh),
            self.mesh,
            self.a,
            k,
            self.m,
            phases,
            order,
            q,
            self.vector.ravel(),
            self.scalar.ravel(),
            len(points),
            points,
            out,
        )
        if status:
            raise ArithmeticError(f"remote exterior integration failed with status {status}")
        return ETA / (4 * pi) * out[:, 0]


class Trace:
    """Complex axial and hoop phasors on a straight leg in a PEC tube assembly."""

    def __init__(self, currents, k, y):
        self.y = y
        self.remote = []
        for i, body in enumerate(currents):
            tube = body.surface
            mesh, v, q = _pack(body, k)
            if i == 0:
                straight = (abs(tube.tangent[:, 2]) > 1 - 1e-13) & (tube.curvature == 0).all(1)
                on_axis = np.linalg.norm(tube.origin[:, :2] - [0, y], axis=1) < 1e-12
                chosen = straight & on_axis
                self.leg = _leg(tube, k, chosen, v, q)
                mesh, v, q = mesh[~chosen], v[~chosen], q[~chosen]
            if len(mesh):
                self.remote.append(Remote(mesh, v, q, tube.a, tube.m))

    def evaluate(self, z, phi, *, h=0.0, order=48, terms=28, remote_order=12, finite_part=False):
        """At a seam, finite_part=True removes A log(8a/|x|) before taking the limit."""
        z, phi = np.asarray(z), np.asarray(phi)
        values = np.empty((len(z), len(phi), 2), dtype=complex)
        angular = basis(phi, self.leg.m)
        for i in range(0, len(z), 32):
            batch = z[i : i + 32]
            coeff = self.leg.coefficients(
                batch, h, order=order, terms=terms, finite_part=finite_part
            )
            values[i : i + 32] = angular @ coeff
        return values + self.off_leg(z, phi, h=h, order=remote_order)

    def off_leg(self, z, phi, *, h=0.0, order=12):
        """Only contributions from outside the straight observation cylinder."""
        if not self.remote:
            return np.zeros((len(z), len(phi), 2), dtype=complex)
        points = cylinder(z, self.y, self.leg.a + h, phi)
        field = sum(r.exterior(self.leg.k, points, order) for r in self.remote)
        return tangent(field, phi)


def cylinder(z, y, radius, phi):
    center = np.zeros((len(z), 3))
    center[:, 1] = y
    center[:, 2] = z
    radial = np.column_stack((np.cos(phi), np.sin(phi), np.zeros_like(phi)))
    return (center[:, None, :] + radius * radial).reshape(-1, 3)


def tangent(e, phi):
    field = e.reshape(-1, len(phi), 3)
    hoop = -np.sin(phi) * field[..., 0] + np.cos(phi) * field[..., 1]
    return np.stack((field[..., 2], hoop), axis=-1)
