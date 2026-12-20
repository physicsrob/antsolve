"""Direct Galerkin integration on an open cylindrical current sheet.

SI lengths, currents integrated around each ring, peak phasors with exp(+jwt).
Differentiate the host and observation radius at fixed wire geometry.
"""

from dataclasses import dataclass
from functools import lru_cache
from math import pi

import numpy as np
import torch
from scipy import special

# Match experiments.galerkin.reference for the independent vacuum control.
C0, ETA0 = 299.8e6, 376.73
MU0, EPS0 = ETA0 / C0, 1 / (C0 * ETA0)


def real(x):
    return torch.as_tensor(x, dtype=torch.float64)


@lru_cache(maxsize=24)
def gauss(order):
    x, w = special.roots_legendre(order)
    return real((x + 1) / 2), real(w / 2)


@dataclass(frozen=True)
class Medium:
    hz: float
    er: float | torch.Tensor
    sigma: float | torch.Tensor = 0.0

    def __post_init__(self):
        if not (self.hz > 0 and self.er > 0 and self.sigma >= 0):
            raise ValueError("expected positive frequency and permittivity and passive loss")

    @property
    def omega(self):
        return 6.283185308 * self.hz

    @property
    def epsilon(self):
        return EPS0 * real(self.er) - 1j * real(self.sigma) / self.omega

    @property
    def k(self):
        return self.omega * (MU0 * self.epsilon).sqrt()


@dataclass(frozen=True)
class Tube:
    length: float = 0.5
    radius: float = 0.001
    span: float = 0.5 / 21

    def drive(self, n):
        """Exact mean of each piecewise linear hat over the 1 V drive."""
        a = self.span / self.length * n / 2
        centers = torch.arange(1, n, dtype=torch.float64) - n / 2

        def primitive(t):
            x = t.clamp(-1, 1)
            return x * (1 - x.abs() / 2)

        return (primitive(a - centers) - primitive(-a - centers)) / (2 * a)


def _ring_green(k, z, a, order):
    # Average the static term analytically. ellipkm1 expects 1-m.
    scale = np.hypot(z, 2 * a)
    static = 2 * special.ellipkm1((z / scale) ** 2) / (pi * scale)
    t, w = gauss(order)
    chord = 2 * a * torch.sin(pi / 2 * t)
    r = torch.hypot(real(z)[..., None], chord)
    dynamic = (torch.expm1(-1j * k * r) / r * w).sum(-1)
    return (real(static) + dynamic) / (4 * pi)


def reactions(host, tube, n, order):
    """First column of the complex symmetric Toeplitz matrix, in ohms."""
    # The distribution of axial separations for a pair of hats is cubic.
    # Integrate the four polynomial pieces. Grade toward coincident rings.
    d = tube.length / n
    t, w = (a.numpy() for a in gauss(order))
    m = np.arange(n - 1)[:, None, None]
    low = m + np.arange(-2, 2)[None, :, None]
    sign = np.where(low < 0, -1, 1)
    nearest = np.maximum(low, -low - 1)
    x = np.where(nearest == 0, t**5, t)
    weight = w * np.where(nearest == 0, 5 * t**4, 1)
    z = nearest + x
    u = abs(sign * z - m)
    c = np.where(u <= 1, (4 - 6 * u**2 + 3 * u**3) / 6, (2 - u) ** 3 / 6)
    minus_cdd = np.where(u <= 1, 2 - 3 * u, u - 2)
    green = _ring_green(host.k, d * z, tube.radius, order)
    vector = 1j * host.omega * MU0 * d**2 * real(c)
    charge = real(minus_cdd) / (1j * host.omega * host.epsilon)
    return (green * (vector + charge) * real(weight)).sum((-1, -2))


@dataclass(frozen=True)
class Current:
    host: Medium
    tube: Tube
    admittance: torch.Tensor
    z: torch.Tensor
    current: torch.Tensor  # I dz
    derivative: torch.Tensor  # dI

    @property
    def accepted(self):
        return self.admittance.real / 2

    def fields(self, radius, cosine, rings=5):
        """Return Er, Etheta, Hphi at exterior (r, cos theta)."""
        radius, cosine = torch.broadcast_tensors(real(radius), real(cosine))
        sine = (1 - cosine**2).sqrt()
        z, current, derivative = self.z, self.current, self.derivative
        a = self.tube.radius
        # Reflection about the observation plane folds the azimuth integral.
        phi = (torch.arange(rings, dtype=torch.float64) + 0.5) * pi / rings
        k = self.host.k
        outputs = []
        for rho, height in zip(
            (radius * sine).reshape(-1, 1, 1).split(64),
            (radius * cosine).reshape(-1, 1, 1).split(64),
            strict=True,
        ):
            dx = rho - a * phi.cos()
            dz = height - z[:, None]
            r = (dx**2 + (a * phi.sin()) ** 2 + dz**2).sqrt()
            g = torch.exp(-1j * k * r) / (4 * pi * r)
            dg = -g * (1 / r + 1j * k) / r
            gx, gz = (dg * dx).mean(-1), (dg * dz).mean(-1)
            scale = 1 / (1j * self.host.omega * self.host.epsilon)
            ex = scale * (gx @ derivative)
            ez = scale * (gz @ derivative) - 1j * self.host.omega * MU0 * (g.mean(-1) @ current)
            outputs.append(torch.stack((ex, ez, -(gx @ current))))
        ex, ez, hp = torch.cat(outputs, dim=1).reshape(3, *radius.shape)
        return sine * ex + cosine * ez, cosine * ex - sine * ez, hp

    def flux(self, radius, angles, **quad):
        """Outward time-averaged power across a sphere, W."""
        t, w = gauss(angles)
        _, et, hp = self.fields(radius, 2 * t - 1, **quad)
        return 2 * pi * radius**2 * (w @ (et * hp.conj()).real)

    def absorption(self, inner, outer, angles, radial, **quad):
        """Ohmic power in a source-free spherical shell, W."""
        t, w = gauss(angles)
        x, v = gauss(radial)
        r = inner + (outer - inner) * x
        er, et, _ = self.fields(r[:, None], 2 * t - 1, **quad)
        density = (er.abs() ** 2 + et.abs() ** 2) @ w
        return 2 * pi * self.host.sigma * (outer - inner) * (v @ (r**2 * density))

    def far(self, cosine):
        """r exp(jkr) Etheta in V, ring phase integrated with J0."""
        z, current = self.z, self.current
        k = self.host.k.item()
        u = np.asarray(cosine)
        s = np.sqrt(1 - u**2)
        axial = np.exp(1j * k * u[..., None] * z.numpy()) @ current.detach().numpy()
        return (
            1j
            * self.host.omega
            * MU0
            / (4 * pi)
            * s
            * special.jv(0, k * self.tube.radius * s)
            * axial
        )


def piecewise(host, tube, nodes, axial):
    """Sample a continuous piecewise linear current that vanishes at both tips."""
    n = len(nodes) - 1
    d = tube.length / n
    t, w = gauss(axial)
    z = (torch.arange(n)[:, None] - n / 2 + t) * d
    change = nodes.diff()[:, None]
    current = (nodes[:-1, None] + change * t) * d * w
    derivative = change * w
    admittance = (tube.drive(n) * nodes[1:-1]).sum()
    return Current(host, tube, admittance, z.flatten(), current.flatten(), derivative.flatten())


def solve(host, n, tube=Tube(), order=16, axial=3):
    col = reactions(host, tube, n, order)
    i = torch.arange(n - 1)
    matrix = col[(i[:, None] - i).abs()]
    coeff = torch.linalg.solve(matrix, tube.drive(n).to(col.dtype))
    return piecewise(host, tube, torch.nn.functional.pad(coeff, (1, 1)), axial)
