"""Independent charge, field and outgoing-power probes in SI units."""

from dataclasses import dataclass
from math import pi

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import j0, j1

from .surface import ETA, TWOPI, gauss, wavenumber


@dataclass(frozen=True)
class Samples:
    # Weighted moments of the total current times tangent, and its derivative.
    z: np.ndarray
    a: np.ndarray
    iz: np.ndarray
    ir: np.ndarray
    slope: np.ndarray

    def power(self, mhz):
        """Radiation in W via the transverse current spectrum, peak drive."""
        k = wavenumber(mhz)
        u, w = leggauss(24)
        sine = np.sqrt(1 - u**2)[:, None]
        arg = k * sine * self.a
        far = 1j * u[:, None] * j1(arg) * self.ir - sine * j0(arg) * self.iz
        field = -1j * ETA * k / (4 * pi) * (np.exp(1j * k * u[:, None] * self.z) * far).sum(1)
        return pi / ETA * (w @ abs(field) ** 2)

    def fields(self, mhz, z, rho, angle=32):
        """E_r, E_z and H_phi for an observation in the meridian phi = 0."""
        k = wavenumber(mhz)
        x, w = gauss(angle)
        cosine = np.cos(pi * x)
        dr = rho - self.a[:, None] * cosine
        dz = z - self.z[:, None]
        r = np.sqrt(dz**2 + dr**2 + (self.a[:, None] * np.sin(pi * x)) ** 2)
        g = np.exp(-1j * k * r) * w / (4 * pi * r)
        derivative = -(1 + 1j * k * r) * g / r**2
        jr = self.ir[:, None] * cosine
        jz = self.iz[:, None]

        def e(j, d):
            return -1j * ETA / k * (k**2 * g * j + self.slope[:, None] * d * derivative).sum()

        return np.array([e(jr, dr), e(jz, dz), (derivative * (dz * jr - dr * jz)).sum()])


def surface_samples(mesh, current, model, order=8):
    x, w = gauss(order)
    use = mesh.axial if model == "tied" else slice(None)
    d = np.diff(mesh.nodes, axis=0)[use]
    slope = np.diff(current)[use, None]
    v = w * (current[:-1, None][use] + x * slope)
    coords = mesh.nodes[:-1][use, None] + x[:, None] * d[:, None]
    return Samples(
        *coords.reshape(-1, 2).T,
        (v * d[:, 0, None]).ravel(),
        (v * d[:, 1, None]).ravel(),
        (slope * w).ravel(),
    )


def default_samples(response, mhz, order=28):
    """Reproject Antsolve's own piecewise sinusoidal currents and charge on rings."""
    g = response._geometry
    a, b, c = (v.detach().numpy()[:, None] for v in response._abc)
    k = wavenumber(mhz)
    x, w = gauss(order)
    length = g.length.detach().numpy()[:, None] * g.wavelength.item()
    dz = length * (x - 0.5)
    z = g.center.detach().numpy()[:, 2, None] * g.wavelength.item() + dz
    radius = g.radius.detach().numpy() * g.wavelength.item()
    i = a + c + b * np.sin(k * dz) - 2 * c * np.sin(k * dz / 2) ** 2
    slope = k * (b * np.cos(k * dz) - c * np.sin(k * dz))
    return Samples(
        z.ravel(),
        radius.repeat(order),
        (i * w * length).ravel(),
        np.zeros(i.size),
        (slope * w * length).ravel(),
    )


def charge(mesh, current, mhz):
    """Integrated charge on the single shoulder and local outer-edge exponents."""
    step = np.flatnonzero(~mesh.axial)
    i, j = step[0], step[-1] + 1
    distance = np.linalg.norm(np.diff(mesh.nodes, axis=0), axis=1)
    density = -np.diff(current) / (1j * TWOPI * mhz * 1e6 * distance)
    q = density[step] @ distance[step]
    assert abs(current[i] - current[j] - 1j * TWOPI * mhz * 1e6 * q) < 1e-14

    def exponent(panels):
        d = distance[panels]
        midpoint = d.cumsum() - d / 2
        return np.polyfit(np.log(midpoint[3:]), np.log(abs(density[panels][3:])), 1)[0]

    # Drop the first three panels on each side. The first is a cell average
    # over a singular endpoint, and its immediate neighbors see mesh error.
    use = np.arange(8)
    return q, abs((current[i] - current[j]) / current[i]), exponent(i - 1 - use), exponent(i + use)
