"""Direct current transforms and finite cylinders, using only solved Q and the source."""

from functools import lru_cache
from math import pi

import numpy as np
from scipy.sparse import csr_matrix
from scipy.special import j0, j1, roots_legendre

ETA = 376.73


@lru_cache(maxsize=None)
def _shapes(p):
    nodes = np.linspace(0, 1, p + 1)
    out = []
    for i in range(p + 1):
        poly = np.polynomial.Polynomial.fromroots(np.delete(nodes, i))
        out.append(poly / poly(nodes[i]))
    return out


class _Axis:
    """Piecewise interpolation on one meridian coordinate, including the sheet cut."""

    def __init__(self, nodes, p, radial=False):
        self.p, self.nodes, self.radial = p, nodes, radial
        unique, last = np.unique(nodes[::-1], return_index=True)
        self.edges = unique[::p]
        self.first = (len(nodes) - last - 1)[:-1:p]

    def at(self, x):
        x = np.atleast_1d(x)
        i = np.searchsorted(self.edges, x, side="right") - 1
        h = self.edges[i + 1] - self.edges[i]
        u = (x - self.edges[i]) / h
        v = np.stack([a(u) for a in _shapes(self.p)], axis=1)
        d = np.stack([a.deriv()(u) for a in _shapes(self.p)], axis=1)
        if self.radial:
            # First-cell polynomials satisfy a double zero on the axis.
            axis = i == 0
            ref = np.arange(1, self.p + 1) / self.p
            d[axis, 1:] = (v[axis, 1:] + d[axis, 1:] * u[axis, None]) / ref
            v[axis, 1:] *= u[axis, None] / ref
            v[axis, 0] = d[axis, 0] = 0
        ids = self.first[i, None] + np.arange(self.p + 1)
        indptr = np.arange(len(i) + 1) * (self.p + 1)
        return tuple(
            csr_matrix((a.ravel(), ids.ravel(), indptr), shape=(len(i), len(self.nodes)))
            for a in (v, d / h[:, None])
        )

    def rule(self, start, end):
        edges = self.edges
        intervals = np.r_[start, edges[(edges > start) & (edges < end)], end]
        u, w = roots_legendre(9)
        h = np.diff(intervals)[:, None] / 2
        x = (intervals[:-1, None] + h * (u + 1)).ravel()
        return x, (h * w).ravel(), *self.at(x)


class Direct:
    """Separate radiation and flux checks with derivative evaluation in real space."""

    def __init__(self, f):
        self.f, self.q = f, f.q.detach().numpy()
        self.radial = _Axis(f.r, f.degree, True)
        self.axial = _Axis(f.z, f.degree)

    def cylinder(self, fraction):
        """Signed real Poynting flux in watts across a closed cylinder."""
        g, q = self.f.section, self.q
        r0 = max(g.outer, g.radius)
        radius = r0 + fraction * (self.f.air_r - r0)
        height = g.length / 2 + fraction * (self.f.air_z - g.length / 2)
        r, wr, vr, _ = self.radial.rule(0, radius)
        _, wz, vz, _ = self.axial.rule(0, height)
        br, dr = self.radial.at(radius)
        bz, dz = self.axial.at(height)
        side = np.vdot((vz @ (br @ q).T).ravel(), wz * (vz @ (dr @ q).T).ravel() / radius)
        caps = np.vdot((vr @ (bz @ q.T).T).ravel(), wr * (vr @ (dz @ q.T).T).ravel() / r)
        return (1j * ETA / (2 * pi * self.f.k) * (side + caps)).real

    def currents(self, mu, eps):
        """Contributions of PEC, volume feed and polarization to F_theta."""
        f, q = self.f, self.q
        g, k = f.section, f.k
        s = np.sqrt(1 - mu**2)
        a, b = g.radius, g.source_radius
        z0 = 0 if b is None else g.span / 2
        z, wz, vz, _ = self.axial.rule(z0, g.length / 2)
        side = np.searchsorted(f.r, a)
        current = q[side + 1] if b is not None else q[side + 1] - q[side]
        electric = 2 * s * j0(k * s * a) * (np.cos(k * np.outer(mu, z)) @ (wz * (vz @ current)))
        source = np.zeros_like(electric)
        bound = np.zeros_like(electric)
        if b is not None:
            r, wr, vr, _ = self.radial.rule(0, a)
            for sign, edge in ((1, z0), (-1, g.length / 2)):
                radial = vr @ q[:, np.searchsorted(f.z, edge)]
                electric += (
                    sign * 2 * mu * np.sin(k * mu * edge) * (j1(k * np.outer(s, r)) @ (wr * radial))
                )
            x = k * s * b
            source = s * f.current.item() * g.span * np.sinc(k * mu * z0 / pi) * (2 * j1(x) / x)

        if eps != 1:
            r, wr, vr, dr = self.radial.rule(g.inner, g.outer)
            z, wz, vz, dz = self.axial.rule(g.start, g.end)
            jr = -(dz @ (vr @ q).T).T
            jz = (vz @ (dr @ q).T).T
            xr, xz = k * np.outer(s, r), k * np.outer(mu, z)
            radial = (j1(xr) * wr @ jr * (np.sin(xz) * wz)).sum(axis=1)
            axial = (j0(xr) * wr @ jz * (np.cos(xz) * wz)).sum(axis=1)
            bound = 2 * (1 - 1 / eps) * (mu * radial + s * axial)

        return (1j * k * ETA / (4 * pi)) * np.array([electric, source, bound])
