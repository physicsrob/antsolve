"""Independent spectral EFIE of the passive open circular support.

Because the impressed field here has no midplane or azimuthal symmetry,
use both axial parities, both angular phases and independent hoop terms.
"""

from dataclasses import dataclass

import numpy as np
from scipy import special

from experiments.physics.coupled import pair

from .tables import ETA

K = 6.283185308 * 7.10e6 / 299.8e6
HALF = 6.0
CENTER_Z = 8.0
RADIUS = 0.010
RHO = RADIUS / HALF
KAPPA = K * HALF


def axis(gap):
    return 0.036 + gap


@dataclass(frozen=True)
class Mast:
    """U[j,n] gives axial current, V[j,n] gives its divergence primitive.

    Angular columns are 1, cos(phi), sin(phi), cos(2 phi), sin(2 phi), ...
    V[0,n] is exceptional. This slot carries independent axisymmetric hoop
    current, since divergence for that symmetry follows from U alone.
    """

    axial: int
    angular: int

    @property
    def width(self):
        return 2 * self.angular + 1

    @property
    def size(self):
        return self.width * (2 * self.axial + 1)

    def split(self, x):
        p = self.width * self.axial
        return x[:p].reshape(self.width, self.axial), x[p:].reshape(self.width, self.axial + 1)

    def select(self, other):
        """Indices of a nested space in this ordering."""
        if self.angular < other.angular or self.axial < other.axial:
            raise ValueError("cannot enlarge the spectral space by restriction")
        u, v = self.split(np.arange(self.size))
        return np.r_[
            u[: other.width, : other.axial].ravel(), v[: other.width, : other.axial + 1].ravel()
        ]

    def matrix(self, rule=pair.Rule()):
        moments = self._moments(rule)
        out = np.zeros((self.size, self.size), complex)
        u, v = self.split(np.arange(self.size))
        for j in range(self.width):
            m = (j + 1) // 2
            axial, charge, hoop = moments[:, m]
            if j == 0:
                out[np.ix_(u[0], u[0])] = (axial - charge)[1:, 1:]
                out[np.ix_(v[0], v[0])] = hoop
            else:
                w = hoop * (RHO / m) ** 2
                out[np.ix_(u[j], u[j])] = (axial + w)[1:, 1:]
                out[np.ix_(v[j], v[j])] = w - charge
                out[np.ix_(u[j], v[j])] = -w[1:, :]
                out[np.ix_(v[j], u[j])] = -w[:, 1:]
        return out

    def _moments(self, rule):
        """Direct Hankel tail rotation for all integer axial orders, including zero."""
        split = rule.split * (self.axial + 1) / 2 + 8
        n = np.arange(self.axial + 1)
        i, j = np.triu_indices(len(n))
        m = np.arange(self.angular + 2)
        total = np.zeros((3 * (len(m) - 1), len(i)), complex)

        def factors(q, weight):
            b = RHO * np.emath.sqrt((q - KAPPA) * (q + KAPPA))[:, None]
            ring = special.ive(m, b) * special.kve(m, b) * np.exp(b.real - b) / (4 * np.pi)
            scalar = ring[:, :-1].copy()
            scalar[:, 0] *= 2
            hoop = 0.5 * (ring[:, np.abs(m[:-1] - 1)] + ring[:, 1:])
            hoop[:, 0] *= 2
            parts = np.hstack(((KAPPA / q[:, None]) ** 2 * scalar, scalar, KAPPA**2 * hoop))
            return parts.T * weight

        for q, w in pair._real_nodes(KAPPA, split, rule):
            b = special.jv(n[:, None], q)
            total += factors(q, w) @ (b[i] * b[j]).T

        # Split J_n J_l into outgoing times incoming and two outgoing
        # factors on the positive evanescent tail. Rotate the latter pair.
        t, w = special.roots_legendre(rule.smooth)
        s = (t + 1) / 2
        q = split / s
        h = special.hankel1e(n[:, None], q)
        total += factors(q, w * split / (4 * s * s)) @ (h[i] * h[j].conj()).real.T

        t, w = special.roots_laguerre(rule.rotated)
        q = split + 0.5j * t
        h = special.hankel1e(n[:, None], q)
        total += (factors(q, w * 0.25j * np.exp(2j * split)) @ (h[i] * h[j]).T).real

        # sin(n arccos(z/L))/n has transform pi i^(n-1) J_n(q)/q.
        # The phase difference annihilates just the odd-even cross terms.
        phase = np.array([1, 0, -1, 0])[(i - j) % 4]
        total *= (1j * ETA * np.pi / KAPPA) * phase
        out = np.zeros((3, self.angular + 1, len(n), len(n)), complex)
        out[..., i, j] = out[..., j, i] = total.reshape(3, self.angular + 1, -1)
        return out

    def elements(self, x, gap, *, extra=12):
        """Physical locations and J dS, with the endpoint singularity cancelled."""
        u, v = self.split(x)
        labels = np.arange(self.width)
        m = (labels + 1) // 2
        count = self.axial + extra
        around = 2 * self.angular + extra
        theta = np.pi * (np.arange(count) + 0.5) / count
        phi = 2 * np.pi * np.arange(around) / around
        n = np.arange(self.axial + 1)
        st = np.sin(theta)
        ax = np.sin(np.outer(theta, n[1:])) * st[:, None] / n[1:]
        ring = np.outer(m, phi)
        modes = np.where(labels[:, None] % 2, np.cos(ring), np.sin(ring))
        modes[0] = 1.0
        primitive = np.where(labels[:, None] % 2, np.sin(ring), -np.cos(ring))
        primitive[0] = 1.0
        current = ax @ u.T @ modes
        flow = v.copy()
        flow[1:, 1:] -= u[1:]
        flow[1:] *= (RHO / m[1:])[:, None]
        hoop = -np.cos(np.outer(theta, n)) @ flow.T @ primitive
        cs, sn = np.cos(phi), np.sin(phi)
        xyz = np.empty((count, around, 3))
        xyz[..., 0] = RADIUS * cs
        xyz[..., 1] = axis(gap) + RADIUS * sn
        xyz[..., 2] = CENTER_Z + HALF * np.cos(theta)[:, None]
        j = np.stack((-sn * hoop, cs * hoop, current), axis=-1)
        return xyz.reshape(-1, 3), j.reshape(-1, 3) * (HALF * np.pi / (count * around))
