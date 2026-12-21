"""One Fourier harmonic in an infinite dielectric annulus. Metal radius a = 1."""

from dataclasses import dataclass

import numpy as np
from scipy import special


def matched(x, m, d, eps):
    """Match I_m, K_m and displacement directly, with unit free charge at r=1."""
    if x == 0:
        if not m:
            raise ValueError("the potential needs a return for uniform line charge")
        ia = ka = ib = kb = m
        down = up = d ** (-m)
    else:
        y = d * x

        def slope(z):
            return (
                m + z * special.ive(m + 1, z) / special.ive(m, z),
                -m + z * special.kve(m + 1, z) / special.kve(m, z),
            )

        ia, ka = slope(x)
        ib, kb = slope(y)
        down = special.kve(m, y) / special.kve(m, x) * np.exp(x - y)
        up = special.ive(m, x) / special.ive(m, y) * np.exp(x - y)

    # With unit K contribution at r=1, the I contribution at r=d is c.
    c = (eps - 1) * kb * down / (eps * ib + kb)
    return (1 + up * c) / (ia + eps * ka + (1 - eps) * ia * up * c)


def vacuum(x, m, d):
    """Potential on either interface from a charged harmonic on either one."""
    if x == 0:
        if not m:
            raise ValueError("the potential needs a return for uniform line charge")
        return np.array([[1, d ** (-m)], [d ** (-m), 1]]) / (2 * m)
    y = d * x
    lower = np.array([[x, x], [x, y]])
    upper = np.array([[x, y], [y, y]])
    return special.ive(m, lower) * special.kve(m, upper) * np.exp(lower - upper)


def primitive(t, n):
    """Integral from 0 to t of normalized shifted Legendre polynomial n."""
    if n == 0:
        return t
    z = 2 * t - 1
    return (special.eval_legendre(n + 1, z) - special.eval_legendre(n - 1, z)) / (
        2 * np.sqrt(2 * n + 1)
    )


@dataclass(frozen=True)
class Trial:
    """Surface charge map and material mass in the section and along the axis."""

    charge: np.ndarray
    mass: np.ndarray
    axial: np.ndarray

    def response(self, air, x, eps):
        """Stationary value and normalized loss. Keep charge and field solves separate."""
        if eps == 1:
            return air[0, 0], 0
        # Each axial mode has radial flux amplitude proportional to x.
        scale = np.where(self.axial > 0, x, 1.0)
        q = self.charge * scale
        gram = (self.mass * scale) * scale[:, None] + np.diag(self.axial)
        coupling = air[0] @ q
        y = -np.linalg.solve(gram + (eps - 1) * (q.T @ air @ q), coupling)
        value = air[0, 0] + (eps - 1) * (coupling @ y)
        heat = -eps.imag * (y.conj() @ gram @ y).real
        return value, heat


def trial(m, d, *, transverse=True, order=0):
    """Nested solenoidal bases, adding one axial flux and internal modes at order >= 1."""
    ell = np.log(d)
    u, w = special.roots_legendre(48 + order)
    log_r = (1 + u) * (ell / 2)
    w *= ell / 2
    if m and transverse:
        # Exact harmonic transverse field at x=0 with either normal trace.
        s = np.sinh(m * ell)
        g, h = np.sinh(m * log_r) / s, np.cosh(m * log_r) / s
        radial = [g[::-1], g]
        angular = [-h[::-1], h]
        charge = [(-1, 0), (0, 1)]
        for n in range(1, order):
            # Extra angular flux with no charge at either interface.
            radial.append(primitive(log_r / ell, n))
            angular.append(np.sqrt(2 * n + 1) * special.eval_legendre(n, u) / (m * ell))
            charge.append((0, 0))
    else:
        radial = [np.ones_like(log_r)]
        angular = [np.zeros_like(log_r)]
        charge = [(-1, 1)]

    axial = [0.0] * len(radial)
    t = np.expm1(2 * log_r) / (d**2 - 1)
    for n in range(order):
        radial.append(primitive(t, n))
        angular.append(np.zeros_like(log_r))
        axial.append(2 / (d**2 - 1))
        charge.append((0, int(n == 0)))

    mass = sum((f * w) @ f.T for f in map(np.array, (radial, angular)))
    return Trial(np.array(charge).T, mass, np.array(axial))
