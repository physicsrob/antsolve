"""Independent one-dimensional checks for horizontal wire pairs over soil.

For x = center difference + s - t, the Cartesian field is constant along
the s,t overlap. Integrate all products of basis functions on it exactly.
This reduction is specific to straight horizontal wires with equal lengths.
"""

import numpy as np

from antsolve.kernels import NEC2
from tests.test_solver_ground_integrals import _cubic, _dipole_x, _norton_x, _table_x

K = NEC2.two_pi


def _samples(low, high, a, order, cuts=()):
    """Composite quadrature in asinh(x/a) resolving the azimuthal terms near x=0."""
    breaks = np.array(sorted(set([low, high] + [x for x in cuts if low < x < high])))
    u = np.arcsinh(breaks / a)
    nodes, w = np.polynomial.legendre.leggauss(order)
    sections = []
    for left, right in zip(u[:-1], u[1:]):
        n = max(1, int(np.ceil((right - left) / 1.2)))
        sections.extend(np.linspace(left, right, n + 1)[:-1])
    sections.append(u[-1])
    half = np.diff(sections)[:, None] / 2
    y = np.array(sections[:-1])[:, None] + half * (1 + nodes)
    return (a * np.sinh(y)).ravel(), (a * np.cosh(y) * w * half).ravel()


def _overlap(dx, lo, hi, T):
    """Outer products f(s) f(t)^T on the line s-t=dx after clipping s."""
    left, right = np.maximum(lo, dx - T), np.minimum(hi, dx + T)
    span = (right - left)[:, None, None]
    s = ((left + right) / 2)[:, None, None]
    t = s - dx[:, None, None]
    # Columns multiply 1, exp(i k s), exp(-i k s).
    basis = np.array([[1, 0, 0], [0, -0.5j, 0.5j], [-1, 0.5, 0.5]])
    p = np.array([0, 1, -1])[:, None]
    product = span * np.sinc((p + p.T) * K * span / (2 * np.pi))
    product = product * np.exp(1j * K * (p * s + p.T * t))
    return (basis @ product @ basis.T).real


def _integrate(d, lo, hi, T, a, order, field, cuts=()):
    # One overlap end changes owner at each inner corner.
    x, w = _samples(d + lo - T, d + hi + T, a, order, (d + lo + T, d + hi - T, *cuts))
    return np.einsum("i,ijk->jk", w * field(x), _overlap(x - d, lo, hi, T))


def _rims(height, a, radii, angles):
    for r in radii:
        square = r**2 - height**2 - a**2
        if square > 0:
            yield np.sqrt(square)
            yield -np.sqrt(square)
    for angle in angles:
        square = (height / np.tan(angle)) ** 2 - a**2
        if square > 0:
            yield np.sqrt(square)
            yield -np.sqrt(square)


def radial_reference(table, order):
    """Guide 10, one radial segment against its own shifted horizontal image."""
    T, a, h = np.array([1.25, 0.003, 2 * 0.01]) / (299.8 / 10)
    # Only region 1 occurs. The stencil changes at r=0.06 and theta=30,60 degrees.
    cuts = _rims(h, a, (0.06,), np.array([3, 6]) * 0.1745329252)

    def field(x):
        rho = np.hypot(x, a)
        r = np.hypot(rho, h)
        theta = np.arctan2(h, rho)
        erh, eph = _cubic(table.regions[0].numpy(), r / 0.02, theta / 0.1745329252)
        return -(x * x * erh - a * a * eph) / (rho * rho) * np.exp(-1j * K * r) / r

    return _integrate(0, -T, T, T, a, order, field, cuts)


def horizontal_reference(plan, g, trial, order):
    """GN 2 ground contribution, including table, Norton and constant image."""
    a = g.radius[0].item()
    h = 2 * g.center[0, 2].item()
    T = g.length[0].item() / 2
    table = plan.sommerfeld.table
    eps = table.epsc
    region = table.regions[2]
    cuts = list(_rims(h, a, (0.5, 0.8), 0.3490658504 + np.array([3, 6]) * 0.1745329252))
    edge = np.sqrt(max(0, 0.95 - h * h))

    def block(d):
        image = _integrate(d, -T, T, T, a, order, lambda x: _dipole_x(x, a, h))
        result = (eps - 1) / (eps + 1) * image
        lo, hi = np.clip([-edge - d, edge - d], -T, T)
        if hi > lo:
            result -= _integrate(d, lo, hi, T, a, order, lambda x: _table_x(region, x, a, h), cuts)
        # Norton is a lumped current at the source center. Its ray and
        # polarization vary along the receiver and are independent of t.
        for left, right in ((-T, lo), (hi, T)):
            if right <= left:
                continue
            x, w = _samples(left + d, right + d, a, order)
            q = K * (x - d)
            f = np.stack((np.ones_like(q), np.sin(q), np.cos(q) - 1))
            moments = 2 * T * np.array([1, 0, np.sinc(K * T / np.pi) - 1])
            value = f @ (w * _norton_x(eps, x, a, h))
            result -= np.outer(value, moments)
        return result

    n = len(g.length)
    lag = np.arange(n)[:, None] - np.arange(n)
    blocks = np.stack([block(2 * T * i) for i in range(1 - n, n)])[lag + n - 1]
    h0 = blocks.transpose(0, 2, 1, 3).reshape(3 * n, 3 * n)
    t = trial.flatten(0, 1).numpy()
    return t.conj().T @ h0 @ t
