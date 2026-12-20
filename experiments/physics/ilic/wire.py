"""Couple the spectral open PEC shell to rectangular elements in SI."""

import numpy as np
from scipy.special import hankel2, j0, i0e, k0e, k1e, roots_legendre, spherical_jn

from ...galerkin import reference as tube
from ..cube.reference import Dipole, _operator, _ring, _spectral_rule


def geometry(mhz):
    return Dipole(0.5, 0.0005, 0.01, mhz * 1e6)


def arm_transform(q, degree):
    """Fourier transforms of (1-|u|)P_n(2|u|-1) on u in [-1,1]."""
    n = np.arange(degree)
    s = q[:, None] / 2
    shifted = (1j**n) * np.exp(1j * s)
    f = spherical_jn(n, s) + 1j * spherical_jn(n, s, derivative=True)
    return (shifted * f).real


def point_matrix(dipole, degree, cutoff):
    length = dipole.half_length_m
    kappa, rho = dipole.k * length, dipole.radius_m / length
    q, weights = _spectral_rule(kappa, cutoff, 12)
    split = q.searchsorted(kappa)
    x = rho * np.sqrt(kappa**2 - q[:split] ** 2)
    g = np.r_[-0.25j * j0(x) * hankel2(0, x), tube._evanescent(kappa, q[split:], rho)]
    b = arm_transform(q, degree)
    matrix = b.T @ ((weights * g * (kappa**2 - q**2))[:, None] * b)
    n = np.arange(degree)
    edge = -np.ones(degree)
    center = -(1 + n * (n + 1)) * (-1.0) ** n
    # Analytic nonoscillatory tail. F_n is asymptotic to
    # 2 [edge_n cos(q) - center_n] / q², with g ~ 1/(4 pi rho q).
    matrix -= (np.outer(center, center) + np.outer(edge, edge) / 2) / (2 * np.pi * rho * cutoff**2)
    return 1j * tube.ETA / (np.pi * kappa) * matrix


def polynomial(modes, degree):
    """Express even piecewise degree-p currents, zero at the tips, in tube modes."""
    theta, w = roots_legendre(2 * modes)
    theta = (theta + 1) * (np.pi / 4)
    u = np.sin(theta)
    # On each arm I = (1-u) P_n(2u-1), u = |z|/L, n = 0,...,p-1.
    basis = (1 - u)[:, None] * np.polynomial.legendre.legvander(2 * u - 1, degree - 1)
    # cos(n theta) with odd positive n has squared norm pi/4 on [0,pi/2].
    return np.cos(np.outer(tube.orders(modes), theta)) @ (w[:, None] * basis)


def antenna(dipole, modes=256, degree=None, cutoff=8192):
    """Return the open-tube impedance matrix, mode expansion and unit drive."""
    length = dipole.half_length_m
    w = _operator(dipole.k * length, dipole.radius_m / length, modes, cutoff)
    if degree is None:
        return (
            w,
            np.eye(modes),
            tube.excitation(modes, fraction=dipole.drive_width_m / (2 * length)),
        )
    p = polynomial(modes, degree)
    return p.T @ w @ p, p, (-1.0) ** np.arange(degree)


def phase(edges, q, linear=True):
    """Inner products of exp(j q z) with normalized Legendre functions."""
    h = np.diff(edges)
    midpoint = edges[:-1] + 0.5 * h
    delta = np.outer(0.5 * h, q)
    scale = np.sqrt(h[:, None]) * np.exp(1j * np.outer(midpoint, q))
    result = scale * np.sinc(delta / np.pi)
    if linear:
        slope = scale * (1j * np.sqrt(3)) * spherical_jn(1, abs(delta)) * np.sign(delta)
        return np.stack((result, slope), 1).reshape(-1, len(q))
    return result


def _interval(edges, nodes, weights, linear):
    h = np.diff(edges)
    u = edges[:-1, None] + h[:, None] * ((1 + nodes) / 2)
    w = np.sqrt(h[:, None, None]) * weights / 2
    if linear:
        w = np.concatenate((w, np.sqrt(3) * nodes * w), axis=1)
    return u, w


def coupling(dipole, grid, modes, *, point=False, order=10, tail=27, spectral_order=12):
    """Inner products of modal E with normalized volume basis on the four images."""
    length = dipole.half_length_m
    kappa, rho = dipole.k * length, dipole.radius_m / length
    x, y, z = grid.x / length, grid.y / length, grid.z / length
    if x[0] <= rho or modes < 1:
        raise ValueError("wire coupling requires a positive clearance and at least one mode")
    cutoff = 8 * int(np.ceil((kappa + tail / (x[0] - rho)) / 8))
    q, weights = _spectral_rule(kappa, cutoff, spectral_order)
    if point:
        b = arm_transform(q, modes) * (weights / np.pi)[:, None]
    else:
        b = tube.odd_bessels(modes, q).T * tube.orders(modes) * (weights / q)[:, None]
    s, w = roots_legendre(order)
    xx, wx = _interval(x, s, w, grid.linear)
    yy, wy = _interval(y, s, w, grid.linear)
    ii, jj = np.indices((len(xx), len(yy))).reshape(2, -1)
    r = np.hypot(xx[ii, :, None], yy[jj, None, :])
    size = wx.shape[1]
    offsets = np.arange(size)
    axial = phase(z, q, grid.linear)
    total = np.zeros((3,) + grid.shape + (modes,), complex)
    for start in range(0, len(q), 64):
        block = slice(start, start + 64)
        nodes = q[block]
        t = np.sqrt(abs(nodes**2 - kappa**2))
        active = (r[:, 0, 0] - rho) * t.min() < tail
        if not active.any():
            break
        a, d = ii[active], jj[active]
        radius = r[active]
        if nodes[0] < kappa:
            g, deriv = _ring(kappa, rho, radius.ravel(), nodes)
        else:
            # The evanescent branch is real.
            v = radius.reshape(-1, 1) * t
            scale = i0e(rho * t) * np.exp(rho * t - v) / (2 * np.pi)
            g, deriv = scale * k0e(v), -t * scale * k1e(v)
        deriv = (deriv * (-nodes)).reshape(radius.shape + (-1,)) / radius[..., None]
        g = (g * (kappa**2 - nodes**2)).reshape(radius.shape + (-1,))
        row = size * a[:, None, None] + offsets[:, None]
        col = size * d[:, None, None] + offsets[None, :]
        for i in range(3):
            field = (
                deriv * xx[a, :, None, None]
                if i == 0
                else deriv * yy[d, None, :, None] if i == 1 else g
            )
            along = axial.imag if i < 2 else axial.real
            vals = np.einsum("abcq,apb,asc->apsq", field, wx[a], wy[d], optimize=True)
            product = (along[:, block, None] * b[block]).transpose(1, 0, 2).reshape(len(nodes), -1)
            total[i, row, col] += (vals @ product).reshape(
                vals.shape[:-1] + (grid.shape[-1], modes)
            )
    return total * (-2j * tube.ETA * np.sqrt(length) / kappa)
