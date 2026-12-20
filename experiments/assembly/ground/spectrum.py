"""Direct angular propagation and transmission for prescribed source transforms.

Use a full azimuthal sum on each panel, without a Bessel dyad or image split.
Only the symmetric horizontal wire can use the quadrant shortcut.
"""

import numpy as np
from scipy.special import i0e, j0, j1, roots_legendre

from .panels import ETA, K, PANELS

LENGTH = 0.25  # half length in metres
RADIUS = 0.001
HEIGHT = 0.003


def _moments(z):
    """Integrals of 1 and s times exp(z*s), s in [0, 1]."""
    small = abs(z) < 0.001
    safe = np.where(small, 1, z)
    diff = np.expm1(z)
    m0 = diff / safe
    m1 = (1 + diff - m0) / safe
    x = z[small]
    m0[small] = 1 + x * (1 / 2 + x * (1 / 6 + x * (1 / 24 + x * (1 / 120 + x / 720))))
    m1[small] = 1 / 2 + x * (1 / 3 + x * (1 / 8 + x * (1 / 30 + x * (1 / 144 + x / 840))))
    return m0, m1


def _panel_modes(mu, u, c, s, outer):
    """TE and TM projections of the downward current transforms.

    Reverse mu to obtain the direct upward transforms in the radiating zone.
    mu has shape (radial, 1) and c, s have shape (azimuth,).
    """
    t, w = roots_legendre(outer)
    t, w = (1 + t) / 2, w / 2

    def exponent(axis):
        return 1j * K * (u * (axis[0] * c + axis[1] * s) - mu * axis[2])

    def triangle(alpha, beta):
        # t along the first axis, inner coordinate in [0,t] on the second.
        m0, m1 = _moments(beta[..., None] * t)
        factor = (w * t) * np.exp(alpha[..., None] * t)
        return (factor * (t - 1) * m0).sum(-1), (factor * t * m1).sum(-1)

    te, tm = [], []
    for origin, a, b in PANELS:
        alpha, beta = exponent(a), exponent(b)
        ax, bx = triangle(alpha, beta)
        by, ay = triangle(beta, alpha)
        phase = np.exp(exponent(origin))
        fa, fb = phase * (ax - ay), phase * (bx - by)
        x, y, z = (fa * i + fb * j for i, j in zip(a, b))
        te.append(-s * x + c * y)
        tm.append(-mu * (c * x + s * y) - u * z)
    return np.stack(te), np.stack(tm)


def _wire_modes(mu, u, c, s):
    """Circular average of the first axial mode. Only a restricted-current control."""
    axial = K * u * c
    q = LENGTH * axial
    profile = np.pi * LENGTH * j1(q) / q  # midpoint azimuths keep q away from zero
    arg = RADIUS * np.sqrt(abs(K**2 - axial**2))
    evanescent = axial > K
    scale = np.where(evanescent, arg, 0)
    ring = np.where(evanescent, i0e(arg), j0(arg))
    current = (profile * ring * np.exp(scale - 1j * K * HEIGHT * mu))[None]
    return -s * current, -mu * c * current


def _grid(order, tail, wire):
    """Separate the two halves at grazing and resolve the soil transition."""
    low = [0, 0.025, 0.10, 0.40, 1]
    if wire:
        span = 2 * LENGTH
        clear = HEIGHT - RADIUS
    else:
        span = 0.05  # exceeds the diameter of the two horizontal projections
        clear = PANELS[:, 0, 2].min()
    stop = tail / (2 * K * clear)
    width = 0.65 * order / (K * span)
    high = [*low, 2, 3, 3.3, 3.4, 3.46, 3.52, 3.7, 4, 6, 10, 16, 24, 40]
    x, w = roots_legendre(order)
    for ev, ends in ((False, low), (True, np.unique([*high, *np.arange(0, stop, width), stop]))):
        intervals = np.diff(ends)[:, None] / 2
        q = (np.asarray(ends[:-1])[:, None] + intervals * (1 + x)).ravel()
        weights = (w * intervals).ravel()
        mu = -1j * q if ev else q
        radial = np.sqrt((1 - mu**2).real)
        # Resolve horizontal translation phase with an even periodic rule.
        for i in range(0, len(mu), 16):
            sl = slice(i, i + 16)
            count = 2 * int(np.ceil(order + 0.8 * K * span * max(radial[sl])))
            if wire:
                count = (count + 3) // 4
            phi = (np.arange(count) + 0.5) * (np.pi / 2 if wire else 2 * np.pi) / count
            yield ev, mu[sl, None], radial[sl, None], weights[sl] / count, np.cos(phi), np.sin(phi)


def _boundary(eps, mu):
    """Fresnel factors and transmitted flux from tangential field admittances."""
    if eps is None:
        return (-1, 1), (0, 0)
    v = mu if eps == 1 else np.sqrt(eps - 1 + mu**2)
    rs = (mu - v) / (mu + v)
    rp = (eps * mu - v) / (eps * mu + v)
    ts = 2 * mu / (mu + v)
    tp = 2 * v / (eps * mu + v)
    ws = v.real * abs(ts) ** 2 / abs(mu)
    wp = (eps / v).real * abs(tp) ** 2 * abs(mu)
    return (rs, rp), (ws, wp)


def spectral(eps, order, tail, outer=24, *, wire=False):
    """Reflected matrix, two displaced differences and independent flux forms."""
    n = 1 if wire else len(PANELS)
    z = np.zeros((5, n, n), complex)
    displacements = np.array([0, 2e-6, -2e-6, 1e-6, -1e-6])
    sky, prop, evan = np.zeros((3, n, n), complex)
    for ev, mu, u, weights, c, s in _grid(order, tail, wire):

        def modes(m):
            if wire:
                return _wire_modes(m, u, c, s)
            return _panel_modes(m, u, c, s, outer)

        down = modes(mu)
        if not ev:
            up = modes(-mu)
        reflect, transmit = _boundary(eps, mu)
        for pol, incoming in enumerate(down):
            if wire:
                # Reversing the horizontal wave vector leaves this transform even.
                tested = incoming if pol == 0 else -incoming
            else:
                # At opposite azimuth TE reverses and p- becomes p+.
                tested = np.roll(incoming, len(c) // 2, axis=-1)
                if pol == 0:
                    tested = -tested
            reflected = reflect[pol] * incoming
            product = np.einsum("ira,jra->rij", tested, reflected)
            moved = np.exp(-2j * K * displacements[:, None] * mu[:, 0])
            z += np.einsum("sr,rij->sij", moved * weights, product) * (1j if ev else 1)

            def flux(field, factor):
                return np.einsum("ira,jra->ij", field.conj(), field * (weights[:, None] * factor))

            if ev:
                evan += flux(incoming, transmit[pol])
            else:
                sky += flux(up[pol] + reflected, 1)
                prop += flux(incoming, transmit[pol])
    scale = ETA * K**2 / (4 * np.pi)
    z *= scale
    return dict(
        reflected=z[0],
        slope=(z[3] - z[4]) / 2e-6,
        coarse_slope=(z[1] - z[2]) / 4e-6,
        sky=sky * (scale / 4),
        prop=prop * (scale / 4),
        evan=evan * (scale / 4),
    )
