"""Surface currents, far field and net downward flux for both stake models."""

from dataclasses import dataclass
from math import pi

import numpy as np
from scipy.special import j0, j1, roots_legendre

from .cylinder import Axis, RADIUS
from .transmission import ETA, K, SOIL, panel


@dataclass
class Surface:
    z: Axis
    line: np.ndarray
    bottom: float
    top: float
    caps: dict
    span: tuple | None

    @classmethod
    def capped(cls, solution):
        r, z, u = solution.r, solution.z, solution.current
        caps = {
            height: r.sample(u[z.index(height)], 0, RADIUS)
            for height in (solution.bottom, solution.top)
        }
        return cls(z, u[:, r.index(RADIUS)], solution.bottom, solution.top, caps, solution.span)

    @classmethod
    def tube(cls, nodes, current):
        z = Axis([nodes[::2]], nodes[0], nodes[-1], 0)
        return cls(z, current, nodes[0], nodes[-1], {}, None)


def upward(solution, order=48):
    """Total radiated power above air from the surface equivalence currents."""
    z, line, top = solution.z, solution.line, solution.top
    x, w = roots_legendre(order)
    mu = (x[:, None] + 1) / 2
    v = np.sqrt(1 - mu**2)
    soil = np.sqrt(SOIL - v**2)
    rp = (SOIL * mu - soil) / (SOIL * mu + soil)
    tp = 2 * mu / (SOIL * mu + soil)

    # Axial surface current on the side.
    za, wa, ia = z.sample(line, 0, top)
    zb, wb, ib = z.sample(line, solution.bottom, 0)
    field = (
        -v
        * j0(K * RADIUS * v)
        * (
            ((np.exp(1j * K * mu * za) + rp * np.exp(-1j * K * mu * za)) @ (wa * ia))[:, None]
            + tp * (np.exp(1j * K * soil * zb) @ (wb * ib))[:, None]
        )
    )

    # Radial electric currents on the top and bottom caps.
    def cap(height):
        radius, weights, current = solution.caps[height]
        return 1j * (j1(K * v * radius) @ (weights * current))[:, None]

    if solution.caps:
        field -= cap(top) * mu * (np.exp(1j * K * mu * top) - rp * np.exp(-1j * K * mu * top))
        field += cap(solution.bottom) * tp * soil * np.exp(1j * K * soil * solution.bottom)
        # Equivalent magnetic current on the driven part of the cylinder.
        span = solution.span
        mid, width = sum(span) / 2, span[1] - span[0]
        feed = np.sinc(K * mu * width / (2 * pi)) * (
            np.exp(1j * K * mu * mid) + rp * np.exp(-1j * K * mu * mid)
        )
        field -= 2j * pi * RADIUS / ETA * j1(K * RADIUS * v) * feed
    far = -1j * ETA * K / (4 * pi) * field.ravel()
    return pi / ETA * (w / 2 @ abs(far) ** 2)


def moments(p):
    """Integrate 1,t,t² times exp(−pt) from zero to one without cancellation."""
    small = abs(p) < 0.5
    x = np.where(small, 1, p)
    decay = np.exp(-x)
    a = -np.expm1(-x) / x
    b = (a - decay) / x
    c = (2 * b - decay) / x
    v = p[small]
    term = np.ones_like(v)
    s0, s1, s2 = term.copy(), term / 2, term / 3
    for n in range(1, 16):
        term = term * (-v / n)
        s0 += term / (n + 1)
        s1 += term / (n + 2)
        s2 += term / (n + 3)
    a[small], b[small], c[small] = s0, s1, s2
    return a, b, c


def incident(solution, u, mu, soil):
    """TM amplitudes arriving at the interface from the two sides."""
    z, line, top = solution.z, solution.line, solution.top

    def side(w, below):
        active = (z.center > solution.bottom) & (z.center < top) & ((z.center < 0) == below)
        ids = z.id[active]
        if below:
            ids = ids[:, ::-1]
        h = z.h[active]
        x = abs(z.x[ids[:, 0]])
        start, mid, end = line[ids].T
        decay = 1j * K * w[:, None]
        a, b, c = moments(decay * h)
        local = a * start + b * (-3 * start + 4 * mid - end) + c * (2 * start - 4 * mid + 2 * end)
        return -u * j0(K * RADIUS * u) * ((local * np.exp(-decay * x)) @ h)

    def cap(w, height):
        radius, weights, values = solution.caps[height]
        radial = j1(K * u[:, None] * radius) @ (weights * values)
        return 1j * w * radial * np.exp(-1j * K * w * abs(height))

    if not solution.caps:
        return side(mu, False), side(soil, True)
    span = solution.span
    width = span[1] - span[0]
    feed = np.exp(-1j * K * mu * span[0]) * moments(1j * K * mu * width)[0]
    above = side(mu, False) + cap(mu, top) - 2j * pi * RADIUS / ETA * j1(K * u * RADIUS) * feed
    below = side(soil, True) + cap(soil, solution.bottom)
    return above, below


def spectral_nodes(order, periods):
    """Real Weyl path with panels resolving individual high-u Bessel periods."""
    mu, wt = panel(order, [0, 0.1, 0.5, 1])
    scale = pi / (K * RADIUS)
    edges = np.r_[
        0,
        0.025,
        0.1,
        0.3,
        0.75,
        1.5,
        3,
        6,
        12,
        24,
        48,
        96,
        192,
        384,
        768,
        scale * np.arange(1, periods + 1),
    ]
    x, wx = panel(order, edges)
    u = np.r_[np.sqrt(1 - mu**2), np.hypot(1, x)]
    weight = np.r_[mu * wt, x * wx]
    mu = np.r_[mu, -1j * x]
    return u, mu, weight, np.hypot(1, edges[-1])


def whole_plane(solution, order=16, periods=128, *, buried=True):
    """Hankel Parseval integral for the net downward power crossing z=0."""
    u, mu, weight, cutoff = spectral_nodes(order, periods)
    v = np.sqrt(SOIL - u**2)
    denom = SOIL * mu + v
    above, below = incident(solution, u, mu, v)
    if not buried:
        below = 0
    e = 2 * (v * above - mu * below) / denom
    h = 2 * (SOIL * above + below) / denom
    integrand = ETA * K**2 / (16 * pi) * weight * np.real(e * h.conj())
    if not buried:
        return integrand.sum(), 0.0
    # Leading large-u tail. The finite current is continuous at the join.
    line, axis = solution.line, solution.z
    a, b = axis.normal(line, 0, 1), axis.normal(line, 0, -1)
    slope = (a + b) / (1 + SOIL)
    c = ETA / (4 * pi * K) * np.imag(slope * np.conj(line[axis.index(0)]))
    phase = K * RADIUS * cutoff
    tail = c / (pi * phase) * (1 + np.cos(2 * phase) / (2 * phase))
    return integrand.sum() + tail, tail
