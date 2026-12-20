"""Image-subtracted reflected electric reaction for two point current moments.

Use exp(+i ωt), lengths in air radians a=k(z+z'), b=kρ, and divide
the reaction per pair of current moments by η k²/(4π). Return rr, φφ,
zz and rz components in the horizontal separation frame; zr = -rz.
The row axis is value, ∂a and ∂b. No wire radius or contact model enters.
"""

from functools import lru_cache

import numpy as np
from scipy import special as sp


@lru_cache(maxsize=32)
def _gauss(order):
    t, w = sp.roots_legendre(order)
    return (1 + t) / 2, w / 2


def _coeff(s, t, z, p):
    """Combine the two tangential components for J0,J2,J0,J1 integration."""
    return np.stack([(s + t) / 2, (s - t) / 2, z, p], axis=-1)


def _spectrum(mu, u, eps, material):
    """Air/ground propagating or evanescent response minus γ times the PEC dyad."""
    gamma = (eps - 1) / (eps + 1)
    v = np.sqrt((eps.real - 1 + mu**2).real - 1j * abs(eps.imag))
    v = v.real - 1j * np.abs(v.imag)
    s = (1 - eps) / (mu + v) ** 2 + gamma
    p = 2 * eps * (1 - eps) / ((eps + 1) * (mu + v) * (eps * mu + v))
    if material:
        dv = 0.5 / v
        s = -mu / (v * (mu + v) ** 2) + 2 / (eps + 1) ** 2
        p *= 1 / eps + 1 / (eps - 1) - (1 / (eps + 1) + dv / (mu + v) + (mu + dv) / (eps * mu + v))
    return _coeff(s, -(mu**2) * p, u**2 * p, 1j * mu * u * p)


def coefficients(eps, material=False):
    """Constant and inverse-square terms in horizontal wavenumber u, including du."""
    gamma = (eps - 1) / (eps + 1)
    c = eps * (eps - 1) / (eps + 1) ** 2
    d = c * ((eps + 1) / 4 + eps / (eps + 1))
    e = (eps - 1) / 4
    if material:
        gamma = 2 / (eps + 1) ** 2
        dc = (3 * eps - 1) / (eps + 1) ** 3
        d = dc * ((eps + 1) / 4 + eps / (eps + 1)) + c * (1 / 4 + 1 / (eps + 1) ** 2)
        c, e = dc, 0.25
    g0 = _coeff(gamma, c, c, c)
    return g0, g0 / 2 + _coeff(e, d - c, d, d - c / 2)


def _primitives(a, b):
    """Laplace transforms of J0,J2,J0,J1 and their first two a-primitives.

    Also return derivatives with respect to b, regular along b = 0.
    """
    r = np.hypot(a, b)
    q = b / (a + r)
    qb = a / (r * (a + r))
    log = np.log(a + r)
    sq = q**2
    v = np.stack([np.ones_like(q), sq, np.ones_like(q), q], -1)
    vb = np.stack([0 * qb, 2 * q * qb, 0 * qb, qb], -1)
    f = v / r[..., None]
    fa = -f * (np.array([0, 2, 0, 1]) + (a / r)[..., None]) / r[..., None]
    fb = vb / r[..., None] - f * (b / r**2)[..., None]
    p = np.stack([log, -sq / 2, log, -q], -1)
    pb = np.stack([q / r, -q * qb, q / r, -qb], -1)
    w = (-log + sq / 2) / 2
    t = (q + q**3 / 3) / 4
    z = np.stack([a * log - r, b * t, a * log - r, b * w], -1)
    zb = np.stack([-q, t + b * (1 + sq) * qb / 4, -q, w + b * (q * qb - q / r) / 2], -1)
    return np.stack([f, fa, fb], -2), np.stack([p, f, pb], -2), np.stack([z, p, zb], -2)


def _restore(a, b, g0, g2, scale):
    """Exact integral of the second subtraction on 0 ≤ u < ∞."""
    f, p0, q0 = _primitives(a, b)
    _, p1, q1 = _primitives(a + scale, b)
    _, _, q2 = _primitives(a + 2 * scale, b)
    h, hh = p1 - p0, q2 - 2 * q1 + q0
    x = a[..., None, None]
    ans = g0 * (f + x * h / 2) + (g2 + x**2 * g0 / 8) * hh
    ans[..., 1, :] += g0 * (h[..., 0, :] / 2 + x[..., 0, :] * hh[..., 0, :] / 4)
    return ans


def _pack(raw):
    """J0,J2,J0,J1 coefficients become radial-frame components."""
    rr, tt, zz, rz = np.moveaxis(raw, -1, 0)
    return np.stack([rr + tt, rr - tt, zz, rz], axis=-1)


def _contrast(a, u, g0, g2, scale):
    h = -np.expm1(-scale * u) / u
    h = h[..., None]
    au = a[:, None, None]
    e = np.exp(-au * u[..., None])
    val = e * (g0 + au * g0 * h / 2 + (g2 + au**2 * g0 / 8) * h**2)
    da = e * g0 * (h / 2 + au * h**2 / 4) - u[..., None] * val
    return val, da


def _integrate(b, u, values, slopes, weights):
    """Integrate Jm and its exact radial derivative with stable small arguments."""
    v = b[:, None] * u
    j0, j1 = sp.j0(v), sp.j1(v)
    small = v < 0.07
    denom = np.where(small, 1, v)
    j2 = 2 * j1 / denom - j0
    v2 = v[small] ** 2
    j2[small] = v2 * (1 / 8 + v2 * (-1 / 96 + v2 * (1 / 3072 - v2 / 184320)))
    j1p = (j0 - j2) / 2
    j2p = j1 - 2 * j2 / denom
    j2p[small] = v[small] * (1 / 4 + v2 * (-1 / 24 + v2 * (1 / 512 - v2 / 23040)))
    basis = np.stack([j0, j2, j0, j1], axis=-1)
    deriv = np.stack([-j1, j2p, -j1, j1p], axis=-1)
    return np.stack(
        [
            np.einsum("pqj,pqj,q->pj", basis, values, weights),
            np.einsum("pqj,pqj,q->pj", basis, slopes, weights),
            np.einsum("pqj,pqj,q->pj", deriv, values, weights * u),
        ],
        axis=1,
    )


def _nodes(ends, order, branch=None):
    pts, wts = [], []
    t, w = _gauss(order)
    for lo, hi in zip(ends[:-1], ends[1:]):
        if lo == branch or hi == branch:
            pts.append(branch + (hi + lo - 2 * branch) * t**2)
            wts.append((hi - lo) * (2 * t * w))
        else:
            pts.append(lo + (hi - lo) * t)
            wts.append((hi - lo) * w)
    return np.concatenate(pts), np.concatenate(wts)


def _grid(eps, order, cutoff, span, taper):
    """Separate the grazing and soil transitions. Limit phase advance per panel."""
    xmax = np.sqrt(cutoff**2 - 1)
    branch = np.sqrt(eps.real - 1)
    if xmax <= branch or cutoff < 4:
        raise ValueError("cutoff must be ≥4 and include the soil branch")
    low = [0.0, 0.02, 0.1, 0.5, 1.0]
    width = 0.65 * order / max(1 / cutoff, span)
    prop = np.unique(low + list(np.arange(width, 1, width)))
    high = sorted(set(low + [branch, xmax] + list(2.0 ** np.arange(1, np.log2(xmax)))))
    # The derivative in ε contains 1 / sqrt(ε-1-x²). Small nonzero
    # losses round the root in an interval narrower than the first cell.
    if 0 < abs(eps.imag) < 0.1 * branch**2:
        delta = abs(eps.imag) / (2 * branch)
        while delta < min(1, branch):
            high.extend([branch - delta, min(xmax, branch + delta)])
            delta *= 8
        high = sorted(set(high))
    if taper:
        high = sorted(set(high + [np.sqrt((cutoff / 2) ** 2 - 1)]))
    ends = [0.0]
    for lo, hi in zip(high[:-1], high[1:]):
        count = max(1, int(np.ceil((hi - lo) / width)))
        ends.extend(np.linspace(lo, hi, count + 1)[1:])
    x, wx = _nodes(ends, order, branch)
    if taper:
        wx *= sp.betainc(taper, taper, np.clip(2 - 2 * np.hypot(1, x) / cutoff, 0, 1))
    return _nodes(prop, order), (x, wx)


def residual(a, b, eps, *, cutoff=128, order=18, scale=1.0, span=None, taper=0, material=False):
    """Residual after the scaled exact PEC image or its ε derivative.

    scale=None omits the second subtraction. taper>0 damps the residual
    from half the cutoff to the cutoff via a regularized beta function.
    """
    a, b = np.broadcast_arrays(np.asarray(a, float), np.asarray(b, float))
    if eps.real < 1 or eps.imag > 0 or np.any(a < 0) or np.any(b < 0) or np.any(a + b == 0):
        raise ValueError("Require passive ε with real part ≥ 1 and distinct image points")
    if eps == 1:
        if material:
            raise ValueError("the matched-medium material derivative needs a different contour")
        return np.zeros(a.shape + (3, 4), complex)
    if span is None:
        span = b.max()
    (mu, wm), (x, wx) = _grid(eps, order, cutoff, span, taper)
    v, u = np.sqrt(1 - mu**2), np.hypot(1, x)
    prop = _spectrum(mu, v, eps, material)
    evan = _spectrum(-1j * x, u, eps, material)
    g0, g2 = coefficients(eps, material)
    out = np.zeros((a.size, 3, 4), complex)
    chunk = max(1, 90000 // len(x))
    for start in range(0, a.size, chunk):
        sl = slice(start, start + chunk)
        h, rho = a.ravel()[sl], b.ravel()[sl]
        f = prop * np.exp(-1j * h[:, None] * mu)[..., None]
        result = _integrate(rho, v, f, f * (-1j * mu[:, None]), wm)
        y = evan * np.exp(-h[:, None] * x)[..., None]
        ya = -x[:, None] * y
        if scale is not None:
            # dμ_ev = i dx and dx = u/x du.
            s, sa = _contrast(h, u, g0, g2, scale)
            y -= s * (x / u)[:, None]
            ya -= sa * (x / u)[:, None]
            m, ma = _contrast(h, mu, g0, g2, scale)
            result += 1j * (_restore(h, rho, g0, g2, scale) - _integrate(rho, mu, m, ma, wm))
        out[sl] = _pack(result + 1j * _integrate(rho, u, y, ya, wx))
    return out.reshape(a.shape + (3, 4))


def image(a, b):
    """Exact PEC image in the same normalization including both spatial derivatives."""
    a, b = np.broadcast_arrays(np.asarray(a, float), np.asarray(b, float))
    r = np.hypot(a, b)
    z = a / r
    x = b / r
    g = 1j * np.exp(-1j * r) / r
    f = g * (1 - 1j / r - 1 / r**2)
    t = g * (3 / r**2 + 3j / r - 1)
    fp = (-1j - 1 / r) * f + g * (1j / r**2 + 2 / r**3)
    tp = (-1j - 1 / r) * t - g * (3j / r**2 + 6 / r**3)

    def diagonal(d, df, dt):
        return np.stack([-df - dt * x**2, -df, df + dt * z**2, dt * x * z], -1) + d

    unit = np.stack([-2 * x * z, np.zeros_like(x), -2 * x * z, z**2 - x**2], -1)
    h = (t / r)[..., None] * unit
    return np.stack(
        [
            diagonal(0, f, t),
            diagonal(-x[..., None] * h, z * fp, z * tp),
            diagonal(z[..., None] * h, x * fp, x * tp),
        ],
        axis=-2,
    )
