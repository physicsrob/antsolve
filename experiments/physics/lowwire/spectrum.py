"""Horizontal tube reflection in Cartesian spectral coordinates.

All distances use the half length as unit. q = k_x L, p = k_y L.
K = k L. Positive frequency phasors exp(+i omega t).
"""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy import special

from ...galerkin import earth_reference as old
from ...galerkin import reference as tube

K, A = old.K, tube.RHO
SCALE = tube.ETA * K / (2 * np.pi**2)
MATERIALS = {"soil": (13, 0.005), "sea": (81, 5), "stress": (80, 5064 / (59.96 * 299.8 / 300))}


def dielectric(name):
    if name == "pec":
        return None
    eps, sigma = MATERIALS[name]
    return eps - 1j * 59.96 * (299.8 / 300) * sigma


@lru_cache(maxsize=16)
def unit(n):
    x, w = special.roots_legendre(n)
    return (1 + x) / 2, w / 2


def panels(n, edges):
    x, w = unit(n)
    left = np.asarray(edges)[:-1, None]
    width = np.diff(edges)[:, None]
    return (left + width * x).ravel(), (width * w).ravel()


def nodes(cutoff, order, step):
    """Grade at K, the soil branch and the narrow grazing TM transition."""
    x, w = unit(order)
    qa, wa = panels(order, [0, 1])
    qb, wb = panels(order, [2, 3, 4, 5, 5.4, 5.55, 5.65, 5.75, 6, 7, 8])
    if step is None:
        qc, wc = panels(order, np.arange(8, cutoff + 1, 8))
    else:
        # Current products have axial bandwidth 2. Blend a denser-than-Nyquist
        # midpoint grid with the Gaussian panels over 64 <= q <= 128.
        if step not in (1, 2) or cutoff < 128:
            raise ValueError("Use a midpoint step of 1 or 2 beyond q = 128")
        coarse, weight = panels(order, np.arange(8, 129, 8))
        regular = np.arange(64 + step / 2, cutoff, step)

        def ramp(r):
            return special.betainc(10, 10, np.clip((r - 64) / 64, 0, 1))

        qc = np.r_[coarse, regular]
        wc = np.r_[weight * (1 - ramp(coarse)), step * ramp(regular)]
        indices = np.argsort(qc)
        qc, wc = qc[indices], wc[indices]
    lower = K - (K - 1) * x[::-1] ** 4
    upper = K + (2 - K) * x**4
    return (
        np.r_[qa, lower, upper, qb, qc],
        np.r_[wa, (4 * (K - 1) * x**3 * w)[::-1], 4 * (2 - K) * x**3 * w, wb, wc],
    )


def _integrate(q, mu, w, h, eps, evanescent):
    """Reaction, log-height derivative and transmitted evanescent power."""
    c = (q[:, None] / K) ** 2 / (1 - mu**2).real
    s = 1 - c
    if eps is None:
        dyad = -s - c * mu**2
        flux = 0
    else:
        v = mu if eps == 1 else np.sqrt(mu**2 + eps - 1)
        rs = (mu - v) / (mu + v)
        rp = (eps * mu - v) / (eps * mu + v)
        dyad = s * rs - c * mu**2 * rp
        if evanescent:
            te = 2 * mu / (mu + v)
            tm = 2 * v / (eps * mu + v)
            flux = s * v.real * abs(te) ** 2 / abs(mu)
            flux += c * abs(mu) ** 3 * (eps / v).real * abs(tm) ** 2
        else:
            flux = 0
    arg = -2j * K * h * mu
    # Multiply the scaled I0 outside the transverse integral.
    decay = 2 * A * np.sqrt(np.maximum(q**2 - K**2, 0))
    weight = w * np.exp(arg + decay[:, None])
    reaction = weight * dyad * (1j if evanescent else 1)
    return np.array([reaction.sum(1), (reaction * arg).sum(1), (weight.real * flux).sum(1) / 4])


def _low(q, h, eps, order):
    """Split explicitly at grazing and around the lossy soil branch."""
    answer = np.empty((3, len(q)), complex)
    x, w = unit(order)
    for radiating in (True, False):
        keep = (q < K) == radiating
        b = np.sqrt(abs(1 - (q[keep] / K) ** 2))[:, None]
        # Break the evanescent axis in |mu|. Integrate dp/|k_z L| as du.
        cuts = [0, 0.02, 0.08, 0.3, 1, 2, 3, 3.3, 3.43, 3.5, 3.65, 4, 5]
        cuts.extend(2.0 ** np.arange(3, np.log2(5 + 42 / (2 * K * h)) + 1))
        if radiating:
            limits = np.arcsinh(cuts / b)
        else:
            limits = np.arccosh(np.maximum(1, cuts / b))
        widths = np.diff(limits)
        u = (limits[:, :-1, None] + widths[..., None] * x).reshape(len(b), -1)
        wu = (widths[..., None] * w).reshape(len(b), -1)
        m = -1j * b * (np.sinh(u) if radiating else np.cosh(u))
        answer[:, keep] = _integrate(q[keep], m, wu, h, eps, True)
        if radiating:
            v, dv = panels(order, [0, 1, 1.45, 1.55, np.pi / 2])
            answer[:, keep] += _integrate(q[keep], b * np.cos(v), dv, h, eps, False)
    return answer


def _high(q, h, eps, order):
    answer = np.empty((3, len(q)), complex)
    for start in range(0, len(q), 2048):
        sl = slice(start, start + 2048)
        b = np.sqrt((q[sl, None] / K) ** 2 - 1)
        # Stop 42 e-folds beyond the start of the transverse integral.
        stop = np.arccosh(1 + 42 / (2 * K * h * b))
        count = int(np.ceil(stop.max() / 1.7))
        x, w = panels(order, np.linspace(0, 1, count + 1))
        mu = -1j * b * np.cosh(x * stop)
        answer[:, sl] = _integrate(q[sl], mu, w * stop, h, eps, True)
    return answer


@dataclass(frozen=True)
class Spectrum:
    q: np.ndarray
    ring: np.ndarray
    axis: np.ndarray
    static: np.ndarray
    dynamic: np.ndarray
    evanescent: np.ndarray


def reflected(h, eps, *, cutoff=4096, order=14, step=None):
    """Complex spectral weights include the axial Gauss rule. Row 1 is d/dlog(h)."""
    if not h > A:
        raise ValueError("positive clearance required")
    if cutoff < 16 or cutoff % 8:
        raise ValueError("cutoff must be a multiple of 8 and at least 16")
    q, w = nodes(cutoff, order, step)
    j = q.searchsorted(8)
    integrated = np.hstack((_low(q[:j], h, eps, order), _high(q[j:], h, eps, order)))
    b = A * np.sqrt(abs(q**2 - K**2))
    d = np.where(q < K, 0, b)
    ring = np.where(q < K, special.j0(b), special.i0e(d))
    common = SCALE * w * integrated
    exact = ring**2 * common
    axis = np.exp(-2 * d) * common[:2]

    # Static charge image along x. The transverse integral is K0(2 h q).
    gamma = 1 if eps is None else (eps - 1) / (eps + 1)
    t = 2 * h * q
    g = 1j * gamma * SCALE * w * (q / K) ** 2 * np.array([special.k0e(t), -t * special.k1e(t)])
    image = np.exp(-t) * g
    circular = np.exp(-2 * (h - A) * q) * special.i0e(A * q) ** 2 * g
    static = axis + circular - image
    dynamic = static + (A**2 / 2) * ((q**2 - K**2) * axis - q**2 * image)
    return Spectrum(q, exact[:2], axis, static, dynamic, exact[2].real)
