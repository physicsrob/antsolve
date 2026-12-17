"""Slow spectral check for a single straight wire in the x-z plane.

Use the plane-wave representation of the reflected electric dyadic, with
a positive-time phasor convention and a nonmagnetic half-space. The direct
field and basis are shared with Plan. No PyNEC data or interpolation tables
enter the calculation. Requires SciPy for Bessel functions and quadrature.
"""

from functools import lru_cache

import numpy as np
from scipy.special import j0, j1, roots_legendre

from .wire import ETA, FIELD_SCALE, K, Plan


@lru_cache(None)
def rule(n):
    return roots_legendre(n)


def panels(n, edges):
    x, w = rule(n)
    left = np.asarray(edges)[:-1, None]
    width = np.diff(edges)[:, None] / 2
    return (left + width * (1 + x)).ravel(), (width * w).ravel()


def spectrum(eps, min_height, max_offset, order, tail):
    # q = k_parallel / k0 and w = kz / k0. The Weyl measure q dq / w
    # becomes dw (0..1 after reversing) and i dt (w=-it, 0..infinity).
    # With exp(+i omega t), negative imaginary kz gives outgoing decay.
    u, wu = panels(order, np.linspace(0, 1, 5))
    stop = tail / (K * min_height)
    # Cluster around the second-medium branch point, then resolve the
    # Bessel oscillations for the largest horizontal separation in the tile.
    edges = [0, 0.25, 0.75, 1.5, 2.5, 3, 3.25, 3.4, 3.45, 3.47, 3.5, 3.6, 3.8, 4.25, 5, 6, 8]
    edges = [e for e in edges if e < stop]
    width = min(order / (2.5 * K * max_offset), 4 / min_height)
    count = max(1, int(np.ceil((stop - edges[-1]) / width)))
    edges.extend(np.linspace(edges[-1], stop, count + 1)[1:])
    t, wt = panels(order, edges)
    w = np.r_[u, -1j * t]
    q2 = np.r_[1 - u**2, 1 + t**2]
    weight = np.r_[wu, 1j * wt]
    if eps is None:
        rs, rp = -1, 1
    else:
        v = np.sqrt(eps - q2 + 0j)
        v = np.where(v.imag > 0, -v, v)
        rs = (w - v) / (w + v)
        rp = (eps * w - v) / (eps * w + v)
    return w, np.sqrt(q2), weight * rs, weight * rp


def projected(dx, height, radius, ux, uz, eps, order=20, tail=44):
    """Projected reflected field per unit normalized segment length.

    Both directions are the same and the test point is displaced along y
    by one radius. For skew directions the omitted cross terms are essential.
    """
    x, z = (np.asarray(v).ravel() for v in np.broadcast_arrays(dx, height))
    if z.min() <= 0 or radius <= 0:
        raise ValueError("Requires positive wire radius and positive height sum")
    if eps is not None and (eps.real != 13 or eps.imag >= 0):
        raise ValueError("Panels were designed for the 13, 5 mS/m benchmark soil")
    out = np.zeros(x.size, complex)
    r = np.hypot(x, radius)
    cos2 = (x * x - radius * radius) / r**2
    # Group comparable source+observer heights so the evanescent truncation
    # cost for a low tip does not apply to every segment pair.
    groups = np.floor(np.log2(z)).astype(int)
    for group in np.unique(groups):
        ind = np.flatnonzero(groups == group)
        w, q, s, p = spectrum(eps, z[ind].min(), r[ind].max(), order, tail)
        weights0 = 0.5 * ux**2 * (s - w * w * p) + uz**2 * q * q * p
        weights2 = 0.5 * ux**2 * (s + w * w * p)
        for i in range(0, len(ind), 128):
            k = ind[i : i + 128]
            arg = K * r[k, None] * q
            jzero = j0(arg)
            jtwo = 2 * j1(arg) / arg - jzero
            phase = np.exp(-1j * K * z[k, None] * w)
            out[k] = np.sum(phase * (weights0 * jzero + cos2[k, None] * weights2 * jtwo), axis=1)
    return (
        (-FIELD_SCALE * K * K)
        * (-1j * K)
        * out.reshape(np.broadcast_shapes(np.shape(dx), np.shape(height)))
    )


def reflected(p, g, *, pec=False, source_nodes=12, order=20, tail=44, radius_scale=1.0):
    if len(p.m.wires) != 1 or p.m.ek or p.m.ground != -1 or p.m.loads or p.m.sources[0][1] < 1:
        raise ValueError("Use a single unloaded free-space wire as the direct term")
    u = g.direction[0]
    if abs(u[1]) > 1e-14 or g.center[:, 2].min() <= abs(u[2]) * g.length[0] / 2:
        raise ValueError("Wire must be parallel to the x-z plane and clear of ground")
    epsr, sigma = p.m.soil
    eps = None if pec else epsr - 1j * (ETA / K) * sigma * g.wavelength
    half = g.length[0] / 2
    nodes, weights = rule(source_nodes)
    s = nodes * half
    integrand = np.array([np.ones_like(s), np.sin(K * s), np.cos(K * s)]) * (weights * half)
    n = p.n
    i, j = np.indices((n, n))
    # Exact shift symmetry in x or equal height sum in z.
    if abs(u[2]) < 1e-14:
        ii, jj = np.arange(n), np.zeros(n, dtype=int)
        i0, j0_ = np.r_[ii, jj[1:]], np.r_[jj, ii[1:]]
        inv = np.where(i >= j, i - j, n - 1 + j - i)
    elif abs(u[0]) < 1e-14:
        i0 = np.minimum(np.arange(2 * n - 1), n - 1)
        j0_ = np.arange(2 * n - 1) - i0
        inv = i + j
    else:
        i0, j0_ = i.ravel(), j.ravel()
        inv = i * n + j
    xi, zi = g.center[i0, 0, None], g.center[i0, 2, None]
    xs, zs = g.center[j0_, 0, None] + u[0] * s, g.center[j0_, 2, None] + u[2] * s
    field = projected(xi - xs, zi + zs, g.radius[0] * radius_scale, u[0], u[2], eps, order, tail)
    ka, kb, kc = ((field @ integrand.T)[inv]).transpose(2, 0, 1)
    return sum(ka[:, idx] * a + kb[:, idx] * b + kc[:, idx] * c for idx, a, b, c in p.basis(g))


def solve(model, *, direct="legacy", **options):
    p = Plan(model, kh=None)
    g = p.geometry()
    basis = p.basis(g)
    matrix = p.assemble(g, basis, order=direct)
    image = reflected(p, g, **options)
    x = np.linalg.solve(matrix + image, p.rhs(g))
    a, _, c = p.currents(g, basis, x)
    current = a + c
    return p.voltage[p.feeds[0]] / current[p.feeds[0]], current, image
