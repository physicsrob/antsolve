"""Material Gram matrices for a straight finite tube, m=0 only."""

import numpy as np
from scipy import linalg, sparse, special


# Signed inverse widths. Positive values weight the metal, negative
# values the outer wall. The first profile spans the whole annulus.
POLES = (0, 2, -3, 12, 64, -20)


def section(d, extra, rational, order):
    """Section Grams for F = u - a Σ g_i w'_i and 2πr P_s = Σ (dg_i/d(r/a)) w_i."""
    x, weights = special.roots_legendre(order)
    # Split at t=1/2. Map Gauss points toward *both* boundaries,
    # using the shortest width of the rational profiles.
    if rational:
        log = np.log1p(32)
        t = np.expm1(log * ((1 + x) / 2)) / 64
        weights *= (t + 1 / 64) * log / 2
    else:
        t = (1 + x) / 4
        weights /= 4
    t = np.r_[t, 1 - t]
    r = 1 + (d - 1) * t
    weights = np.tile(weights, 2) * (d - 1) / (2 * np.pi * r)
    eta = t * (r + 1) / (d + 1)
    slope = 2 * r / (d * d - 1)
    g, dg = [eta], [slope]
    for j in range(1, extra + 1):
        if rational:
            p = POLES[j - 1]
            h = 1 + p * t if p >= 0 else 1 - p * (1 - t)
            g.append(t * (1 - t) / h**2)
            dg.append(((1 - 2 * t) / h**2 - 2 * p * t * (1 - t) / h**3) / (d - 1))
        else:
            h, norm = 2 * eta - 1, np.sqrt(2 * j + 1)
            difference = special.eval_legendre(j + 1, h) - special.eval_legendre(j - 1, h)
            g.append(difference / (2 * norm))
            dg.append(slope * norm * special.eval_legendre(j, h))
    radial = np.vstack([np.ones_like(t), -np.array(g)])
    axial = np.array(dg)
    return (radial * weights) @ radial.T, (axial * weights) @ axial.T


def forms(tube):
    """Quadratic axial mass M, scaled derivative D, piecewise linear mass H."""
    if tube.m or tube.curvature.any():
        raise ValueError("m=0 on straight panels only")
    n, h = tube.panels, tube.length
    # Interleave the nodes and bubbles so each panel has three adjacent
    # degrees of freedom. Drop the flux nodes at the two open ends.
    idx = np.arange(n)[:, None] * 2 + np.array([0, 2, 1])
    i, j = np.broadcast_arrays(idx[:, :, None], idx[:, None, :])
    mat = np.array([[1 / 3, 1 / 6, 1 / 3], [1 / 6, 1 / 3, 1 / 3], [1 / 3, 1 / 3, 8 / 15]])
    data = (h[:, None, None] * mat).ravel()
    mass = sparse.coo_matrix((data, (i.ravel(), j.ravel()))).tocsr()[1:-1, 1:-1]
    rows = np.arange(2 * n).reshape(n, 2)[:, [0, 0, 1]]
    values = (tube.a / h)[:, None] * np.array([-1, 1, 4])
    derivative = sparse.coo_matrix((values.ravel(), (rows.ravel(), idx.ravel()))).tocsr()[:, 1:-1]
    return mass, derivative, sparse.diags((h[:, None] * np.array([1, 1 / 3])).ravel())


def _ordered(matrix, panels):
    """Return the symmetric form in u, interior node, bubble order."""
    n = 2 * panels
    idx = np.r_[0:n, n + 1 : 2 * n - 1 : 2, n : 2 * n - 1 : 2]
    return ((matrix + matrix.T) * 0.5)[np.ix_(idx, idx)]


def condensed(tube, b, extra, *, rational=False, order=24):
    """Eliminate all extra profiles using one banded solve per radial mode."""
    R, A = section(b / tube.a, extra, rational, order)
    mass, derivative, H = forms(tube)
    C = derivative.T @ H
    K = C @ derivative
    base = sparse.bmat(
        [[R[0, 0] * H, R[0, 1] * C.T], [R[1, 0] * C, R[1, 1] * K + A[0, 0] * mass]]
    ).toarray()
    if extra:
        # dη/dr is proportional to r. In dr/r it is orthogonal to
        # derivatives of all the zero-trace profiles, so A[0,1:] = 0.
        vals, vecs = linalg.eigh(R[2:, 2:], A[1:, 1:])
        for value, (u, w) in zip(vals, vecs.T @ R[2:, :2], strict=True):
            pencil = (value * K + mass).tocsr()
            band = np.stack([np.pad(pencil.diagonal(-j), (0, j)) for j in range(3)])
            B = sparse.hstack([u * C, w * K], format="csr")
            response = linalg.solveh_banded(band, B.toarray(), lower=True)
            base -= B.T @ response
    return _ordered(base, tube.panels)


def bessel(d, p):
    """Minimized radial energy for F(1)=u and F(d)=u-v, at axial frequency p."""
    y = d * p
    e = np.exp(p - y)
    # Basis functions r K1(pr) and r I1(pr), normalized at r=1,d respectively.
    k = special.kve(1, p)
    i = d * special.ive(1, y)
    q = d * e * special.kve(1, y) / k
    t = e * special.ive(1, p) / i
    coeff = np.array([[1 - t, t], [1 - q, -np.ones_like(t)]]) / (1 - q * t)
    # Outward flux gives the energy by parts. Take the difference before
    # transforming the two columns to avoid cancellation at small p.
    kd = e * special.kve(0, y)
    ia = e * special.ive(0, p)
    form = np.array(
        [
            [(special.kve(0, p) - kd) / k, (special.ive(0, y) - ia) / i],
            [kd / k, -special.ive(0, y) / i],
        ]
    ) / (2 * np.pi * p)
    return np.einsum("ikp,kjp->ijp", form, coeff)


def exact(tube, b):
    """Eliminate arbitrary radial dependence at fixed axial resolution."""
    d = b / tube.a
    mass, derivative, H = forms(tube)
    weight = np.sqrt(H.diagonal())
    L = np.linalg.cholesky(mass.toarray())
    D = derivative.toarray() * weight[:, None]
    U, p, V = linalg.svd(linalg.solve_triangular(L, D.T, lower=True).T)
    # Derivatives of quadratic fluxes span the mean-zero linear space.
    # The remaining mode is constant with no axial flux.
    u, zero = U[:, :-1].T * weight, U[:, -1] * weight
    v = p[:, None] * (V @ L.T)
    C = bessel(d, p)
    aa = (u.T * C[0, 0]) @ u + np.outer(zero, zero) * np.log(d) / (2 * np.pi)
    ab = (u.T * C[0, 1]) @ v
    bb = (v.T * C[1, 1]) @ v
    return _ordered(np.block([[aa, ab], [ab.T, bb]]), tube.panels)
