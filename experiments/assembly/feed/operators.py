"""Three-dimensional surface integral equations restricted to the symmetric mode."""

import numpy as np
from scipy.special import roots_legendre

from .geometry import ETA, GAP, K, RADII, linear, quadratic
from .kernel import rings, rule, source_self


def _pairs(g, start):
    """Partition panel pairs by topology and ratio of panel size to air gap."""
    i, j = np.triu_indices(g.count - start)
    i, j = i + start, j + start
    order = g.resolution.order
    same = i == j
    next_to = (i + 1 == j) & (j != g.collar) & (j != g.collar // 2)
    wrap = (i == g.collar) & (j == g.count - 1)
    yield i[same], j[same], "equal", order
    yield i[next_to], j[next_to], "next", order
    yield i[wrap], j[wrap], "wrap", order
    separate = ~(same | next_to | wrap)
    i, j = i[separate], j[separate]
    chord = g.length[:, None] * g.tangent
    mid = g.start + 0.5 * chord
    delta = abs(mid[i] - mid[j]) - 0.5 * (abs(chord[i]) + abs(chord[j]))
    gap = np.linalg.norm(np.maximum(0, delta), axis=1)
    ratio = np.maximum(g.length[i], g.length[j]) / gap
    accuracy = np.select(
        [ratio < 0.6, ratio < 2, ratio < 4],
        [max(5, order // 3), max(8, order * 2 // 3), order],
        default=order + 6,
    )
    for n in np.unique(accuracy):
        use = accuracy == n
        yield i[use], j[use], "apart", n


def _product(x, y, w):
    return (w[:, None, None] * x[:, :, None] * y[:, None, :]).reshape(len(w), -1)


def _local(a, b, matrix):
    """Project a panel-by-panel tensor onto globally continuous fluxes."""
    m, n, u, v = matrix.shape
    flat = matrix.transpose(0, 2, 1, 3).reshape(m * u, n * v)
    return a.T @ (b.T @ flat.T).T


def surface(g, epsilon=None):
    """Exterior of all surfaces, or homogeneous interior of the collar alone."""
    first = 0 if epsilon is None else g.collar
    eps = 1.0 if epsilon is None else epsilon
    k = K * np.sqrt(eps)
    n = g.count - first
    V = np.empty((n, n, 3, 3), complex)
    S = np.empty((n, n, 2, 2), complex)
    W = np.empty_like(S)
    C = np.empty((n, n, 3, 2), complex)
    for ii, jj, relation, order in _pairs(g, first):
        s, t, w = rule(order, relation)
        q, r = quadratic(s), quadratic(t)
        a, b = linear(s), linear(t)
        vec, div = _product(q, r, w), _product(a, b, w)
        curl, rev = _product(q, b, w), _product(r, a, w)
        batch = max(1, 16384 // len(w))
        for idx in range(0, len(ii), batch):
            i, j = ii[idx : idx + batch], jj[idx : idx + batch]
            x, y = g.points(i, s), g.points(j, t)
            dr, dz = (x - y).transpose(2, 0, 1)
            d2 = (g.length[i, None] * (s - t)) ** 2 if relation == "equal" else dr * dr + dz * dz
            g0, g1, h1, hd = rings(k, x[..., 0], y[..., 0], d2)
            ti, tj = g.tangent[i], g.tangent[j]
            radial, axial = (ti * tj).T
            terms = (radial[:, None] * g1 + axial[:, None] * g0) @ vec
            u, v = i - first, j - first
            V[u, v] = terms.reshape(-1, 3, 3)
            S[u, v] = (g0 @ div).reshape(-1, 2, 2)
            W[u, v] = (g1 @ div).reshape(-1, 2, 2)
            if relation != "equal":
                for field in (V, S, W):
                    field[v, u] = field[u, v].transpose(0, 2, 1)
            # Tangential test of grad G cross phi. The coefficient of h1
            # vanishes on a straight panel, including at the diagonal.
            kg = (ti[:, 1, None] * dr - ti[:, 0, None] * dz) * h1 - ti[:, 1, None] * y[..., 0] * hd
            C[u, v] = (kg @ curl).reshape(-1, 3, 2)
            if relation != "equal":
                back = (tj[:, 0, None] * dz - tj[:, 1, None] * dr) * h1 - tj[:, 1, None] * x[
                    ..., 0
                ] * hd
                C[v, u] = (back @ rev).reshape(-1, 3, 2)

    J, M, D = g.J[3 * first :], g.M[2 * first :], g.D[2 * first :]
    z = 1j * ETA * K * (_local(J, J, V) + eps * _local(M, M, W))
    z -= 1j * ETA / (K * eps) * _local(D, D, S)
    mix = ETA * _local(J, M, C)
    return z + mix - mix.T


def gauss(n):
    x, w = roots_legendre(n)
    return (x + 1) / 2, w / 2


def volume(g):
    """Vector potential and magnetic coupling of each unit current cylinder.

    The scalar contribution is already included in surface() through D.
    """
    z = np.zeros((g.size, g.size), complex)
    n = g.resolution.volume
    x, wx = gauss(n)
    t, wt = gauss(2 * n)
    # A radial conductor has zero dot product with the axial source.
    panels = np.flatnonzero((g.tangent[:, 1] != 0) | (np.arange(g.count) >= g.collar))
    for drive, b in enumerate(RADII):
        label = g.unknowns + drive
        for other, c in enumerate(RADII[: drive + 1]):
            value = 1j * ETA * K * source_self(K, GAP, b, c, 2 * n)
            z[label, g.unknowns + other] = z[g.unknowns + other, label] = value
        rho, axial = (m.ravel() for m in np.meshgrid(b * x, GAP * (t - 0.5), indexing="ij"))
        w = np.outer(2 * x * wx, GAP * wt).ravel()
        J = np.zeros((g.count, 3), complex)
        M = np.zeros((g.count, 2), complex)
        for split in range(0, len(panels), 8):
            i = panels[split : split + 8]
            q = g.points(i, x).reshape(-1, 2)
            dr = rho - q[:, 0, None]
            dz = axial - q[:, 1, None]
            g0, _, h1, hd = rings(K, rho, q[:, 0, None], dr * dr + dz * dz)
            axial_field = (g0 @ w).reshape(len(i), n)
            curl = ((h1 * dr - q[:, 0, None] * hd) @ w).reshape(len(i), n)
            J[i] = (g.tangent[i, 1, None] * axial_field * wx) @ quadratic(x)
            M[i] = (curl * wx) @ linear(x)
        v = 1j * ETA * K * (g.J.T @ J.ravel())
        m = ETA * (g.M.T @ M.ravel())
        z[label, :] += v + m
        z[:, label] += v - m
    return z
