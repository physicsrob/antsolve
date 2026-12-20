"""First material variation in two three-dimensional rectangular test volumes."""

import numpy as np

from .geometry import ETA, GAP, K, RADII
from .kernel import rings
from .operators import gauss
from .solve import sampled


ARM = (-75.0, 25.0, 155.0, 80.0)
GAP_NEIGHBOR = (-1.28, 0.0, 0.0, 0.4)


def fields(g, air, rho, z, order):
    """Electric field in V/mm from weak surface charges and actual gap current."""
    p, J, _, D, _ = sampled(g, air.currents, order)
    n = g.collar
    r, s = p[:n].reshape(-1, 2).T
    m = len(RADII)
    jr, jz = ((J[:n] * g.tangent[:n, d, None, None]).reshape(-1, m) for d in (0, 1))
    div = D[:n].reshape(-1, m)
    u, w = gauss(order)
    t, h = gauss(2 * order)
    src_r = np.repeat(u, len(t))
    src_z = np.tile(GAP * (t - 0.5), len(u))
    weights = np.outer(2 * u * w, GAP * h).ravel()
    answer = np.empty((len(rho), m, 2), complex)
    for i in range(0, len(rho), 16):
        row = slice(i, i + 16)
        x, y = rho[row, None], z[row, None]
        dr, dz = x - r, y - s
        g0, g1, h1, hd = rings(K, x, r, dr * dr + dz * dz)
        radial = K * K * (g1 @ jr) + (dr * h1 + x * hd) @ div
        axial = K * K * (g0 @ jz) + (dz * (h1 + hd)) @ div
        for q, b in enumerate(RADII):
            d2 = (x - b * src_r) ** 2 + (y - src_z) ** 2
            g0 = rings(K, x, b * src_r, d2)[0]
            axial[:, q] += K * K * (g0 @ weights)
        answer[row] = -1j * ETA / K * np.stack((radial, axial), axis=2)
    return answer


def slopes(g, air, cube, order, sample_order):
    """Admittance derivative in S and its x slope in S/m at air contrast."""
    cx, cy, cz, width = cube
    u, w = gauss(order)
    x = np.r_[cx - width / 2, cx + width * (u - 0.5), cx + width / 2]
    y, z = cy + width * (u - 0.5), cz + width * (u - 0.5)
    wy, wz = w, w
    # Reflect the integrand only when the cube itself is symmetric.
    if cy == 0 and order % 2 == 0:
        y, wy = y[order // 2 :], 2 * w[order // 2 :]
    if cz == 0 and order % 2 == 0:
        z, wz = z[order // 2 :], 2 * w[order // 2 :]
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    E = fields(g, air, np.hypot(X, Y).ravel(), Z.ravel(), sample_order)
    # Reciprocity uses a bilinear dot product. Never take abs(E)**2 here.
    f = np.sum(E**2, axis=-1).reshape(*X.shape, len(RADII))
    faces = width**2 * np.einsum("ijkp,j,k->ip", f, wy, wz)
    scale = 1j * K / (ETA * air.impedance.diagonal() ** 2)
    return scale * width * (w @ faces[1:-1]), scale * 1000 * (faces[-1] - faces[0])
