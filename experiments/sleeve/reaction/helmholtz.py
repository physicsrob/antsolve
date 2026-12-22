"""Vector potential of prescribed axial and radial currents in free space."""

from math import pi

import numpy as np
from scipy import sparse, special

from antsolve.solvers._conventions import ETA
from antsolve.solvers.axial._meridian import _basis
from antsolve.solvers.joint._polarization import _POLES


class Axis:
    """Line elements from the origin through the source and a cubic absorber."""

    def __init__(self, edges, first, p, wave, spacing, step, radial):
        start = edges[-1] + 0.5 * wave
        width = 0.6 * wave
        cells = list(edges)
        while cells[-1] + 1.35 * step < start:
            cells.append(cells[-1] + step)
            step = min(1.6 * step, wave / spacing)
        edges_all = np.r_[cells, start + np.linspace(0, width, spacing + 1)]
        u, w, v, d = _basis(p, 10)
        h = np.diff(edges_all)[:, None]
        x = edges_all[:-1, None] + h * u
        t = np.maximum(x - start, 0) / width
        jac = h * (1 - 6j * t**2)
        radius = x - 2j * width * t**3 if radial else 1
        ids = p * np.arange(len(h))[:, None] + np.arange(p + 1)
        n = ids[-1, -1] + 1
        row, col = np.broadcast_arrays(ids[:, :, None], ids[:, None, :])

        def form(b, weight):
            entries = (b.T * weight[:, None, :]) @ b
            return sparse.coo_matrix(
                (entries.ravel(), (row.ravel(), col.ravel())), shape=(n, n)
            ).tocsr()

        self.stiff = form(d, w * radius / jac)
        self.mass = form(v, w * radius * jac)
        if radial:
            self.hoop = form(v, w * jac / radius)
        section = slice(first, len(edges) - 1)
        self.points = x[section].ravel()
        self.weight = (h[section] * w).ravel()
        self.t = u
        pos = np.arange(self.points.size).reshape(-1, len(u))
        i, j = np.broadcast_arrays(ids[section, :, None], pos[:, None, :])
        coeff = np.tile(v.T, (len(pos), 1, 1)) * self.weight.reshape(-1, 1, len(u))
        self.load = sparse.coo_matrix(
            (coeff.ravel(), (i.ravel(), j.ravel())), shape=(n, self.points.size)
        ).tocsr()
        self.first = first * p


def green(r, z, k, order, sources):
    """Cosine and outgoing sine reactions, extended by even or odd reflection."""
    kr = r.stiff if order == 0 else r.stiff + r.hoop
    mat = sparse.kron(kr, z.mass, format="csr") + sparse.kron(
        r.mass, z.stiff - k**2 * z.mass, format="csr"
    )
    # A radial vector is first harmonic in angle and odd in z.
    keep = np.arange(mat.shape[0]).reshape(r.mass.shape[0], z.mass.shape[0])[order:, order:].ravel()
    free = mat[keep][:, keep].tocsc()
    src = np.stack([f.ravel()[keep] for f in sources], axis=1)
    rhs = np.column_stack((src.real, src.imag)).astype(complex)
    sol = sparse.linalg.spsolve(free, rhs, permc_spec="MMD_AT_PLUS_A")
    residual = np.linalg.norm(free @ sol - rhs) / np.linalg.norm(rhs)
    if not residual < 1e-4:
        raise ArithmeticError(f"unresolved vector potential residual {residual:.5g}")
    form = rhs.T @ sol / pi

    def combine(a):
        n = src.shape[1]
        return a[:n, :n] - a[n:, n:] + 1j * (a[:n, n:] + a[n:, :n])

    return combine(form.real), combine(-form.imag)


def local_radial(r, gr, z, fr):
    """Infinite-cylinder vector kernel on the actual radial current.

    For s<r the kernel is s/(4πr). Integrate s times each radial
    shape from a to the current quadrature point, cell by cell.
    """
    t = r.t
    basis = np.polynomial.legendre
    vand = basis.legvander(2 * t - 1, len(t) - 1)
    primitive = basis.legint(np.eye(len(t)), lbnd=-1, axis=0)
    partial = basis.legvander(2 * t - 1, len(t)) @ primitive @ np.linalg.inv(vand) / 2
    cells = (r.points[:, None] * gr).reshape(-1, len(t), gr.shape[1])
    weights = r.weight.reshape(-1, len(t))
    totals = np.einsum("ij,ijk->ik", weights, cells)
    previous = np.cumsum(totals, axis=0) - totals
    inside = previous[:, None, :] + weights.sum(axis=1)[:, None, None] * (partial @ cells)
    half = (gr.T * (r.weight / r.points)) @ inside.reshape(gr.shape) / (4 * pi)
    gram = half + half.T

    def integrated(n):
        return 2 * np.sum(z.weight[:, None] * fr[:, :n] * (fr[:, :n] @ gram[:n, :n]))

    return integrated(2), integrated(len(gram))


def evaluate(c, degree=2, radial=6, spacing=14):
    wave = 2 * pi / c.k
    t = np.expm1(np.linspace(0, np.log(33), radial + 1)) / 64
    wall = c.a + (c.b - c.a) * np.r_[t, 1 - t[-2::-1]]
    wall[[0, -1]] = (c.a, c.b)
    r = Axis(np.r_[np.linspace(0, c.a, 4)[:-1], wall], 3, degree, wave, spacing, c.a, True)
    z = Axis(np.r_[0, np.cumsum(c.length)], 0, degree, wave, spacing, c.a, False)
    # Evaluate k 2πr P at the material quadrature, separating radial and axial factors.
    x = r.points / c.a
    d = c.b / c.a
    t = (x - 1) / (d - 1)
    poles = np.asarray(_POLES)
    h = 1 + t[:, None] * poles - np.minimum(poles, 0)
    g = (t * (1 - t))[:, None] / h**2
    slope = ((1 - 2 * t)[:, None] / h**2 - 2 * poles * g / h) / (d - 1)
    gr = np.column_stack((np.ones_like(x), -(x**2 - 1) / (d**2 - 1), -g))
    gz = np.column_stack((2 * x / (d**2 - 1), slope))
    tr, ax = zip(*(c.profiles(u) for u in z.t), strict=True)
    fr, fz = (np.stack(v, axis=1).reshape(len(z.points), -1) for v in (tr, ax))
    hat = np.array([1 - z.t, z.t, 4 * z.t * (1 - z.t)])
    j, w = ((values @ hat).ravel() for values in (c.metal, c.projected))
    # Source arrays are integrated in dr dz with 2πr already included.
    source = []
    for line in (j, w):
        b = np.zeros((r.mass.shape[0], z.mass.shape[0]), dtype=complex)
        b[r.first] = z.load @ line
        source.append(b)
    source.append((r.load @ gz) @ (z.load @ fz).T)
    normal = (r.load @ gr) @ (z.load @ fr).T
    axial, sin_z = green(r, z, c.k, 0, source)
    radial, sin_r = green(r, z, c.k, 1, [normal])
    # Split profile and infinite-line approximations on identical currents.
    log_drop = (np.log(x) * r.weight) @ gz / (2 * pi)
    exact_local = 4 * (j * z.weight) @ (fz @ log_drop)
    two, all_profiles = local_radial(r, gr, z, fr)
    np.testing.assert_allclose(two, c.local[1], rtol=1e-8, atol=1e-18)
    reactive = (
        1j
        * ETA
        * c.k
        * np.array(
            [
                c.local[0] + exact_local,
                2 * (axial[0, 1] - axial[0, 2]) - exact_local,
                axial[1, 1] - axial[2, 2],
                c.local[1] - all_profiles,
                all_profiles - radial[0, 0],
            ]
        )
    )
    # Plane-wave quadrature integrates the sine kernel and charge cancellation.
    mu, wt = np.polynomial.legendre.leggauss(24)
    s = np.sqrt(1 - mu**2)
    kr, kz = np.outer(s, c.k * r.points), np.outer(mu, c.k * z.points)
    j0, j1 = special.j0(kr) * r.weight, special.j1(kr) * r.weight
    even = 2 * np.cos(kz) * z.weight
    odd = -2 * np.sin(kz) * z.weight
    metal, image = (special.j0(s * c.k * c.a) * (even @ y) for y in (j, w))
    volume = ((j0 @ gz) * (even @ fz)).sum(axis=1)
    normal = ((j1 @ gr) * (odd @ fr)).sum(axis=1)
    vectors = np.array((metal, image, volume))
    mask = ETA * c.k**2 * wt / (8 * pi)
    sin_check = np.max(abs(ETA * c.k * sin_z - (vectors * mask) @ vectors.T))
    cosine_check = abs(2j * ETA * c.k * axial[0, 1] - c.mutual)
    radial_check = abs(ETA * c.k * sin_r[0, 0] - mask @ (normal**2))
    projected = s * (metal + image)
    exact = s * (metal + volume) - mu * normal
    outgoing = mask @ (projected**2 - exact**2)
    balance = (mask @ abs(projected) ** 2 + 2 * c.heat) - c.z.real
    return reactive, outgoing, cosine_check, sin_check, radial_check, balance
