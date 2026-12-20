"""Independent field projections from piecewise constant volume currents."""

from itertools import product

import numpy as np


def sphere_rule(order):
    """Cartesian directions and dOmega weights."""
    z, w = np.polynomial.legendre.leggauss(order)
    z = np.repeat(z, 2 * order)
    phi = np.tile(np.arange(2 * order) * (np.pi / order), order)
    r = np.sqrt(1 - z**2)
    return np.column_stack((r * np.cos(phi), r * np.sin(phi), z)), np.repeat(
        w * np.pi / order, 2 * order
    )


def _shape(cube, direction):
    return np.prod(np.sinc(cube.k * cube.h * direction / (2 * np.pi)), axis=-1)


def plane(cube, propagation=(0, 0, 1), field=(1, 0, 0)):
    """Exact average of a plane wave in each cell."""
    u = np.asarray(propagation, float)
    if not np.isclose(u @ u, 1) or not np.isclose(u @ field, 0):
        raise ValueError("expected a unit propagation direction and transverse E")
    return np.exp(-1j * cube.k * (cube.points @ u))[:, None] * (_shape(cube, u) * np.asarray(field))


def far(cube, moments, directions):
    """Outgoing r exp(+j k r) E_s in V for unit observation directions."""
    u = np.asarray(directions, float).reshape(-1, 3)
    xyz = cube.points[: cube.n, 2]
    m = moments.reshape((cube.n,) * 3 + (3,))
    out = np.empty_like(u, complex)
    # Keep only a plane of working memory per observation direction.
    for start in range(0, len(u), 64):
        sl = slice(start, start + 64)
        x, y, z = np.exp(1j * cube.k * u[sl].T[..., None] * xyz)
        yz = np.tensordot(x, m, axes=1)
        out[sl] = np.einsum("bj,bk,bjkc->bc", y, z, yz)
    transverse = out - u * (u * out).sum(-1)[:, None]
    return -1j * cube.k * cube.eta / (4 * np.pi) * _shape(cube, u)[:, None] * transverse


def powers(cube, chi, incident, response, order=10):
    """Extinction by work, absorption by material, scattering by far field in W."""
    m, e = response
    u, w = sphere_rule(order)
    ext = 0.5 * np.vdot(incident, m).real
    if np.ndim(chi) == 3:
        material = np.vdot(e, np.einsum("nij,nj->ni", chi, e)).imag
    else:
        material = np.sum(np.imag(chi) * np.sum(abs(e) ** 2, axis=1))
    loss = -cube.k * cube.dv / (2 * cube.eta) * material
    scattered = w @ (abs(far(cube, m, u)) ** 2).sum(-1) / (2 * cube.eta)
    return ext, loss, scattered


def _point_fields(cube, dr, moments):
    """Electric and magnetic fields of elemental current moments, SI."""
    r = np.linalg.norm(dr, axis=-1)
    u = dr / r[..., None]
    q = cube.k * r
    g = np.exp(-1j * q) / (4 * np.pi * r)
    c = g * cube.eta / (1j * cube.k * r**2)
    a = c * (q**2 - 1 - 1j * q)
    b = c * (3 + 3j * q - q**2) * np.einsum("bni,ni->bn", u, moments)
    e = a @ moments + np.einsum("bn,bni->bi", b, u)
    h = -np.einsum("bn,bni->bi", g * (1 + 1j * q) / r, np.cross(u, moments))
    return e, h


def _sources(order):
    t, w = np.polynomial.legendre.leggauss(order)
    offsets = np.array(list(product(t / 2, repeat=3)))
    weight = np.prod(np.array(list(product(w / 2, repeat=3))), axis=1)
    return offsets, weight


def outside(cube, moments, receivers, order=3):
    """Exterior E, H from point dyadics averaged over each emitting cell.

    Receivers must lie strictly outside the grid. Increase quadrature order
    independently for close observers. No testing or distributional terms.
    """
    xyz = np.asarray(receivers, float).reshape(-1, 3)
    if np.any(np.max(abs(xyz), axis=1) <= cube.side / 2):
        raise ValueError("exterior observations only")
    offsets, weight = _sources(order)
    e, h = np.zeros((2, len(xyz), 3), complex)
    for offset, wt in zip(offsets, weight):
        for start in range(0, len(xyz), 32):
            sl = slice(start, start + 32)
            dr = xyz[sl, None, :] - (cube.points + cube.h * offset)
            de, dh = _point_fields(cube, dr, moments)
            e[sl] += wt * de
            h[sl] += wt * dh
    return e, h


def probe(cube, moments, receiver, order=3):
    """Exterior scattered E and H with local subdivision of the source integral."""
    if np.max(abs(np.asarray(receiver))) <= cube.side / 2:
        raise ValueError("exterior observations only")
    field = np.zeros((2, 3), complex)
    dr, m, h = receiver - cube.points, moments, cube.h
    children = np.array(list(product((-0.25, 0.25), repeat=3)))
    while len(m):
        distance = np.linalg.norm(dr, axis=-1) / h
        # Each piece's current density stays fixed during subdivision.
        for select, p in ((distance >= 5, order), ((distance >= 2) & (distance < 5), order + 2)):
            indices = np.flatnonzero(select)
            offsets, w = _sources(p)
            for i in range(0, len(indices), 512):
                idx = indices[i : i + 512]
                source = dr[idx] - offsets[:, None, :] * h
                de, dh = _point_fields(cube, source, m[idx])
                field[0] += w @ de
                field[1] += w @ dh
        split = distance < 2
        dr = (dr[split, None, :] - children * h).reshape(-1, 3)
        m = np.repeat(m[split] / 8, 8, axis=0)
        h /= 2
    return field


def fluxes(cube, moments, radius, sphere_order=10, cell_order=3):
    """Outward scattered and inward total power on a sphere for z-traveling Ex."""
    u, w = sphere_rule(sphere_order)
    xyz = radius * u
    e, h = outside(cube, moments, xyz, cell_order)
    phase = np.exp(-1j * cube.k * xyz[:, 2])

    def outward():
        return 0.5 * radius**2 * (w @ (np.cross(e, h.conj()).real * u).sum(-1))

    scattered = outward()
    e[:, 0] += phase
    h[:, 1] += phase / cube.eta
    return scattered, -outward()
