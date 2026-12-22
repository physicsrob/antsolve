"""Independent edge cuts, Ampère–Maxwell circulation and radiation quadrature."""

from math import pi

import numpy as np

from antsolve.solvers.joint import fields
from antsolve.solvers.joint.types import ETA
from .model import CUT, K, LIFT, RADIUS, ROOF, raised_drive


def _local(s, x):
    return np.vstack((np.zeros((1, x.shape[1]), complex), x))[abs(s.mapping)] * np.sign(
        s.mapping[:, :, None]
    )


def _cut(body, x, z, *, roof=False, below=False):
    """Integrate physical K at edge midpoints. Each flux is exact for linear K."""
    s = body.surface
    xyz = s.xyz
    at_cut = (abs(xyz[:, :, 2] - z) < 1e-12) & (
        abs(np.linalg.norm(xyz[:, :, :2], axis=-1) - RADIUS) < 1e-12
    )
    use = (at_cut.sum(1) == 2) & (body.part == (0 if roof else 1))
    if below:
        use &= xyz[:, :, 2].mean(axis=1) < z
    if use.sum() != 8:
        raise ArithmeticError("expected one triangle per side of the cut")
    tri = xyz[use]
    a, b = tri[at_cut[use]].reshape(-1, 2, 3).transpose(1, 0, 2)
    mid = (a + b) / 2
    twice_area = np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1)
    if roof:
        normal = -mid.copy()
        normal[:, 2] = 0
        normal /= np.linalg.norm(normal, axis=1, keepdims=True)
    else:
        normal = np.broadcast_to([0, 0, 1], mid.shape)
    weights = np.einsum("ijk,ik->ij", mid[:, None] - tri, normal)
    j = np.einsum("ij,ijp->ip", weights, _local(s, x)[use]) / twice_area[:, None]
    flux = j * np.linalg.norm(a - b, axis=1)[:, None]
    return flux[np.argsort(np.arctan2(mid[:, 1], mid[:, 0]))]


def continuity(bodies, currents):
    """Return one result per drive for both sides of the seam and the cut."""
    lifted = len(bodies) == 5
    first = int(lifted)
    rod, x = bodies[first], currents[first]
    roof = _cut(bodies[0], currents[0], ROOF, roof=True)
    tube = _cut(rod, x, ROOF + (LIFT if lifted else 0))
    h = rod.surface.xyz[:, :, 2].mean(1)
    between = (rod.part == 1) & (h > ROOF) & (h < CUT)
    divergence = _local(rod.surface, x)[between].sum(axis=(0, 1))
    cut = np.zeros_like(tube) if lifted else _cut(rod, x, CUT, below=True)
    return dict(
        roof=roof.sum(0),
        tube=tube.sum(0),
        edge_defect=np.max(abs(roof - tube), axis=0),
        free_flux=np.max(abs(np.vstack((roof, tube))), axis=0) if lifted else np.zeros(3),
        divergence=divergence,
        cut=cut.sum(0),
    )


def _gauss(order):
    x, w = np.polynomial.legendre.leggauss(order)
    return (1 + x) / 2, w / 2


def circulation(bodies, currents, order, *, split=False, mirror=False):
    """Positive traversal viewed from above. Split area integration at the tube."""
    u, w = _gauss(order)
    a = np.arange(8) * pi / 4
    corners = RADIUS * np.column_stack((np.cos(a), np.sin(a), np.zeros_like(a)))
    tangent = np.roll(corners, -1, axis=0) - corners
    rim = corners[:, None] + u[None, :, None] * tangent[:, None]
    path = (3 * rim).reshape(-1, 3)
    dl = (3 * tangent[:, None] * w[None, :, None]).reshape(-1, 3)
    # r from 0 to 1 and 1 to 3. Cluster near 1, where the tube is intersected.
    r = np.r_[1 - (1 - u) ** 2, 1 + 2 * u**2]
    dr = np.r_[2 * (1 - u) * w, 4 * u * w]
    disk = (rim[:, :, None] * r[None, None, :, None]).reshape(-1, 3)
    da = (np.cross(corners, tangent)[:, 2, None, None] * np.outer(w, r * dr)).ravel()
    if mirror:
        # Reflection in y=0 preserves Ez. H is an axial vector, so
        # reversing the mirrored path also preserves its circulation.
        path, dl = path[: len(path) // 2], 2 * dl[: len(dl) // 2]
        disk, da = disk[: len(disk) // 2], 2 * da[: len(da) // 2]
    points = np.vstack((path, disk)) + [0, 0, CUT]
    electric, magnetic = fields.near(raised_drive(bodies, currents), K, points)
    loop = np.sum(magnetic.numpy()[: len(path)] * dl)
    ez = electric.numpy()[len(path) :, 2]
    displacement = 1j * K / ETA * (ez @ da)
    if split:
        # Each azimuth sample has the inner disk nodes first, then the
        # annular region between the tube and the integration contour.
        inside = 1j * K / ETA * (ez * da).reshape(-1, 2 * order)[:, :order].sum()
        return loop, displacement, inside
    return loop, displacement


def _sources(body, currents, weak, order):
    """Physical source moments via a tensor Gauss rule on a collapsed square."""
    s = body.surface
    j = _local(s, np.column_stack((currents, currents @ weak)))
    u, w = _gauss(order)
    a, b = np.meshgrid(u, u, indexing="ij")
    bary = np.stack((1 - a, a * (1 - b), a * b), axis=-1).reshape(-1, 3)
    # dS / (2 area) = a da db
    weights = (a * np.outer(w, w)).ravel()
    v = s.xyz
    p = bary @ v
    moments = np.einsum("tfp,tqfi,q->tqip", j, p[:, :, None] - v[:, None], weights)
    return p.reshape(-1, 3), moments.reshape(-1, 12)


def radiation(bodies, currents, weak, *, polar=12, azimuth=32, order=4):
    """Three terminal fields and the weakest mode synthesized before sampling."""
    p, j = zip(
        *(_sources(b, x, weak, order) for b, x in zip(bodies, currents, strict=True)),
        strict=True,
    )
    pos, moments = np.vstack(p), np.vstack(j)
    z, w = _gauss(polar)
    z = np.repeat(z, azimuth)
    weight = np.repeat(w * (2 * pi / azimuth), azimuth)
    t = np.tile(2 * pi * np.arange(azimuth) / azimuth, polar)
    xy = np.sqrt(1 - z * z)
    directions = np.column_stack((xy * np.cos(t), xy * np.sin(t), z))
    result = np.zeros((4, 4), complex)
    for start in range(0, len(directions), 16):
        n = directions[start : start + 16]
        phase = np.exp(1j * K * (n @ pos.T))
        f = (phase @ moments).reshape(-1, 3, 4)
        f -= n[:, :, None] * np.einsum("qi,qip->qp", n, f)[:, None]
        result += np.einsum("qip,qij,q->pj", f.conj(), f, weight[start : start + 16])
    return result * ETA * (K / (4 * pi)) ** 2
