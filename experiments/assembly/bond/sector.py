"""The earlier mirror-sector matrix, expanded into full metal currents for local tests."""

from dataclasses import replace
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy import linalg, sparse

from ...bends import rwg
from .model import BASE, CUT, ROOF, _body, fixture
from .observations import _local


def sector(rings, intervals, *, shift=False, focus=1):
    """Retain the two rods, the PEC image, and all physical drive spans."""
    cfg = replace(BASE, rings=rings)
    m = fixture.mesh(cfg)
    if intervals < 2 or intervals % 2:
        raise ValueError("use a positive even number of foot intervals")
    if (focus > 1 or shift) and intervals % 16:
        raise ValueError("local controls need a multiple of 16 base intervals")
    if intervals == 2:
        return cfg, replace(m, drive=m.drive[:, 1:])
    local = intervals // 8 * (focus - 1)
    fine = fixture.mesh(replace(cfg, axial=8 * (intervals + local)))

    def foot(piece):
        return (piece.part == 1) & (piece.vertices[:, :, 2].mean(1) < ROOF + 0.0075)

    new = fine.vertices[foot(fine)].copy()
    if focus > 1 or shift:
        # Bisect just the cells around the cut. The half-step control
        # moves their interior nodes while fixing both ends of this strip.
        outer = np.arange(7 * intervals // 16) / intervals
        inner = np.linspace(7 / 16, 9 / 16, focus * intervals // 8 + 1)
        if shift:
            inner[1:-1] += 0.5 / (intervals * focus)
        grid = np.r_[outer, inner, 1 - outer[::-1]]
        z = new[:, :, 2]
        levels, ids = np.unique(z.ravel(), return_inverse=True)
        if len(levels) != len(grid):
            raise ArithmeticError("unexpected number of axial rows")
        z[:] = (ROOF + 0.0075 * grid[ids] ** 1.5).round(14).reshape(z.shape)
    keep = ~foot(m)
    xyz = np.concatenate((m.vertices[keep], new))
    drive = np.vstack((m.drive[keep, 1:], np.zeros((len(new), 3))))
    part = np.r_[m.part[keep], np.ones(len(new), int)]
    _, ids = np.unique(xyz.reshape(-1, 3), axis=0, return_inverse=True)
    labels, inc = rwg.edges(ids.reshape(-1, 3))
    # Wall edges at the image plane carry opposite outward fluxes.
    zero = xyz[:, :, 2] == 0
    edge = np.roll(zero, 1, axis=1) & np.roll(zero, -1, axis=1)
    labels[edge] = inc.shape[1] + 1 + np.arange(edge.sum())
    inc = sparse.hstack((inc, sparse.eye(labels.size, format="csc")[:, edge.ravel()]), "csr")
    return cfg, replace(m, vertices=xyz, drive=drive, part=part, labels=labels, inc=inc)


def _operator(cfg, m, directory):
    key = sha256(repr(cfg).encode())
    for fn in (
        fixture.__file__,
        rwg.__file__,
        Path(fixture.__file__).with_name("images.cpp"),
        Path(rwg.__file__).with_suffix(".cpp"),
    ):
        key.update(Path(fn).read_bytes())
    for a in (m.vertices, m.images, m.labels):
        key.update(a)
    directory.mkdir(parents=True, exist_ok=True)
    name = directory / (key.hexdigest() + ".npy")
    if name.exists():
        return np.load(name, allow_pickle=False)
    z = fixture.matrix(cfg, m)
    temp = name.with_suffix(".tmp.npy")
    np.save(temp, z, allow_pickle=False)
    temp.replace(name)
    return z


def solve(cfg, m, directory):
    z = _operator(cfg, m, directory)
    b = m.rhs
    x = linalg.solve(z, b, assume_a="sym")
    residual = np.linalg.norm(z @ x - b) / np.linalg.norm(b)
    y = len(m.copies) * (b.T @ x)
    return y, x, residual


def expand(m, x):
    """Map outgoing half-edge fluxes back to all three physical and image meshes."""
    local = (m.inc @ x).reshape(len(m.vertices), 3, 3)
    xyz, flux = [], []
    for g in m.images:
        orient = -1 if np.linalg.det(g) < 0 else 1
        xyz.append(m.vertices[:, ::orient] @ g)
        flux.append(local[:, ::orient] * g[2, 2])
    xyz, flux = np.concatenate(xyz), np.concatenate(flux)
    part = np.tile(m.part, len(m.images))
    drives = np.tile(m.drive, (len(m.images), 1))
    above = xyz[:, :, 2].mean(axis=1) > 0
    bodies, currents = [], []
    for take in (part != 2, (part == 2) & above, (part == 2) & ~above):
        b = _body(xyz, part, drives, take)
        labels = b.surface.mapping
        positive = labels > 0
        full = np.zeros((b.surface.n, 3), complex)
        full[labels[positive] - 1] = flux[take][positive]
        np.testing.assert_allclose(_local(b.surface, full), flux[take], atol=1e-13)
        currents.append(full)
        bodies.append(b)
    return tuple(bodies), tuple(currents)


def slice_current(body, x):
    """Axial current, divergence below the cut, and one-sided current slopes."""
    all_xyz = body.surface.xyz
    h = all_xyz[:, :, 2].mean(1)
    take = (body.part == 1) & (h > ROOF) & (h < ROOF + 0.0075)
    current = np.zeros(3, complex)
    divergence = np.zeros(3, complex)
    slopes = np.zeros(2, complex)
    for tri, flux in zip(all_xyz[take], _local(body.surface, x)[take], strict=True):
        z = tri[:, 2]
        (apex,) = np.flatnonzero(np.roll(z, 1) == np.roll(z, -1))
        a, b = np.delete(tri, apex, axis=0)
        step = a[2] - z[apex]
        t = np.clip((CUT - z[apex]) / step, 0, 1)
        # The area fraction from the single vertex scales as t squared.
        divergence += flux.sum(axis=0) * (t**2 if step > 0 else 1 - t**2)
        # dI/dz is minus j omega times charge per axial metre. Differentiate
        # the area fraction on each side of the cut for the first drive.
        for side, offset in enumerate((-1e-12, 1e-12)):
            if z.min() < CUT + offset < z.max():
                slopes[side] += flux[:, 0].sum() * (2 * t / abs(step))
        if z.min() < CUT - 1e-12 and z.max() >= CUT - 1e-12:
            twice_area = np.linalg.norm(np.cross(a - tri[apex], b - tri[apex]))
            current += t * np.linalg.norm(b - a) * ((CUT - z) @ flux) / twice_area
    return current, divergence, slopes
