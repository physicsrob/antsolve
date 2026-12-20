"""Inscribed polygons and a two-harmonic subspace of their full RWG edge spaces."""

from math import pi

import numpy as np

from ...bends.facets import Mesh


def disk(sides, rings, *, graded=True, flip=False):
    if sides < 4 or rings < 1:
        raise ValueError("need at least four sectors and one ring")
    r = np.arange(1, rings + 1) / rings
    if graded:
        r = np.sin(pi * r / 2)
    angle = np.arange(sides) * (2 * pi / sides)
    axes = np.stack((np.cos(angle), np.sin(angle), angle * 0), axis=-1)
    points = np.vstack((np.zeros(3), (axes[:, None] * r[None, :, None]).reshape(-1, 3)))
    t = []
    for sector in range(sides):
        left = sector * rings + 1
        right = (sector + 1) % sides * rings + 1
        t.append((0, left, right))
        for i in range(1, rings):
            a, b = left + i, right + i
            t.extend(((a - 1, a, b), (a - 1, b, b - 1)))
    tri = np.array(t)
    if flip:
        tri = tri[:, [0, 2, 1]]
    return Mesh(points, tri, np.tile([1.0, 0.0, 0.0], (len(tri), 1)))


def modes(mesh, sides):
    """Map edge cosine and sine amplitudes to signed outgoing flux on every triangle."""
    wedge = mesh.triangles[: len(mesh.triangles) // sides]
    rings = (len(wedge) + 1) // 2
    # A radial edge belongs to the sector starting there. On a right seam
    # its owner is the next sector, which adds one sector angle to the phase.
    edge_ids = {}
    labels, signs, offsets = [], [], []
    for t in wedge:
        for a, b in zip(np.roll(t, -1), np.roll(t, -2), strict=True):
            right = (a == 0 or a > rings) and (b == 0 or b > rings)
            if right:
                a, b = max(0, a - rings), max(0, b - rings)
            rim = {a, b} == {rings, 2 * rings}
            labels.append(edge_ids.setdefault(tuple(sorted((a, b))), len(edge_ids)))
            signs.append(0 if rim else np.sign(b - a))
            offsets.append(int(right))
    # Compact active labels. Each interior edge has two opposite contributions.
    labels = np.array(labels)
    active = np.unique(labels[np.nonzero(signs)])
    incidence = (labels[:, None] == active) * np.array(signs)[:, None]
    assert len(active) == 3 * rings - 2 and not incidence.sum(0).any()
    angle = (np.arange(sides)[:, None] + np.array(offsets)) * (2 * pi / sides)
    return np.concatenate(
        (incidence * np.cos(angle[..., None]), incidence * np.sin(angle[..., None])), axis=2
    )
