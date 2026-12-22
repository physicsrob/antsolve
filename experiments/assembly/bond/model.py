"""Resolve the physical antenna and the entire PEC image without symmetry constraints."""

from dataclasses import dataclass, replace
from functools import cache
from hashlib import sha256
from pathlib import Path

import numpy as np
import torch

from antsolve.solvers.joint import coupling, mesh, metal
from antsolve.solvers.joint._system import Operators
from antsolve.solvers.joint.types import Currents, Port, Surface
from ...physics.bond import model as fixture

BASE = fixture.Case(half_width=2, height=4, rings=3, axial=16, sides=8, dipole=True)
CASES = ("bonded", "lifted", "rings", "foot", "rings12", "rings24")
K = BASE.k
ROOF = 0.100
RADIUS = 0.0008
LIFT = 0.010
CUT = ROOF + 0.0075 * 0.5**1.5
ORIGIN = torch.zeros(3, dtype=torch.float64)


@dataclass(frozen=True)
class Body:
    surface: Surface
    part: np.ndarray  # 0 box, 1 attached or lifted rod, 2 receiving dipole
    rhs: np.ndarray  # all three drives, including their images
    upper: np.ndarray  # physical drives alone


def _body(xyz, part, drive, take):
    points, ids = np.unique(xyz[take].reshape(-1, 3), axis=0, return_inverse=True)
    s = mesh.surface(points, ids.reshape(-1, 3))

    def test(d):
        return np.column_stack([metal.drive(Port(s, v[:, None] * [0, 0, 1])) for v in d.T])

    inputs = drive[take]
    upper = s.xyz[:, :, 2].mean(axis=1) > 0
    return Body(s, part[take], test(inputs), test(inputs * upper[:, None]))


def geometry(case):
    """Keep the tag, height and angular orientation of every physical facet."""
    if case not in CASES:
        raise ValueError(f"unknown geometry {case}")
    cfg = replace(BASE, rings={"rings": 6, "rings12": 12, "rings24": 24}.get(case, BASE.rings))
    original = fixture.mesh(cfg)
    xyz, part, drive = original.vertices.copy(), original.part, original.drive[:, 1:]
    if case == "foot":
        # Replace only the first 7.5 mm, preserving the old cut and tube above.
        fine = fixture.mesh(replace(cfg, axial=32))

        def select(m):
            return (m.part == 1) & (m.vertices[:, :, 2].mean(axis=1) < ROOF + 0.0075)

        keep, new = ~select(original), select(fine)
        xyz = np.concatenate((xyz[keep], fine.vertices[new]))
        part = np.r_[part[keep], fine.part[new]]
        drive = np.vstack((drive[keep], fine.drive[new, 1:]))
    if case == "lifted":
        xyz[part == 1, :, 2] += LIFT  # Retain the hole in both roof meshes.

    # Both physical and image drives are vertical, hence they have the same sign.
    # Reflect the winding as well as the coordinates to preserve outward normals.
    xyz = np.concatenate(
        [xyz[:, ::-1] @ g if np.linalg.det(g) < 0 else xyz @ g for g in original.images]
    )
    part = np.tile(part, len(original.images))
    drive = np.tile(drive, (len(original.images), 1))
    above = xyz[:, :, 2].mean(axis=1) > 0
    groups = [part != 2]
    if case == "lifted":
        groups = [part == 0, (part == 1) & above, (part == 1) & ~above]
    groups.extend(((part == 2) & above, (part == 2) & ~above))
    bodies = tuple(_body(xyz, part, drive, select) for select in groups)
    for i, b in enumerate(bodies):
        for other in bodies[:i]:
            mesh.check_separation(other.surface, b.surface, np.zeros(3))
    return bodies


@cache
def _signature():
    # Invalidate cached blocks on changes to the loader, quadrature, mesh
    # convention, impedance normalization or either assembly implementation.
    folder = Path(metal.__file__).parent
    digest = sha256()
    for name in (
        "types.py",
        "metal.py",
        "integrals.py",
        "coupling.py",
        "_native.py",
        "_triangles.hpp",
        "_integrals.cpp",
        "_coupling.cpp",
    ):
        digest.update((folder / name).read_bytes())
    return digest.digest()


def _block(directory, a, b=None):
    order = 12 if b is None else 6
    key = sha256(_signature())
    key.update(repr((K, order)).encode())
    for s in (a,) if b is None else (a, b):
        key.update(s.xyz)
        key.update(s.mapping)
    path = directory / (key.hexdigest() + ".npy")
    if path.exists():
        return torch.from_numpy(np.load(path, allow_pickle=False))
    if b is None:
        value = metal.matrix(a, K, order=order)
    else:
        value = coupling.mutual(a, b, K, np.zeros(3), order=order)
    temp = path.with_suffix(".tmp.npy")
    np.save(temp, value, allow_pickle=False)
    temp.replace(path)
    return torch.from_numpy(value)


def solve(bodies, directory):
    """Each port has an independently measured current above the ground plane."""
    directory.mkdir(parents=True, exist_ok=True)
    diagonal = tuple(_block(directory, b.surface) for b in bodies)
    lower = {
        (i, j): _block(directory, b.surface, other.surface)
        for i, b in enumerate(bodies)
        for j, other in enumerate(bodies[:i])
    }
    lhs = Operators(diagonal, lower, 0)
    rhs = tuple(torch.from_numpy(b.rhs).to(torch.complex128) for b in bodies)
    x, _, residual = lhs.solve(rhs)
    currents = tuple(t.numpy() for t in x)
    y = sum(b.upper.T @ j for b, j in zip(bodies, currents, strict=True))
    image = sum((b.rhs - b.upper).T @ j for b, j in zip(bodies, currents, strict=True))
    np.testing.assert_allclose(y, image, atol=1e-11, rtol=1e-8)
    return y, currents, residual


def raised_drive(bodies, currents):
    return tuple(
        Currents(b.surface, ORIGIN, torch.from_numpy(j[:, 0]))
        for b, j in zip(bodies, currents, strict=True)
    )
