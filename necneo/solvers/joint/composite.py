"""Adjacent dielectric slabs sharing one boundary mesh and one position.

A material junction has one pair of electric and magnetic currents per
physical edge. Sum the oriented region equations, then eliminate the
internal variables before coupling to the other antennas or ground.
"""

from dataclasses import dataclass, field
from numbers import Integral

import numpy as np
import torch

from . import _loops, gradients, integrals, mesh, solid
from .types import Surface


@dataclass(frozen=True, eq=False)
class LayeredBox:
    """A rectangular solid split by parallel planes, with no clearance between layers.

    Center, full size and the base grid follow box(). Set axis to 0, 1
    or 2 for x, y or z. Interfaces are increasing coordinates in metres
    in the same frame as center, before translation. Each plane inserts
    a mesh cut if needed. Supply one epsilon_r per layer in increasing
    coordinate order and one translation for the complete block.
    """

    center: tuple[float, float, float]
    size: tuple[float, float, float]
    divisions: tuple[int, int, int]
    axis: int = field(kw_only=True)
    interfaces: tuple[float, ...] = field(kw_only=True)

    def __post_init__(self):
        a = self.axis
        if isinstance(a, bool) or not isinstance(a, Integral) or not 0 <= a <= 2:
            raise ValueError("layer axis must be 0, 1 or 2")
        center = mesh.coordinates(self.center, name="center")
        size = mesh.coordinates(self.size, name="size")
        if center.shape != (3,) or size.shape != (3,) or (size <= 0).any():
            raise ValueError("give a three-dimensional center and three positive side lengths")
        with np.errstate(over="ignore"):
            bounds = np.abs(center) + size / 2
        if not np.isfinite(bounds).all() or (bounds <= np.abs(center)).any():
            raise ValueError("box sides must be finite and resolvable at the given center")
        cuts = mesh.coordinates(self.interfaces, name="interfaces")
        if (
            cuts.ndim != 1
            or not len(cuts)
            or not (
                center[a] - size[a] / 2 < cuts[0]
                and cuts[-1] < center[a] + size[a] / 2
                and np.all(cuts[1:] > cuts[:-1])
            )
        ):
            raise ValueError("give increasing layer interfaces strictly inside the box")
        try:
            nx, ny, nz = self.divisions
        except (TypeError, ValueError):
            raise ValueError("divisions must contain three positive integers") from None
        if any(isinstance(x, bool) or not isinstance(x, Integral) or x <= 0 for x in (nx, ny, nz)):
            raise ValueError("divisions must contain three positive integers")
        counts = (int(nx), int(ny), int(nz))
        # Bound the sum of all local face counts, including each internal
        # face twice, before generating grids or expanding mesh indices.
        u, v = counts[(a + 1) % 3], counts[(a + 2) % 3]
        mesh.check_size(4 * (u * v * (len(cuts) + 1) + (u + v) * (counts[a] + len(cuts))))
        for name, array in (("center", center), ("size", size), ("interfaces", cuts)):
            object.__setattr__(self, name, tuple(map(float, array)))
        object.__setattr__(self, "divisions", counts)
        object.__setattr__(self, "axis", int(a))


@dataclass(frozen=True, eq=False)
class _Regions(Surface):
    spec: LayeredBox
    parts: tuple[tuple[Surface, np.ndarray], ...]
    edges: int


def _grid(spec):
    coords = [
        c + size * (np.arange(n + 1) / n - 0.5)
        for c, size, n in zip(spec.center, spec.size, spec.divisions, strict=True)
    ]
    a = spec.axis
    planes = np.asarray(spec.interfaces)
    line = coords[a]
    # Prefer the given physical location over a base cut within roundoff.
    tol = 64 * np.finfo(float).eps * max(abs(line[0]), abs(line[-1]))
    near = np.searchsorted(planes, line[1:-1])
    left = planes[np.maximum(near - 1, 0)]
    right = planes[np.minimum(near, len(planes) - 1)]
    keep = np.minimum(abs(line[1:-1] - left), abs(line[1:-1] - right)) > tol
    coords[a] = np.sort(np.r_[line[0], line[1:-1][keep], planes, line[-1]])
    if (np.diff(coords[a]) <= tol).any():
        raise ValueError("unresolved separation between layer interfaces")
    return coords, [0, *np.searchsorted(coords[a], planes).tolist(), len(coords[a]) - 1]


def _piece(coords, axis, start, end):
    dims = tuple(map(len, coords))
    counts = [n - 1 for n in dims]
    counts[axis] = end - start
    shift = [0, 0, 0]
    shift[axis] = start
    lattice, triangles = solid._box_grid(tuple(counts), shift)
    lattice[:, axis] += start
    points = np.column_stack([c[i] for c, i in zip(coords, lattice.T, strict=True)])
    part = mesh.surface(points, triangles, closed=True)
    # box_grid numbers vertices in ascending lattice order for every
    # piece. mesh._mapping orients a positive edge from high to low
    # index. Its direction is thus common to every incident domain.
    keys = np.ravel_multi_index(lattice.T, dims)
    tri, opposite = np.nonzero(part.mapping > 0)
    edges = np.empty((part.n, 2), dtype=np.int64)
    for i in (0, 1):
        edges[part.mapping[tri, opposite] - 1, i] = keys[triangles[tri, (opposite + i + 1) % 3]]
    return part, edges


def snapshot(body):
    """Build fixed meshes from geometry and number all exterior edges first."""
    if isinstance(body, _Regions):
        body = body.spec
    if not isinstance(body, LayeredBox):
        return mesh.snapshot(body, closed=True)
    coords, bounds = _grid(body)
    exterior, edges = _piece(coords, body.axis, 0, bounds[-1])
    lookup = {tuple(e): i for i, e in enumerate(edges)}
    parts = []
    for start, end in zip(bounds, bounds[1:]):
        part, edges = _piece(coords, body.axis, start, end)
        idx = np.array([lookup.setdefault(tuple(e), len(lookup)) for e in edges], dtype=np.int64)
        parts.append((part, mesh._readonly(idx)))
    return _Regions(
        exterior.points, exterior.triangles, exterior.mapping, body, tuple(parts), len(lookup)
    )


def material_count(body):
    return len(body.parts) if isinstance(body, _Regions) else 1


def edge_count(body):
    return body.edges if isinstance(body, _Regions) else body.n


def _medium(s, k, eps, order):
    # One contribution per closed region. Across any one face the
    # two half-jump terms cancel, including on the internal sheets.
    def region(x, derivative):
        block, moments = integrals._assemble(
            s,
            k,
            epsilon=x,
            dielectric=True,
            derivative=derivative,
            order=order,
            loops=not derivative,
        )
        if not derivative:
            # The two-medium helper removes two equal static defects.
            _loops.correct(s, block, 0.5 * moments)
        return block

    if not isinstance(eps, torch.Tensor):
        return region(eps, False)

    def evaluate(x, derivative):
        return torch.from_numpy(region(x.item(), derivative))

    return gradients._Matrix.apply(evaluate, eps)


def matrix(body, k, epsilon, order):
    """Eliminate buried interface currents, retaining the exterior J, M/ETA.

    Each region uses the same directed-edge convention, including the
    surrounding air. The restriction of one edge voltage to each incident
    face is therefore fixed. The same real incidence map applies to
    trial and test currents, preserving signed transpose reciprocity.
    """
    n = body.n
    size = 2 * body.edges
    # A static matrix may be built on the first call inside a position
    # JVP. Keep its whole calculation in NumPy so the cache never tries
    # to convert a transform-wrapped tensor to a raw data pointer.
    live = isinstance(epsilon, torch.Tensor)
    if live:
        full = epsilon.new_zeros((size, size))
        outside = epsilon.new_tensor(1.0)
        materials = epsilon.unbind()
    else:
        full = np.zeros((size, size), dtype=np.complex128)
        outside = 1.0
        materials = epsilon
    outer = _medium(body, k, outside, order)
    full[: 2 * n, : 2 * n] = outer
    del outer
    for (part, edges), eps in zip(body.parts, materials, strict=True):
        # Stack [exterior J, exterior M, interior J, interior M]. This
        # leaves the first two groups identical to those on any solid.
        j = np.where(edges < n, edges, edges + n)
        m = np.where(edges < n, edges + n, edges + body.edges)
        idx = np.concatenate((j, m))
        local = _medium(part, k, eps, order)
        if live:
            rows = torch.from_numpy(idx)
            full.index_put_((rows[:, None], rows[None, :]), local, accumulate=True)
        else:
            full[np.ix_(idx, idx)] += local
    a, b = full[: 2 * n], full[2 * n :]
    lib = torch if live else np
    interior = lib.linalg.solve(b[:, 2 * n :], b[:, : 2 * n])
    reduced = a[:, : 2 * n] - a[:, 2 * n :] @ interior
    if not lib.isfinite(reduced).all():
        raise ArithmeticError("internal dielectric interface elimination failed")
    return reduced
