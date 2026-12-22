"""Fixed cut planes on one continuous routed conductor, in metres of arclength."""

from dataclasses import dataclass, replace

import numpy as np
import torch

from ..axial import Jacket
from . import mesh, round
from .types import Port, _shape


def _distance(x, default, name):
    if x is None:
        return default
    if _shape(x, name):
        raise ValueError(f"jacket {name} must be a fixed scalar in metres")
    return mesh.coordinates(x, name=name).item()


def _planes(jacket, length, tol):
    if jacket.intervals is not None:
        if jacket.start is not None or jacket.end is not None:
            raise ValueError("give jacket intervals or midpoint distances start and end")
        ranges = mesh.coordinates(jacket.intervals, name="jacket intervals")
        if ranges.ndim != 2 or ranges.shape[1] != 2 or not len(ranges):
            raise ValueError("give one or more (start, end) pairs of path distances")
        planes = ranges.reshape(-1)
        if planes.min() < 0 or planes.max() > length + tol or (np.diff(planes) <= 2 * tol).any():
            raise ValueError("jacket intervals must be ordered, separated and within the path")
        return planes
    half = length / 2
    start = _distance(jacket.start, 0.0, "start")
    end = _distance(jacket.end, half, "end")
    if not 0 <= start < end <= half + tol:
        raise ValueError("jacket requires 0 <= start < end <= half the path length")
    planes = [half - end, half + end]
    if start:
        planes[1:1] = (half - start, half + start)
    if (np.diff(planes) <= 2 * tol).any():
        raise ValueError("unresolved jacket cut planes")
    return np.asarray(planes)


def _cuts(tube, jacket):
    """Return panel edges, the jacket intervals and any missing cut planes."""
    edges = np.r_[0.0, np.cumsum(tube.length, dtype=np.longdouble).astype(float)]
    tol = 64 * np.finfo(float).eps * edges[-1]
    planes = _planes(jacket, edges[-1], tol)
    right = np.searchsorted(edges, planes).clip(1, tube.panels)
    left = right - 1
    nearest = np.where(abs(edges[left] - planes) <= abs(edges[right] - planes), left, right)
    missing = planes[abs(edges[nearest] - planes) > tol].tolist()
    indices = nearest.tolist()
    intervals = tuple(zip(indices[::2], indices[1::2], strict=True))
    if tube.closed and len(intervals) > 1 and planes[0] <= tol and edges[-1] - planes[-1] <= tol:
        # The two arms meet through the periodic ring. A single interval
        # crossing the seam gives one shared flux there, no false caps.
        intervals = intervals[1:-1] + ((indices[-2], tube.panels + indices[1]),)
    return edges, intervals, missing


def align_jacket(body, jacket):
    """Insert panel boundaries at the physical jacket cuts before preparation.

    Give one RoundTube, one Port or a sequence of Ports sharing one tube.
    Return the same kind of geometry, using a tuple for multiple ports.
    The metal, angular order and voltage gradients stay fixed. The two
    distances start and end are measured from the path midpoint, along
    the centerline in either direction. On a closed path the midpoint
    is half the path length from the first ring. For asymmetric coverage
    give intervals in arclength from the first ring. Omit all three
    options for complete coverage.

    This only aligns the cuts. Refine the mesh on both sides of each
    cut to check the response. A second call can add further cuts so
    several jackets can be compared on one prepared mesh.
    """
    if not isinstance(jacket, Jacket):
        raise TypeError("give a Jacket to align the metal mesh")
    multiple = isinstance(body, (tuple, list))
    ports = tuple(body) if multiple else (body,) if isinstance(body, Port) else ()
    if multiple and (not ports or not all(isinstance(p, Port) for p in ports)):
        raise TypeError("expected a nonempty sequence of Ports")
    if any(p.surface is not ports[0].surface for p in ports):
        raise ValueError("all ports must share a single RoundTube")
    tube = round.snapshot(ports[0].surface if ports else body)
    edges, _, missing = _cuts(tube, jacket)
    if missing:
        round._count(tube.panels + len(missing), "panels after jacket cuts")
        # Work within each parent panel. Never reconstruct a short graded
        # panel by subtracting two cumulative path lengths.
        insert = np.searchsorted(edges, missing) - 1
        index = np.repeat(np.arange(tube.panels), 1 + np.bincount(insert, minlength=tube.panels))
        offset = np.zeros(len(index))
        offset[insert + np.arange(1, len(insert) + 1)] = missing - edges[insert]
        stop = tube.length[index].copy()
        stop[insert + np.arange(len(insert))] = offset[insert + np.arange(1, len(insert) + 1)]
        frames = tube.frame(index, offset / tube.length[index])
        refined = round.RoundTube(
            tube.a,
            tube.m,
            *frames,
            tube.curvature[index],
            stop - offset,
            tube.section[index],
            round._nodes(len(index), tube.closed),
        )
        refined = round.snapshot(refined)
    else:
        refined = tube
        index = np.arange(tube.panels)
    if not ports:
        return refined
    result = []
    for port in ports:
        drive = mesh.coordinates(port.drive, name="drive")
        if drive.shape != (tube.panels,):
            raise ValueError("expected an axial voltage gradient on each panel")
        result.append(replace(port, surface=refined, drive=mesh._readonly(drive[index])))
    return tuple(result) if multiple else result[0]


@dataclass(frozen=True)
class Coverage:
    """A detached or partial jacket. Intervals are half-open ranges of panels."""

    outer_radius: torch.Tensor
    epsilon_r: torch.Tensor
    inner_radius: float
    intervals: tuple[tuple[int, int], ...]


def layer(tube, spec, radius, epsilon):
    """Validate the fixed geometry and identify equivalent full jackets."""
    inner = _distance(spec.inner_radius, tube.a, "inner_radius")
    if not tube.a <= inner < radius.item():
        raise ValueError("jacket requires metal radius <= inner_radius < outer_radius")
    if radius.item() < 1.0001 * inner:
        raise ValueError("unresolved jacket thickness. Use outer_radius / inner_radius >= 1.0001")
    if tube.a < inner < 1.0001 * tube.a:
        raise ValueError("unresolved air layer. Use inner_radius / metal radius >= 1.0001")
    _, intervals, missing = _cuts(tube, spec)
    if missing:
        raise ValueError(
            "jacket cuts require panel boundaries. Use align_jacket before prepare_surfaces"
        )
    if inner == tube.a and intervals == ((0, tube.panels),):
        return Jacket(radius, epsilon)
    return Coverage(radius, epsilon, inner, intervals)


def periodic(tube, intervals):
    return tube.closed and intervals == ((0, tube.panels),)


def panel_rows(tube, start, stop, stride):
    """Map a contiguous interval to the original panel order across a seam."""
    return np.arange(start * stride, stop * stride) % (tube.panels * stride)


def subpath(tube, start, stop):
    """Keep the original transported frame on every panel of the interval."""
    if start == 0 and stop == tube.panels:
        return tube
    if stop > tube.panels:
        part = panel_rows(tube, start, stop, 1)
        section = np.r_[0, np.cumsum(np.diff(tube.section[part]) != 0)]
    else:
        part = slice(start, stop)
        section = tube.section[part] - tube.section[start]
    return replace(
        tube,
        origin=tube.origin[part],
        tangent=tube.tangent[part],
        e1=tube.e1[part],
        e2=tube.e2[part],
        curvature=tube.curvature[part],
        length=tube.length[part],
        section=section,
        joint=round._nodes(stop - start),
    )


def workspace(tube, layer, order, matrix_limit):
    """Count full-length sheet tables and only the active polarization unknowns."""
    from . import _polarization

    d = _polarization.sizes(tube)[0]
    sheets = d * (2 + int(tube.a != layer.inner_radius))
    count = tables = 0
    shell = replace(tube, a=layer.inner_radius)
    for start, stop in layer.intervals:
        piece = subpath(shell, start, stop)
        count += _polarization.sizes(piece, ends=True)[1]
        sheets += 0 if piece.closed else 2 * _polarization._RIM
        tables += _polarization.workspace(piece, layer.outer_radius, order, matrix_limit, ends=True)
    # The local Green matrix is filled from one two-cylinder table at
    # a time. Retain room for this scratch space and any previous cache.
    return d, count, sheets, tables + 8 * ((2 * d) ** 2 + sheets**2)


def _embed(matrix, indices, size):
    out = matrix.new_zeros((size, matrix.shape[1]))
    return out.index_copy(0, torch.from_numpy(indices), matrix)


def material(tube, shell, layer, k, order):
    """Embed each sleeve's metric, bound charge and current in the complete path.

    The metal and its free charge remain continuous across every cut.
    Only the dielectric gets end fluxes there. Each projected current
    vanishes on the bare part, including at the shared cut ring.
    """
    from . import _polarization, _projected

    outer = layer.outer_radius
    p = 2 * tube.m + 1
    d = (p + 1) * tube.panels
    ends = 0 if periodic(tube, layer.intervals) else 2 * _polarization._RIM
    metrics, traces, lifts = [], [], []
    for i, (start, stop) in enumerate(layer.intervals):
        piece = subpath(shell, start, stop)
        metrics.append(_polarization.material(piece, outer, order=order, ends=True))
        trace = _polarization.trace(piece, outer, ends=True)
        projection = _projected.current(piece, k, outer, trace)
        # In the local calculation the metal carrying the projection
        # would lie at the sleeve's inner radius c. Moving it to a keeps
        # I₀ fixed but multiplies I₁ and D₁ by c/a to keep aI₁ and aD₁.
        if tube.m and piece.a != tube.a:
            rows = np.arange(piece.n)
            first = (rows < piece.n - piece.panels) & (rows % p != 0)
            scale = np.where(first, piece.a / tube.a, 1.0)
            projection = projection * torch.from_numpy(scale[:, None])

        side = panel_rows(tube, start, stop, p + 1)
        caps = 2 * d + i * ends + np.arange(ends)
        indices = np.r_[side, side + d, caps]
        traces.append(_embed(trace, indices, 2 * d + len(layer.intervals) * ends))
        rings = panel_rows(tube, start, start + piece.rings, p)
        hoops = tube.rings * p + panel_rows(tube, start, stop if tube.m else start, p)
        bubbles = tube.n - tube.panels + panel_rows(tube, start, stop, 1)
        lifts.append(_embed(projection, np.r_[rings, hoops, bubbles], tube.n))
    return torch.block_diag(*metrics), torch.cat(traces, dim=1), torch.cat(lifts, dim=1)
