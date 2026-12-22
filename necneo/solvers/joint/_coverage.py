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


def _cuts(tube, jacket):
    """Return panel edges, the jacket intervals and any missing cut planes."""
    edges = np.r_[0.0, np.cumsum(tube.length, dtype=np.longdouble).astype(float)]
    half = edges[-1] / 2
    start = _distance(jacket.start, 0.0, "start")
    end = _distance(jacket.end, half, "end")
    tol = 64 * np.finfo(float).eps * edges[-1]
    if not 0 <= start < end <= half + tol:
        raise ValueError("jacket requires 0 <= start < end <= half the path length")
    if tube.closed and (start or abs(end - half) > tol):
        raise ValueError("partial jacket coverage requires an open path")
    planes = [half - end, half + end]
    if start:
        planes[1:1] = (half - start, half + start)
    if (np.diff(planes) <= 2 * tol).any():
        raise ValueError("unresolved jacket cut planes")
    indices, missing = [], []
    for plane in planes:
        i = int(np.argmin(abs(edges - plane)))
        indices.append(i)
        if abs(edges[i] - plane) > tol:
            missing.append(plane)
    return edges, tuple(zip(indices[::2], indices[1::2], strict=True)), missing


def align_jacket(body, jacket):
    """Insert panel boundaries at the physical jacket cuts before preparation.

    Give one RoundTube, one Port or a sequence of Ports sharing one tube.
    Return the same kind of geometry, using a tuple for multiple ports.
    The metal, angular order and voltage gradients stay fixed. The two
    distances start and end are measured from the path midpoint, along
    the centerline in either direction. Omit them for complete coverage.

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
            round._nodes(len(index)),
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
        result.append(Port(refined, mesh._readonly(drive[index])))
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


def subpath(tube, start, stop):
    """Keep the original transported frame on every panel of the interval."""
    if start == 0 and stop == tube.panels:
        return tube
    part = slice(start, stop)
    return replace(
        tube,
        origin=tube.origin[part],
        tangent=tube.tangent[part],
        e1=tube.e1[part],
        e2=tube.e2[part],
        curvature=tube.curvature[part],
        length=tube.length[part],
        section=tube.section[part] - tube.section[start],
        joint=round._nodes(stop - start),
    )
