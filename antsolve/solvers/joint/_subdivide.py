"""Insert axial cuts on a routed tube without changing the metal or voltage gradient."""

from collections.abc import Sequence
from dataclasses import replace

import numpy as np
import torch

from . import mesh, round
from .types import Port


def split(body, pieces):
    """Apply a partition in parent-panel coordinates to a tube and all its drives."""
    multiple = isinstance(body, (tuple, list))
    ports = tuple(body) if multiple else (body,) if isinstance(body, Port) else ()
    if multiple and (not ports or not all(isinstance(p, Port) for p in ports)):
        raise TypeError("expected a nonempty sequence of Ports")
    if any(p.surface is not ports[0].surface for p in ports):
        raise ValueError("all ports must share a single RoundTube")
    tube = round.snapshot(ports[0].surface if ports else body)
    partition = pieces(tube)
    if partition is None:
        refined = tube
        index = np.arange(tube.panels)
    else:
        index, start, length = partition
        refined = round.snapshot(
            round.RoundTube(
                tube.a,
                tube.m,
                *tube.frame(index, start),
                tube.curvature[index],
                length,
                tube.section[index],
                round._nodes(len(index), tube.closed),
            )
        )
    if not ports:
        return refined
    result = []
    for port in ports:
        drive = mesh.coordinates(port.drive, name="drive")
        if drive.shape != (tube.panels,):
            raise ValueError("expected an axial voltage gradient on each panel")
        result.append(replace(port, surface=refined, drive=mesh._readonly(drive[index])))
    return tuple(result) if multiple else result[0]


def _children(tube, factors):
    n = tube.panels
    if isinstance(factors, (np.ndarray, torch.Tensor)):
        if factors.shape not in ((), (n,)):
            raise ValueError("expected one factor or one factor per tube panel")
        if isinstance(factors, torch.Tensor) and (
            factors.device.type != "cpu" or factors.layout != torch.strided or factors.requires_grad
        ):
            raise ValueError("use fixed, dense subdivision factors on the CPU")
        factors = factors.tolist()
    if isinstance(factors, Sequence) and not isinstance(factors, (str, bytes)):
        if len(factors) != n:
            raise ValueError("expected one factor per tube panel")
        counts = [round._count(c, "factor") for c in factors]
    else:
        counts = [round._count(factors, "factor")] * n
    # Check the total as a Python integer before repeating any panel storage.
    size = round._count(sum(counts), "panels after subdivision")
    if size == n:
        return None
    counts = np.asarray(counts, dtype=np.int64)
    index = np.repeat(np.arange(n), counts)
    local = np.arange(size) - (np.cumsum(counts) - counts)[index]
    return index, local / counts[index], tube.length[index] / counts[index]


def subdivide_tube(body, factors=2):
    """Split each tube panel into equal lengths, preserving every existing cut.

    Give a RoundTube, a Port or ports sharing one tube. Return a fresh
    geometry of the same kind, using a tuple for several ports. Pass
    one positive integer for the whole tube or one per panel in path
    order. A factor of 1 keeps the existing panel. Angles, section
    labels and the physical support of each voltage drive stay fixed.
    To compare two solutions, prepare the new geometry separately.
    """
    return split(body, lambda tube: _children(tube, factors))
