"""Refine axial currents beside the panel. Keep the wall, drive and bends fixed."""

from dataclasses import replace

import numpy as np


def subdivisions(counts):
    i = np.repeat(np.arange(len(counts)), counts)
    offset = np.arange(len(i)) - np.repeat(np.cumsum(counts) - counts, counts)
    return i, offset / counts[i]


def surface_port(port):
    tube = port.surface
    # Only split sections 8 and 18, the central straights on the guide mesh.
    center = tube.origin[:, 2] + 0.5 * tube.length * tube.tangent[:, 2]
    within = np.isin(tube.section, (8, 18))
    count = np.ones(tube.panels, int)
    count[within & (center < 6.74)] = 2
    count[within & (center < 5.48)] = 4
    count[within & (center < 4.22)] = 8
    if tuple(np.bincount(count)[[2, 4, 8]]) != (2, 2, 4):
        raise ValueError("guide straight sections changed")
    i, x = subdivisions(count)
    # No split panel is curved. The tube retains its original transverse frame.
    origin = tube.origin[i] + (x * tube.length[i])[:, None] * tube.tangent[i]
    seams = np.arange(len(i) + 1, dtype=np.int64)
    seams[0] = seams[-1] = -1
    refined = replace(
        tube,
        origin=origin,
        tangent=tube.tangent[i],
        e1=tube.e1[i],
        e2=tube.e2[i],
        curvature=tube.curvature[i],
        length=tube.length[i] / count[i],
        section=tube.section[i],
        joint=np.column_stack((seams[:-1], seams[1:])),
    )
    return replace(port, surface=refined, drive=port.drive[i])


def centerline(wire):
    within = np.isin(wire.sections, (2, 6))
    count = np.ones(len(wire.length), int)
    # Only split full-sized interior segments. Keep grading at the bends.
    eligible = within & (wire.length > 0.15)
    count[eligible & (wire.med[:, 2] < 5.5)] = 2
    count[eligible & (wire.med[:, 2] < 4.5)] = 4
    i, x = subdivisions(count)
    nodes = np.vstack((wire.nodes[i] + x[:, None] * wire.vector[i], wire.nodes[-1]))
    return replace(wire, nodes=nodes, sections=wire.sections[i])
