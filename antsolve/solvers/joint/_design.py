"""Connect the physical design API to the coupled current equations."""

from dataclasses import replace
import math

import numpy as np
import torch

from ...design.physical import _distance, _live_radius
from ...design.solver import Solution
from ...kernels import NEC2
from ..problem import Conditions, Sampling, Voltage, Wires
from . import _coupled, _routes
from ._combined import Fields
from .round import current


def _fixed(wires, source, names):
    """Check the inputs before a cast or no_grad could hide a live dimension."""
    for name in names:
        part = source if name is None else wires[name]
        points = (part.minus, part.plus) if name is None else part.points
        if _live_radius(part.radius) or any(
            _live_radius(x) for p in points for x in (p.x, p.y, p.z)
        ):
            raise ValueError("round surfaces require fixed endpoints and radii")


def _separation(layout, wires, surfaces):
    # The physical contact check already ran. Exclude the narrow-gap regime
    # where current crowds on the wire's near side even with good power balance.
    xyz = np.asarray(layout.coords)
    for name, (a, b), _ in wires:
        for other, (c, d), _ in surfaces:
            # Allow for the rounding of translated coordinates, as the contact check does.
            ends = xyz[a], xyz[b], xyz[c], xyz[d]
            limit = layout.radius_m[other] + 2 * layout.radius_m[name]
            if _distance(*ends) <= limit + 4 * math.ulp(np.max(np.abs(ends))):
                raise ValueError(
                    f"too little clearance between {name or 'voltage span'} and "
                    f"{other or 'voltage span'} for a wire model. Use round surfaces on both."
                )


def _prepare(solver, layout, mesh, legs, hz):
    if not legs:
        return None, None
    # Number only wire joints, preserving the original corner decisions.
    nodes = dict.fromkeys(j for _, ends, _ in legs for j in ends)
    index = {j: i for i, j in enumerate(nodes)}
    body = Wires(
        tuple(layout.xyz[j] for j in nodes),
        tuple((index[a], index[b]) for _, (a, b), _ in legs),
        tuple(layout.radii[name] for name, _, _ in legs),
    )
    cuts = Sampling.from_counts(tuple(n for _, _, n in legs), 1)
    if mesh.corner_joints is not None:
        corners = tuple(index[j] for j in mesh.corner_joints if j in index)
        cuts = replace(cuts, corner_joints=corners)
    system = solver.prepare(body, cuts, hz, conditions=Conditions(jump_positions=()), retain=True)
    drive = Voltage(len(legs) - 1, layout.peak_v) if legs[-1][0] is None else None
    return system, drive


def _currents(result, tubes, mesh):
    """Restore the drawing's leg order and direction, including the active span."""
    indices, currents = [], []
    for tube, body in zip(tubes, result.bodies):
        panel = torch.tensor(tube.segments, dtype=torch.int64, device="cpu")
        indices.append(panel.abs() - 1)
        currents.append(current(body, np.arange(len(panel)), 0.5) * panel.sign())
    if result.wire is not None:
        occupied = torch.zeros(mesh.segment_count, dtype=torch.bool, device="cpu")
        for ix in indices:
            occupied[ix] = True
        indices.append(torch.where(~occupied)[0])
        currents.append(result.wire.segment_currents_a)
    return torch.cat(currents)[torch.cat(indices).argsort()]


def solve(solver, wires, source, layout, mesh, hz, dielectrics):
    # Read the mapping once, so names and bodies cannot follow different traversals.
    dielectrics = {name: dielectrics[name] for name in dielectrics}
    if any(not isinstance(n, str) or not n or n in wires for n in dielectrics):
        raise ValueError("each dielectric needs a nonempty name distinct from the wire names")
    names = set(dict(mesh.round_orders))
    if any(set(layout.joints[n]) & set(layout.joints[None]) for n in names):
        names.add(None)
    _fixed(wires, source, names)
    legs = tuple(mesh._legs())
    wires_only = tuple(leg for leg in legs if leg[0] not in names)
    _separation(layout, wires_only, tuple(leg for leg in legs if leg[0] in names))
    tubes = _routes.lower(layout, mesh)
    system, drive = _prepare(solver, layout, mesh, wires_only, hz)
    result = _coupled.solve(
        system, drive, tubes, dielectrics, hz.item(), layout.peak_v,
        max_matrix_bytes=solver._max_matrix_bytes,
    )
    snapshot, active = layout.snapshot()
    return Solution(
        mesh, snapshot, active, None, hz, result.feed, _currents(result, tubes, mesh),
        Fields(result.wire, result.bodies, result.incident, result.k, tuple(dielectrics)),
        _profile=NEC2, _solver=solver.name, _subdivisions=1,
    )
