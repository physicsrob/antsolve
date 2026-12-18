"""Bind live dimensions and expose design measurements without any basis data."""

from collections.abc import Mapping
from dataclasses import dataclass, replace
from itertools import pairwise

import torch

from necneo import design
from necneo.design.mesh import _check_clearance
from necneo.design.physical import PerfectGround, SeriesLoad, _live_radius
from necneo.design.solver import Solution, _inputs, _nec2
from necneo.kernels import NEC2

from .problem import (
    Conditions,
    Response,
    Sampling,
    Series,
    Subdivisions,
    Voltage,
    Wires,
    excite,
    far_field,
)


@dataclass(frozen=True, eq=False, slots=True)
class _WireFields:
    """Batch single-frequency responses for the shared design measurements."""

    responses: tuple[Response, ...]
    shape: torch.Size
    batch_size = 128

    def far_field(self, theta_rad, phi_rad):
        values = [far_field(r, theta_rad, phi_rad) for r in self.responses]
        et, ep = zip(*values, strict=True)
        shape = self.shape + theta_rad.shape
        return torch.stack(et).reshape(shape), torch.stack(ep).reshape(shape)

    def near_fields(self, points_m):
        (response,) = self.responses
        return response.near_field(points_m, "E"), response.near_field(points_m, "H")


def installed(name: str, subdivisions: Subdivisions, wires, source, **options) -> Solution:
    if name != "nec2":
        raise ValueError("the installed calculation requires NEC-2")
    return _nec2(wires, source, subdivisions=subdivisions, **options)


def _attachments(wires, source, snapshot, active, mesh, loads):
    """Resolve point identity in mesh order and bind each component to the snapshot."""
    if not loads:
        return (), ()
    spans = {}
    leg = 0
    for route in mesh.routes:
        if route.wire is None:
            original, frozen = (source.minus, source.plus), (active.minus, active.plus)
        else:
            original, frozen = wires[route.wire].points, snapshot[route.wire].points
        for (a, b), (start, end) in zip(pairwise(original), pairwise(frozen), strict=True):
            spans[id(a), id(b)] = leg, start, end
            spans[id(b), id(a)] = leg, end, start
            leg += 1
    fixed, components = [], []
    for load in loads:
        if not isinstance(load, SeriesLoad):
            raise ValueError("loads must contain SeriesLoad objects")
        key = id(load.a), id(load.b)
        if key not in spans:
            raise ValueError(
                "a series load must share both Points of one wire leg or the voltage span"
            )
        leg, a, b = spans[key]
        fixed.append(replace(load, a=a, b=b))
        components.append(Series(leg, load.resistance_ohm, load.inductance_h, load.capacitance_f))
    return tuple(fixed), tuple(components)


def solve(
    solver,
    wires: Mapping[str, design.Wire],
    source,
    *,
    frequency_hz,
    mesh,
    max_length_m,
    ground,
    loads,
    subdivisions: Subdivisions,
) -> Solution:
    layout, mesh, hz = _inputs(
        wires, source, frequency_hz=frequency_hz, mesh=mesh, max_length_m=max_length_m
    )
    if ground is not None:
        if not isinstance(ground, (PerfectGround, design.Soil)):
            raise ValueError("ground must be PerfectGround, Soil or None")
        _check_clearance(layout)

    if solver._requires_uniform_radius:
        if len(set(layout.radius_m.values())) != 1:
            raise ValueError(f"{solver.name} requires equal wire radii")
        # Independent parameters that happen to agree at one iterate would
        # give derivatives in directions outside this method's domain.
        inputs = [wire.radius for wire in wires.values()]
        if source.radius is not None:
            inputs.append(source.radius)
        if any(map(_live_radius, inputs)) and any(r is not inputs[0] for r in inputs):
            raise ValueError(f"{solver.name} needs one shared trainable radius")

    legs = tuple(
        (r.wire, ends, n)
        for r in mesh.routes
        for ends, n in zip(pairwise(r.joints), r.counts, strict=True)
    )
    body = Wires(
        layout.xyz, tuple(e for _, e, _ in legs), tuple(layout.radii[name] for name, _, _ in legs)
    )
    sampling = Sampling.from_counts(tuple(n for _, _, n in legs), subdivisions)
    stop = mesh.segment_count
    drive = Voltage(len(legs) - 1, layout.peak_v)
    snapshot, active = layout.snapshot()
    fixed, components = _attachments(wires, source, snapshot, active, mesh, loads)
    conditions = Conditions(loads=components, ground=ground)
    responses = tuple(
        excite(solver.prepare(body, sampling, f, conditions=conditions), (drive,), sampling)
        for f in hz.flatten()
    )
    feed = torch.stack([r.port_currents_a[0] for r in responses]).reshape(hz.shape)
    currents = torch.stack([r.segment_currents_a for r in responses]).reshape(*hz.shape, stop)
    loss = torch.stack([r.loss_w for r in responses]).reshape(hz.shape) if fixed else None
    return Solution(
        mesh,
        snapshot,
        active,
        ground,
        hz,
        feed,
        currents,
        _WireFields(responses, hz.shape),
        _profile=NEC2,
        _solver=solver.name,
        _subdivisions=subdivisions,
        _loads=fixed,
        _load_loss_w=loss,
    )
