"""Bind live dimensions and expose design measurements without any basis data."""

from collections.abc import Mapping
from dataclasses import dataclass
from itertools import pairwise

import torch

from necneo import design
from necneo.design.physical import _live_radius
from necneo.design.solver import Solution, _inputs, _nec2
from necneo.kernels import NEC2

from .problem import Response, Sampling, Subdivisions, Voltage, Wires, excite, far_field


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


def solve(
    solver,
    wires: Mapping[str, design.Wire],
    source,
    *,
    frequency_hz,
    mesh,
    max_length_m,
    ground,
    subdivisions: Subdivisions,
) -> Solution:
    if ground is not None:
        raise ValueError(f"{solver.name} wire experiment requires free space")
    layout, mesh, hz = _inputs(
        wires, source, frequency_hz=frequency_hz, mesh=mesh, max_length_m=max_length_m
    )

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
    responses = tuple(
        excite(solver.prepare(body, sampling, f), (drive,), sampling) for f in hz.flatten()
    )
    feed = torch.stack([r.port_currents_a[0] for r in responses]).reshape(hz.shape)
    currents = torch.stack([r.segment_currents_a for r in responses]).reshape(*hz.shape, stop)
    snapshot, active = layout.snapshot()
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
        _has_loads=False,
    )
