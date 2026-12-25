"""Bind live dimensions and expose design measurements without any basis data."""

from collections.abc import Mapping
from dataclasses import dataclass, replace
from itertools import pairwise

import torch

from ..design.mesh import _check_clearance
from ..design.physical import PerfectGround, SeriesLoad, Soil, Wire, _live_radius
from ..design.solver import Solution, _inputs, _nec2
from ..kernels import NEC2, somnec
from . import passivity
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

    def exterior_fields(self, points_m):
        (response,) = self.responses
        if hasattr(response, "exterior_fields"):
            return response.exterior_fields(points_m)
        return self.near_fields(points_m)

    def near_fields(self, points_m):
        (response,) = self.responses
        return response.near_field(points_m, "E"), response.near_field(points_m, "H")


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
    wires: Mapping[str, Wire],
    source,
    *,
    frequency_hz,
    mesh,
    max_length_m,
    ground,
    ground_model,
    loads,
    subdivisions: Subdivisions,
    dielectrics=None,
) -> Solution:
    layout, mesh, hz = _inputs(
        wires, source, frequency_hz=frequency_hz, mesh=mesh, max_length_m=max_length_m
    )
    if dielectrics is not None and not isinstance(dielectrics, Mapping):
        raise ValueError("dielectrics must map names to (surface, relative permittivity)")
    if mesh.round_orders or dielectrics:
        if solver.name != "default":
            raise ValueError("round surfaces and dielectrics require the default solver")
        if ground is not None or ground_model is not None or loads or subdivisions != 1:
            raise ValueError("surface designs require free space, no loads and subdivisions=1")
        if hz.ndim or _live_radius(frequency_hz):
            raise ValueError("surface designs require one fixed frequency")
        from .joint import _design

        return _design.solve(solver, wires, source, layout, mesh, hz, dielectrics or {})
    if ground is not None and not isinstance(ground, (PerfectGround, Soil)):
        raise ValueError("ground must be PerfectGround, Soil or None")
    if ground_model is not None:
        if not isinstance(ground, Soil):
            raise ValueError("ground_model requires Soil")
        if not isinstance(ground_model, str) or ground_model not in ("reflection", "sommerfeld"):
            raise ValueError("ground_model must be 'reflection' or 'sommerfeld'")
    elif isinstance(ground, Soil):
        ground_model = "reflection"
    full_soil = ground_model == "sommerfeld"
    if full_soil and (
        hz.requires_grad or torch.autograd.forward_ad.unpack_dual(hz).tangent is not None
    ):
        raise ValueError(
            "Sommerfeld ground requires fixed frequencies. Use ground_model='reflection' for frequency derivatives."
        )
    legs = tuple(mesh._legs())
    sampling = Sampling.from_counts(tuple(n for _, _, n in legs), subdivisions)
    # Validate the exact same physical layout and cuts before choosing the
    # batched historical calculation or a per-frequency preparation.
    if (
        solver._native_factors(subdivisions)
        and not loads
        and not full_soil
        and not isinstance(ground, PerfectGround)
    ):
        return _nec2(layout, mesh, hz, ground=ground, subdivisions=subdivisions)
    if ground is not None:
        _check_clearance(layout)
    body = Wires(
        layout.xyz, tuple(e for _, e, _ in legs), tuple(layout.radii[name] for name, _, _ in legs)
    )
    sampling = replace(sampling, corner_joints=mesh.corner_joints)
    stop = mesh.segment_count
    drive = Voltage(len(legs) - 1, layout.peak_v)
    snapshot, active = layout.snapshot()
    fixed, components = _attachments(wires, source, snapshot, active, mesh, loads)
    conditions = Conditions(loads=components, ground=ground, jump_positions=())

    def at(f):
        medium = conditions
        if full_soil:
            # A physical sweep has no shared deck state. Every frequency
            # owns a table for its own complex relative permittivity.
            table = somnec.generate(ground.epsilon_r, ground.conductivity_s_per_m, f.item() / 1e6)
            medium = replace(conditions, sommerfeld_table=table)
        system = solver.prepare(body, sampling, f, conditions=medium)
        return excite(system, (drive,), sampling)

    responses = tuple(at(f) for f in hz.flatten())
    feed = torch.stack([r.port_currents_a[0] for r in responses]).reshape(hz.shape)
    currents = torch.stack([r.segment_currents_a for r in responses]).reshape(*hz.shape, stop)
    loss = torch.stack([r.loss_w for r in responses]).reshape(hz.shape) if fixed else None
    solution = Solution(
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
        _ground_model=ground_model,
    )
    if solver.name == "default" and isinstance(ground, Soil):
        with torch.no_grad():
            for r, f, p in zip(
                responses, hz.flatten(), solution.accepted_power_w.flatten(), strict=True
            ):
                if passivity.check(
                    r, layout.coords, p.item(), f.item() / 1e6, sommerfeld=full_soil
                ):
                    break
    return solution
