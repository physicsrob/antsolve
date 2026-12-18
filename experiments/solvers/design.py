"""Bind live dimensions and expose design measurements without any basis data."""

from collections.abc import Mapping
from dataclasses import dataclass
from itertools import pairwise

import torch

from necneo import design
from necneo.design.mesh import _initial_mesh, _layout_for_mesh
from necneo.design.physical import _layout, _live_radius
from necneo.design.solver import _finite, _real
from necneo.kernels import NEC2

from .problem import Response, Sampling, Subdivisions, Voltage, Wires, excite, far_field


@dataclass(frozen=True, eq=False, repr=False)
class Solution:
    """Same caller-facing measurements for each solver. Tensors retain gradients."""

    solver: str
    subdivisions: Subdivisions
    mesh: design.Mesh
    source: design.Voltage
    ground: design.Soil | None
    _wires: dict[str, design.Wire]
    _hz: torch.Tensor
    _feed: torch.Tensor
    _currents: torch.Tensor
    _responses: tuple[Response, ...] | design.Solution

    @property
    def wires(self):
        return self._wires.copy()

    @property
    def frequency_hz(self):
        return self._hz.clone()

    @property
    def voltage_v(self):
        return complex(self.source.peak_v)

    @property
    def feed_current_a(self):
        return self._feed.clone()

    @property
    def segment_currents_a(self):
        return self._currents.clone()

    @property
    def impedance_ohm(self):
        return _finite(self.voltage_v / self._feed, "impedance")

    @property
    def accepted_power_w(self):
        return _finite(0.5 * (self.voltage_v * self._feed.conj()).real, "accepted power")

    def far_field(self, *, azimuth_deg, elevation_deg):
        if isinstance(self._responses, design.Solution):
            return self._responses.far_field(azimuth_deg=azimuth_deg, elevation_deg=elevation_deg)
        try:
            az, el = torch.broadcast_tensors(
                _real(azimuth_deg, "azimuth_deg"), _real(elevation_deg, "elevation_deg")
            )
        except RuntimeError as exc:
            raise ValueError("incompatible azimuth and elevation shapes") from exc
        if (el.abs() > 90).any():
            raise ValueError("expected free-space elevations in [-90, 90] degrees")
        theta = (90 - el.flatten()) * NEC2.radians_per_degree
        phi = az.flatten() * NEC2.radians_per_degree
        values = []
        for response in self._responses:
            chunks = [
                far_field(response, t, p)
                for t, p in zip(theta.split(128), phi.split(128), strict=True)
            ]
            values.append(tuple(torch.cat(items) for items in zip(*chunks, strict=True)))
        shape = self._hz.shape + az.shape
        et, ep = (torch.stack(axis).reshape(shape) for axis in zip(*values, strict=True))
        return _finite(et, "theta field"), _finite(ep, "phi field")

    def gain(self, *, azimuth_deg, elevation_deg):
        power = self.accepted_power_w
        if (power <= 0).any():
            raise ValueError("gain needs finite positive accepted power")
        et, ep = self.far_field(azimuth_deg=azimuth_deg, elevation_deg=elevation_deg)
        density = (et.abs().square() + ep.abs().square()) / (2 * NEC2.eta)
        power = power.reshape(power.shape + (1,) * (density.ndim - power.ndim))
        return _finite(2 * NEC2.two_pi * density / power, "gain")


def installed(name, subdivisions, wires, source, **options):
    if isinstance(subdivisions, tuple) and isinstance(options["mesh"], design.Mesh):
        if len(subdivisions) != options["mesh"].segment_count:
            raise ValueError("subdivisions needs one count per input interval")
    result = design.solve(wires, source, **options)
    if isinstance(subdivisions, tuple) and len(subdivisions) != result.mesh.segment_count:
        raise ValueError("subdivisions needs one count per input interval")
    return Solution(
        name,
        subdivisions,
        result.mesh,
        result.source,
        result.ground,
        result.wires,
        result.frequency_hz,
        result.feed_current_a,
        result.segment_currents_a,
        result,
    )


def solve(
    solver,
    wires: Mapping[str, design.Wire],
    source,
    *,
    frequency_hz,
    mesh,
    max_length_m,
    ground,
    subdivisions,
):
    if ground is not None:
        raise ValueError(f"{solver.name} wire experiment requires free space")
    hz = _real(frequency_hz, "frequency_hz").clone()
    if hz.ndim > 1 or (hz <= 0).any():
        raise ValueError("frequency_hz needs a positive scalar or vector")
    if mesh is None:
        layout = _layout(wires, source)
        if max_length_m is None:
            max_length_m = NEC2.speed_mhz * 1e6 / (40 * hz.detach().max().item())
        mesh = _initial_mesh(layout, max_length_m, None, 1)
    else:
        if max_length_m is not None:
            raise ValueError("choose a fixed mesh or an initial maximum length")
        layout = _layout_for_mesh(wires, source, mesh)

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
        solver.name, subdivisions, mesh, active, None, snapshot, hz, feed, currents, responses
    )
