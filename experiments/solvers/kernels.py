"""Private adapters for two existing formulations with sinusoidal wire currents."""

from copy import copy
from dataclasses import dataclass, replace
from itertools import accumulate, groupby
from time import process_time

import torch

from experiments.galerkin import observe, sinusoidal
from necneo import Model, Wire
from necneo.design import MeshContactError
from necneo.design.physical import PerfectGround
from necneo.kernels import NEC2, Geometry, Plan, fields
from necneo.kernels.extension import Dense

from . import loading
from .problem import Conditions, Sampling, Voltage, Wires


def _xyz(point):
    return tuple(v.item() for v in point.detach().unbind())


def _wire_plan(
    wires: Wires,
    sampling: Sampling,
    hz: float | torch.Tensor,
    conditions: Conditions = Conditions(),
):
    """Keep one kernel span until the child length changes. Never rerun GE."""
    points = list(wires.points_m)
    coordinates = list(map(_xyz, points))
    seen = set(coordinates)
    if len(seen) != len(points):
        raise MeshContactError("unconnected wire joints coincide")
    spans, starts, ends, radii = [], [], [], []
    index = 0
    for (start, end), radius, count in zip(wires.ends, wires.radii_m, sampling.counts, strict=True):
        a = start
        stop = 0
        for parts, group in groupby(sampling.parts[index : index + count]):
            length = sum(1 for _ in group)
            stop += length
            b = end
            if stop < count:
                # A new span boundary is an internal point of this leg.
                # Equal coordinates must never turn it into another leg's joint.
                point = torch.lerp(points[start], points[end], stop / count)
                coords = _xyz(point)
                if coords in seen:
                    raise MeshContactError("new contact at an internal wire boundary")
                seen.add(coords)
                b = len(points)
                points.append(point)
                coordinates.append(coords)
            spans.append(
                Wire(
                    len(spans) + 1,
                    length * parts,
                    coordinates[a],
                    coordinates[b],
                    radius.detach().item(),
                )
            )
            starts.append(points[a])
            ends.append(points[b])
            radii.append(radius)
            a = b
        index += count
    ground = conditions.ground
    environment = {}
    if isinstance(ground, PerfectGround):
        environment = dict(ground=1)
    elif ground is not None:
        environment = dict(
            ground=2 if conditions.sommerfeld_table is not None else 0,
            soil=(ground.epsilon_r, ground.conductivity_s_per_m),
        )
    # A deck already has a fixed host frequency. Use the same wavelength
    # calculation as its report geometry. Live design tensors keep their graph.
    live = hz if torch.is_tensor(hz) else None
    model = Model(
        tuple(spans),
        (),
        (live.detach().item() if live is not None else hz) / 1e6,
        ge=int(conditions.plane_connections),
        ek=conditions.extended_kernel,
        **environment,
    )
    plan = Plan(model, kh=conditions.cutoff_wavelengths, ground_table=conditions.sommerfeld_table)
    geometry = plan.geometry(
        starts=torch.stack(starts),
        ends=torch.stack(ends),
        radii=torch.stack(radii),
        frequency_hz=live,
    )
    return plan, geometry


def _samples(geometry, abc, sampling, hz):
    """Sample I and its derivative at each original center.

    For even subdivision evaluate both one-sided traces at the new boundary.
    Averaging adjacent *center* values would sample two different positions.
    """
    a, b, c = abc
    j = 1j / (hz * geometry.wavelength)
    if max(sampling.parts) == 1:
        return a + c, j * b
    offsets = tuple(accumulate(sampling.parts, initial=0))
    left = [i + (k - 1) // 2 for i, k in zip(offsets[:-1], sampling.parts, strict=True)]
    right = [i + k // 2 for i, k in zip(offsets[:-1], sampling.parts, strict=True)]
    indices = torch.tensor([left, right], device="cpu")
    side = (indices[0] != indices[1]) * geometry.length.new_tensor([[1.0], [-1.0]])
    phase = side * (NEC2.two_pi / 2) * geometry.length[indices]
    sn, cs = phase.sin(), phase.cos()
    current = a[indices] + b[indices] * sn + c[indices] * cs
    charge = j * (b[indices] * cs - c[indices] * sn)
    return current.mean(0), charge.mean(0)


@dataclass(frozen=True, eq=False)
class _Response:
    port_currents_a: torch.Tensor
    segment_currents_a: torch.Tensor
    line_charge_c_per_m: torch.Tensor
    loss_w: torch.Tensor
    multiply_loaded: bool
    _plan: Plan
    _geometry: Geometry
    _abc: tuple[torch.Tensor, ...]
    _integrated: bool
    _magnetic_via_curl: bool

    def far_field(self, theta_rad, phi_rad):
        if self._integrated:
            et, ep = observe.field(self._geometry, theta_rad, phi_rad, abc=self._abc).unbind(-1)
            if self._plan.ground != -1:
                g = self._geometry
                flip = g.center.new_tensor([1.0, 1.0, -1.0])
                image = replace(g, center=g.center * flip, direction=g.direction * flip)
                it, ip = observe.field(image, theta_rad, phi_rad, abc=self._abc).unbind(-1)
                if self._plan.ground == 0:
                    tm, te = self._plan.reflection(g, theta_rad.cos())
                    it, ip = tm * it, te * ip
                et, ep = et - it, ep - ip
            return et, ep
        return self._plan.field(self._geometry, self._abc, theta_rad, phi_rad)

    def near_field(self, points_m, kind):
        # Collocation retains its kernel, cutoff, and image settings.
        # Integrated testing has no distant-pair KH approximation. A shallow
        # copy retains the bound ground settings without changing the plan.
        plan = self._plan
        if self._integrated:
            plan = copy(plan)
            plan.kh = None
        e, h = fields(
            self._geometry,
            self._abc,
            points_m,
            only=kind,
            dx_ground_h=self._magnetic_via_curl,
            plan=plan,
        )
        return e if kind == "E" else h


class _WireSystem:
    """Prepare without sources, then apply any supported voltage vector."""

    integrated = False

    def __init__(
        self,
        wires: Wires,
        sampling: Sampling,
        frequency_hz: float | torch.Tensor,
        *,
        conditions: Conditions = Conditions(),
    ):
        start = process_time()
        self.conditions = conditions
        self.plan, self.geometry = _wire_plan(wires, sampling, frequency_hz, conditions)
        self.sampling = sampling
        self.hz = frequency_hz
        if self.integrated and conditions.sommerfeld_table is not None:
            raise ValueError("the integrated wire kernel does not support GN 2")
        if self.integrated and (conditions.extended_kernel or conditions.cutoff_wavelengths != 1.0):
            raise ValueError("the integrated wire kernel does not support EK or nondefault KH")
        self.loads = loading.prepare(
            conditions.loads, sampling, self.geometry, integrated=self.integrated
        )
        matrix = self._assemble()
        filled = process_time()
        self.factors = Dense.factor(matrix)
        self.fill_seconds = filled - start
        self.factor_seconds = process_time() - filled

    def excite(self, sources: tuple[Voltage, ...]):
        voltage = self.plan.voltage.new_zeros(self.plan.n)
        ports = tuple((s, voltage.new_tensor(w)) for s, w in self.sampling.weights(sources))
        for source, (s, weights) in zip(sources, ports, strict=True):
            voltage[s] += source.peak_v * weights
        abc, terminal = self._drive(voltage)
        currents, charge = _samples(self.geometry, abc, self.sampling, self.hz)
        feeds = torch.stack([(terminal[s] * w).sum() for s, w in ports])
        if not all(torch.isfinite(x).all() for x in abc):
            raise ArithmeticError("nonfinite wire solution")
        # An empty sum preserves a differentiable zero on unloaded structures.
        loss = terminal.real[:0].sum() if self.loads is None else self.loads.loss_w(terminal, abc)
        if not torch.isfinite(loss):
            raise ArithmeticError("nonfinite load power")
        warning = self.loads is not None and self.loads.multiply_loaded
        return _Response(
            feeds,
            currents,
            charge,
            loss,
            warning,
            self.plan,
            self.geometry,
            abc,
            self.integrated,
            self.conditions.magnetic_via_curl,
        )


class Collocation(_WireSystem):
    def _assemble(self):
        self.basis = self.plan.basis(self.geometry)
        if self.loads is not None:
            return self.loads.collocation(self.plan, self.geometry, self.basis)
        return self.plan.assemble(self.geometry, self.basis)

    def _drive(self, voltage):
        coeff = self.factors.solve(self.plan.rhs(self.geometry, voltage))
        abc = self.plan.currents(self.geometry, self.basis, coeff)
        return abc, abc[0] + abc[2]


class Integrated(_WireSystem):
    integrated = True

    def _assemble(self):
        if not torch.all(self.geometry.radius == self.geometry.radius[0]):
            raise ValueError("the Galerkin study requires equal wire radii")
        self.trial = sinusoidal._trial(self.plan, self.geometry)
        matrix, self.mean = sinusoidal.galerkin_matrix(self.plan, self.geometry, self.trial)
        if self.loads is not None:
            return self.loads.galerkin(matrix, self.mean, self.trial)
        return matrix

    def _drive(self, voltage):
        coeff = self.factors.solve(self.mean.mH @ voltage)
        center, b, c = (self.trial @ coeff).unbind(1)
        return (center - c, b, c), self.mean @ coeff
