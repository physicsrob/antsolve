"""Private adapters for two existing formulations with sinusoidal wire currents."""

from dataclasses import dataclass, fields as record_fields, replace
from time import process_time

import torch

from ..design.physical import PerfectGround
from ..kernels import NEC2, Geometry, Plan, exterior, fields, ground_wave, mixed, terrain
from ..kernels.domain import MeshContactError
from ..kernels.extension import Dense
from ..kernels.incident import plane_rhs
from ..kernels.profile import NEC2_CUTOFF
from ..model import Model, Wire
from . import discontinuity, ends as rims, loading, sinusoidal, surfaces
from .fields import field as integrated_field
from .integrals import assembly, blocked
from .problem import Conditions, Multiport, Sampling, Voltage, Wires
from .resources import check_matrix


def _xyz(point):
    return tuple(v.item() for v in point.detach().unbind())


def _position(coords):
    return "(" + ", ".join(format(x, ".9g") for x in coords) + ") m"


def _active_intervals(plan, geometry, starts, ends, radii):
    """Mark intervals whose own coordinates or radius may be differentiable.

    Return None unless ordinary reverse mode sees both moving and fixed
    kernel spans over a fixed Sommerfeld soil at a fixed wavelength. A span
    takes its ends from the two endpoints of its own leg, at fixed fractions,
    and its radius from that leg, so every cut of a fixed leg stays fixed. A
    leg sharing a moving joint is itself moving. The mask describes raw
    interval geometry only. The basis, loads and currents that couple
    neighbors are applied later and are not pruned.
    """
    if plan.sommerfeld is None or not torch.is_grad_enabled():
        return None
    # Inside a torch.func transform, an input of an enclosing transform
    # reports requires_grad=False although it is not fixed. Never prune
    # there, nor when this torch build cannot answer the question.
    transforming = getattr(torch._C, "_are_functorch_transforms_active", None)
    if transforming is None or transforming():
        return None
    spans = [
        a.requires_grad or b.requires_grad or r.requires_grad
        for a, b, r in zip(starts, ends, radii, strict=True)
    ]
    if all(spans) or not any(spans):
        return None
    # Only a mixed design reaches the remaining checks.
    table = plan.sommerfeld.table
    regions = () if table is None else table.regions
    if geometry.wavelength.requires_grad or any(q.requires_grad for q in regions):
        return None
    # Stacking carries any tangent of a point, radius or frequency here.
    inputs = (*(getattr(geometry, f.name) for f in record_fields(geometry)), *regions)
    if any(torch.autograd.forward_ad.unpack_dual(x).tangent is not None for x in inputs):
        return None
    # plan.wid names the span that owns each interval.
    return torch.tensor(spans, device=plan.wid.device)[plan.wid]


def _wire_plan(
    wires: Wires,
    sampling: Sampling,
    hz: float | torch.Tensor,
    conditions: Conditions = Conditions(),
    *,
    integrated=False,
    saved: Model | None = None,
):
    """Keep one kernel span until the child length changes. Never rerun GE.

    Also return the reverse-mode interval mask of an integrated plan, or None.
    """
    points = list(wires.points_m)
    coordinates = list(map(_xyz, points))
    seen = dict.fromkeys(coordinates, 0)
    if len(seen) != len(points):
        raise MeshContactError("unconnected wire joints coincide")
    spans, starts, ends, radii = [], [], [], []
    index = 0
    legs = zip(wires.ends, wires.radii_m, sampling.counts, strict=True)
    for leg, ((start, end), radius, count) in enumerate(legs, 1):
        a = start
        for length, stop in sampling.spans(index, count):
            b = end
            if stop < 1:
                # A new span boundary is an internal point of this leg.
                # Equal coordinates must never turn it into another leg's joint.
                point = torch.lerp(points[start], points[end], float(stop))
                coords = _xyz(point)
                previous = seen.get(coords)
                if previous is not None:
                    if previous and set(wires.ends[previous - 1]) == {start, end}:
                        raise MeshContactError(
                            f"Resolved wire spans {previous} and {leg} duplicate the same "
                            f"conductor between {_position(coordinates[start])} and {_position(coordinates[end])}. "
                            "Check for repeated or reversed wires."
                        )
                    raise MeshContactError(
                        f"new contact at an internal wire boundary on resolved span {leg} "
                        f"at {_position(coords)}"
                    )
                seen[coords] = leg
                b = len(points)
                points.append(point)
                coordinates.append(coords)
            spans.append(
                Wire(
                    len(spans) + 1,
                    length,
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
            soil=(
                ground
                if isinstance(ground, tuple)
                else (ground.epsilon_r, ground.conductivity_s_per_m)
            ),
        )
    ge = int(conditions.plane_connections)
    if saved is not None and saved.ge == 1 and not ge and environment.get("ground") == 0:
        # GF can reopen a saved image endpoint. The interpreter already
        # rejected new contacts with the plane. The direct model convention
        # (ge=None) leaves ends open over soil and still checks wire contacts.
        ge = None
    # A deck already has a fixed host frequency. Use the same wavelength
    # calculation as its report geometry. Live design tensors keep their graph.
    live = hz if torch.is_tensor(hz) else None
    model = Model(
        tuple(spans),
        (),
        (live.detach().item() if live is not None else hz) / 1e6,
        ge=ge,
        patch_connections=surfaces.contacts(sampling, conditions.patch_connections),
        screen=conditions.screen,
        ek=conditions.extended_kernel,
        **environment,
    )
    cutoff = conditions.cutoff_wavelengths
    if cutoff is not None and not (0 < cutoff < float("inf")):
        raise ValueError("KH must be finite and positive")
    if cutoff is None and not integrated:
        cutoff = NEC2_CUTOFF
    # Retain tight Romberg tolerances for patch coupling and explicit
    # EK and KH projections, which still use the individual basis fields.
    profile = replace(NEC2, romberg_tolerance=1e-9) if integrated else NEC2
    plan = Plan(model, kh=cutoff, profile=profile, ground_table=conditions.sommerfeld_table)
    if not plan.n:
        if not conditions.patches:
            raise ValueError("empty structure")
        return plan, plan.geometry(frequency_hz=live), None
    geometry = plan.geometry(
        starts=torch.stack(starts),
        ends=torch.stack(ends),
        radii=torch.stack(radii),
        frequency_hz=live,
    )
    # Stacking hides which spans can move, so read the separate tensors.
    active = _active_intervals(plan, geometry, starts, ends, radii) if integrated else None
    return plan, geometry, active


def _samples(geometry, abc, sampling, hz):
    """Sample I and its derivative at each original center.

    For even subdivision evaluate both one-sided traces at the new boundary.
    Averaging adjacent *center* values would sample two different positions.
    """
    a, b, c = abc
    j = 1j / (hz * geometry.wavelength)
    if not sampling.parts or max(sampling.parts) == 1:
        return a + c, j * b
    left, right, x, y = zip(*sampling.stations())
    indices = torch.tensor([left, right], device="cpu")
    side = geometry.length.new_tensor([x, y])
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
    _surface: mixed.PatchGeometry | None
    patch_currents_a_per_m: torch.Tensor

    def detached_wire_fields(self):
        """Reuse the wire field projector without building forward-mode tangents."""
        g = self._geometry
        geometry = Geometry(*(getattr(g, f.name).detach() for f in record_fields(g)))
        return replace(self, _geometry=geometry, _abc=tuple(a.detach() for a in self._abc))

    def far_field(self, theta_rad, phi_rad, *, mode=0, cliff=None):
        if self._surface is None:
            return self._wire_field(theta_rad, phi_rad, mode=mode, cliff=cliff)
        pt, pp = mixed.field(
            self._plan,
            self._geometry,
            self._surface,
            self.patch_currents_a_per_m,
            theta_rad,
            phi_rad,
        )
        if not self._plan.n:
            return pt, pp
        et, ep = self._wire_field(theta_rad, phi_rad, mode=mode, cliff=cliff)
        return et + pt, ep + pp

    def _wire_field(self, theta_rad, phi_rad, *, mode=0, cliff=None):
        if self._integrated:
            et, ep = integrated_field(self._geometry, theta_rad, phi_rad, abc=self._abc).unbind(-1)
            if self._plan.ground != -1:
                g = self._geometry
                flip = g.center.new_tensor([1.0, 1.0, -1.0])
                image = replace(g, center=g.center * flip, direction=g.direction * flip)
                factors = (
                    terrain.far(self._plan, g, theta_rad, phi_rad, mode, cliff)
                    if mode >= 2
                    else None
                )
                it, ip = integrated_field(
                    image, theta_rad, phi_rad, abc=self._abc, image_factors=factors
                ).unbind(-1)
                if factors is None and self._plan.ground in (0, 2):
                    tm, te = self._plan.reflection(g, theta_rad.cos())
                    it, ip = tm * it, te * ip
                et, ep = et - it, ep - ip
            return et, ep
        return self._plan.field(
            self._geometry, self._abc, theta_rad, phi_rad, mode=mode, cliff=cliff
        )

    def ground_wave(self, rho_m, phi_rad, height_m):
        return ground_wave.field(
            self._plan,
            self._geometry,
            self._abc,
            rho_m,
            phi_rad,
            height_m,
            space_field=self.far_field if self._integrated else None,
        )

    def exterior_fields(self, points_m):
        return exterior.fields(self._geometry, self._abc, points_m)

    def near_field(self, points_m, kind):
        # The bound plan retains the selected cutoff, endpoint and image rules.
        field = 0
        if self._plan.n:
            e, h = fields(
                self._geometry,
                self._abc,
                points_m,
                only=kind,
                integrated=self._integrated,
                dx_ground_h=self._magnetic_via_curl,
                plan=self._plan,
            )
            field = e if kind == "E" else h
        elif self._plan.ground != -1 and (points_m[:, 2] < 0).any():
            raise ValueError("near-field observation below ground")
        if self._surface is not None:
            field = field + surfaces.near_field(
                self._plan,
                self._geometry,
                self._surface,
                self.patch_currents_a_per_m,
                points_m,
                kind,
                self._magnetic_via_curl,
            )
        return field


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
        reuse=None,
        retain=False,
        max_matrix_bytes=None,
    ):
        start = process_time()
        self.conditions = conditions
        self.sampling = sampling
        if self.integrated:
            sampling = self._layout(wires, sampling, conditions)
        self.cells = sampling
        # Later drives must use the same frequency for charge as for assembly.
        self.hz = frequency_hz.clone() if torch.is_tensor(frequency_hz) else frequency_hz
        self.plan, self.geometry, self._active = _wire_plan(
            wires,
            sampling,
            self.hz,
            conditions,
            integrated=self.integrated,
            saved=None if reuse is None else reuse.saved.model,
        )
        self.surface = None
        if conditions.patches:
            self.surface = mixed.PatchGeometry.from_model(
                conditions.patches, self.geometry.wavelength, self.plan.alg
            )
        self.loads = loading.prepare(
            conditions.loads, sampling, self.geometry, integrated=self.integrated
        )
        restoring = reuse is not None and reuse.unchanged
        if self.integrated:
            self.max_matrix_bytes = max_matrix_bytes
            self._blocked = self._compact()
            check_matrix(
                len(self.sampling.parts),
                self.plan.n,
                len(conditions.patches),
                blocked=self._blocked,
                restoring=restoring,
                limit=max_matrix_bytes,
            )
        if restoring:
            self._restore()
            self.factors = reuse.saved
            self.fill_seconds, self.factor_seconds = process_time() - start, 0.0
            return
        matrix = self._assemble() if reuse is None else reuse.assemble(self)
        filled = process_time()
        self.factors = Dense.factor(matrix) if reuse is None else reuse.factor(self, matrix)
        if retain:
            # The right restriction can leave a lazy conjugate view.
            # Materialize it only when exporting the retained operator.
            self.matrix = matrix.resolve_conj()
        self.fill_seconds = filled - start
        self.factor_seconds = process_time() - filled

    def saved_operator(self) -> Dense:
        """Export the existing factors without exposing a basis to the adapter."""
        if not isinstance(self.factors, Dense):
            raise ValueError("saving an extended system is unsupported")
        return self.factors

    def _ports(self, sources):
        return tuple((s, self.plan.voltage.new_tensor(w)) for s, w in self.cells.weights(sources))

    @staticmethod
    def _measure(ports, terminal):
        if not ports:
            return terminal.new_empty((0, *terminal.shape[:-1]))
        return torch.stack([(terminal[..., s] * w).sum(-1) for s, w in ports])

    def excite(self, sources: tuple[Voltage, ...]):
        voltage = self.plan.voltage.new_zeros(self.plan.n)
        ports = self._ports(sources)
        for source, (s, weights) in zip(sources, ports, strict=True):
            voltage[s] += source.peak_v * weights
        return self._response(ports, *self._drive(voltage))

    def illuminate(self, wave):
        """A scattered field has no impressed voltage or feed current."""
        rhs = self._incident(wave) if self.plan.n else self.plan.voltage
        if self.surface is not None:
            patch = plane_rhs(wave, self.geometry, self.surface, self.plan.ground, self.plan.soil)[
                self.plan.n :
            ]
            rhs = torch.cat((rhs, patch))
        return self._response((), *self._recover(rhs))

    def _voltage_rhs(self, rhs):
        if self.surface is None:
            return rhs
        zeros = rhs.new_zeros((2 * len(self.surface.center), *rhs.shape[1:]))
        return torch.cat((rhs, zeros))

    def _coefficients(self, rhs):
        coeff = self.factors.solve(rhs)
        if self.surface is None:
            return coeff, None
        return coeff[: self.plan.n], coeff[self.plan.n :]

    def discontinuity(self, source):
        """Prescribe the charge jump and restore its current after the ordinary solve."""
        q = discontinuity.temporary(self.geometry, self.cells, self.conditions, source)
        regular, terminal, _ = self._recover(self._jump_rhs(q))
        abc = tuple(x + y for x, y in zip(regular, q.abc, strict=True))
        terminal = terminal + q.mean if self.integrated else abc[0] + abc[2]
        return self._response((), abc, terminal, endpoint=q.port(abc))

    def multiport(self, unit_sources: tuple[Voltage, ...]) -> Multiport:
        """Solve all unit drives at once. Superpose before measuring fields and losses."""
        if not unit_sources or any(source.peak_v != 1 for source in unit_sources):
            raise ValueError("expected unit voltages for antenna admittance")
        ports = self._ports(unit_sources)
        unit = self.plan.voltage.new_zeros((len(ports), self.plan.n))
        for row, (s, weights) in zip(unit, ports, strict=True):
            row[s] = weights
        columns, terminal, patches = self._drive(unit)

        def combine(voltage):
            abc = tuple(voltage @ component for component in columns)
            current = voltage @ terminal if self.integrated else abc[0] + abc[2]
            auxiliary = None if patches is None else patches @ voltage
            return self._response(ports, abc, current, auxiliary)

        return Multiport(self._measure(ports, terminal), combine)

    def _response(self, ports, abc, terminal, patch_coefficients=None, *, endpoint=None):
        currents, charge = _samples(self.geometry, abc, self.cells, self.hz)
        feeds = self._measure(ports, terminal) if endpoint is None else endpoint[None]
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
            self.surface,
            (
                self.surface.currents(patch_coefficients)
                if self.surface is not None
                else terminal.new_empty((0, 3))
            ),
        )


class Collocation(_WireSystem):
    def _restore(self):
        self.basis = self.plan.basis(self.geometry)

    def _assemble(self):
        self._restore()
        if not self.plan.n:
            matrix = self.plan.voltage.new_empty((0, 0))
        elif self.loads is not None:
            matrix = self.loads.collocation(self.plan, self.geometry, self.basis)
        else:
            matrix = self.plan.assemble(self.geometry, self.basis)
        if self.surface is not None:
            return mixed.assemble(self.plan, self.geometry, self.basis, matrix, self.surface)
        return matrix

    def _drive(self, voltage):
        return self._recover(
            self._voltage_rhs(self.plan.rhs(self.geometry, voltage).transpose(0, -1))
        )

    def _jump_rhs(self, q):
        return q.collocation(self.plan, self.geometry, self.loads)

    def _incident(self, wave):
        return plane_rhs(wave, self.geometry, None, self.plan.ground, self.plan.soil)

    def _recover(self, rhs):
        # The factors expect columns of drives. The wire projection expects rows.
        coeff, patches = self._coefficients(rhs)
        abc = self.plan.currents(self.geometry, self.basis, coeff.transpose(0, -1))
        return abc, abc[0] + abc[2], patches


class Integrated(_WireSystem):
    integrated = True

    def _layout(self, wires, sampling, conditions):
        return rims.graded(
            wires, sampling, conditions.plane_connections, conditions.patch_connections
        )

    def _basis(self):
        return sinusoidal.open_trial(self.plan, self.geometry)

    def patch_grid_changed(self, old, parts):
        """Only testing a patch against a wire uses a shared receiver grid.

        Added conductors cannot change the panels of an existing wire pair.
        A change in the common panel count does affect every old patch column.
        """
        sampling = rims.for_model(old, parts)
        # The saved geometry describes report intervals. Reconstruct the
        # actual receiving intervals with the original cuts and connections.
        conditions = replace(
            self.conditions,
            patches=old.patches,
            patch_connections=old.patch_connections,
            plane_connections=old.ge == 1,
        )
        g = _wire_plan(Wires.from_model(old), sampling, old.f * 1e6, conditions, integrated=True)[1]
        return sinusoidal._grading(g)[1] != sinusoidal._grading(self.geometry)[1]

    def _compact(self):
        return (
            self.surface is None
            and self.loads is None
            and (
                self.conditions.jump_positions == ()
                or not discontinuity.eligible(self.cells, self.conditions)
            )
            and blocked.eligible(self.plan, self.geometry)
        )

    def _restore(self):
        if self._blocked:
            self.trial, self.mean = blocked.basis(self.plan, self.geometry)
        else:
            self.trial = self._basis()
            self.mean = sinusoidal.means(self.geometry, self.trial)

    def _wire_map(self):
        return assembly.wire_map(
            self.plan, self.geometry, self.trial, active_intervals=self._active
        )

    def _assemble(self):
        if self._blocked:
            self.trial, self.mean = blocked.basis(self.plan, self.geometry)
            return blocked.assemble(self.plan, self.geometry, self.trial)
        self.trial = self._basis()
        if self.plan.n:
            tested, self.mean = self._wire_map()
            if discontinuity.eligible(self.cells, self.conditions):
                self._jump_columns = discontinuity.jump_columns(
                    tested, self.cells, self.conditions.jump_positions
                )
            matrix = sinusoidal.restrict(self.plan, self.trial, tested.mH).mH
        else:
            matrix = self.mean = self.plan.voltage.new_empty((0, 0))
        if self.loads is not None:
            matrix = self.loads.galerkin(matrix, self.mean, self.trial)
        if self.surface is not None:
            return surfaces.assemble(self.plan, self.geometry, self.surface, self.trial, matrix)
        return matrix

    def _drive(self, voltage):
        return self._recover(self._voltage_rhs(self.mean.mH @ voltage.transpose(0, -1)))

    def _jump_rhs(self, q):
        return q.galerkin(self._jump_columns(q.index), self.trial, self.mean, self.loads)

    def _incident(self, wave):
        """Integrate the incident electric field against each actual wire test."""
        g = self.geometry
        s, weights = sinusoidal._observation(g, 12)
        locations = g.center[:, None] + s[..., None] * g.direction[:, None]
        samples = replace(
            g,
            center=locations.flatten(0, 1),
            direction=g.direction[:, None].expand_as(locations).flatten(0, 1),
        )
        negative = plane_rhs(wave, samples, None, self.plan.ground, self.plan.soil).view_as(s)
        # plane_rhs is minus E in V/m. Testing uses lengths in wavelengths.
        moments = sinusoidal._weighted_tests(s, weights * negative).sum(1)
        trial = self.trial if self.trial.is_sparse else self.trial.flatten(0, 1)
        return -g.wavelength * (trial.mH @ moments.flatten())

    def _recover(self, rhs):
        return self._expand(*self._coefficients(rhs))

    def _expand(self, coeff, patches=None):
        """Local currents and interval means from known basis coefficients."""
        terms = self.trial @ coeff
        if self.trial.is_sparse:
            terms = terms.unflatten(0, (self.plan.n, 3))
        center, b, c = terms.unbind(1)
        abc = tuple(x.transpose(0, -1) for x in (center - c, b, c))
        return abc, (self.mean @ coeff).transpose(0, -1), patches
