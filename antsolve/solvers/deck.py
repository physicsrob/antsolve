"""Ordered program adapter. The numerical methods never read a card or write a row."""

from dataclasses import dataclass, fields, replace
from functools import partial
import warnings

import numpy as np
import torch

from .. import backend
from ..cards import Unsupported
from ..design.physical import PerfectGround
from ..kernels import NEC2, Geometry, Plan
from ..kernels.arrays import snapshot
from ..kernels.extension import Blocks, Partition
from ..ngf import SavedGreen
from ..requests import Program
from ..results import GreenResult, Port, Solution
from ..system import _save, execution_plan, program_grids
from . import checkpoint, circuits, loading, passivity, wire_contacts
from .accuracy import AccuracyWarning
from .extension import Reuse
from .kernels import NEC2_CUTOFF
from .problem import Conditions, Response, Sampling, Wires, checked_response, far_field


def _check_frequency_order(program):
    """A trailing FR in one job cannot affect any earlier calculation or a later job."""
    last = {event.job: event for event in program.executions}
    job = 1
    for card in program.cards:
        if card.code == "NX":
            job += 1
        elif card.code == "FR" and job in last:
            event = last[job]
            if card.line > event.trigger.line:
                warnings.warn(
                    f"Unused FR on line {card.line}. The last calculation in job {job} "
                    f"used {event.model.f:.9g} MHz. Place FR before the request it should affect.",
                    AccuracyWarning,
                    stacklevel=4,
                )


def _preflight(solver, program, subdivisions):
    """Check all scheduled requests before preparing the first operator."""
    if solver.name == "default":
        _check_frequency_order(program)
    jobs = {}
    saved = None
    for event in program.executions:
        m = event.model
        if event.job not in jobs:
            counts = tuple(w.n for w in m.wires)
            jobs[event.job] = Sampling.from_counts(counts, subdivisions)
            if solver.name == "default":
                wire_contacts.check(m.wires, event.trigger)
        parts = jobs[event.job].parts
        if event.writes_green:
            if not checkpoint.supports(solver.name):
                raise Unsupported(event.trigger, f"no saved factor format for {solver.name}")
            saved = parts
        elif event.green:
            source = event.green.external
            if source is not None:
                try:
                    checkpoint.check_method(solver.name, source)
                except ValueError as exc:
                    raise Unsupported(event.trigger, str(exc)) from exc
                saved = (1,) * source.model.n if source.native else source.parts
            if parts[: len(saved)] != saved or (
                source is not None and source.native and any(n != 1 for n in parts)
            ):
                raise Unsupported(event.trigger, "GF subdivisions differ from the saved mesh")
            if (
                not solver._native_factors(subdivisions)
                and m.patch_connections
                and not event.ek_explicit
                and event.green.model.ek
            ):
                raise Unsupported(
                    event.trigger,
                    "use EK -1 to disable the inherited extended kernel at a patch contact",
                )
    return jobs


_wires = Wires.from_model


def _report_geometry(g):
    """The input intervals in wavelengths, irrespective of internal resolution."""
    return Geometry(*[snapshot(getattr(g, f.name)) for f in fields(g)])


def _load_warning(response, event, original):
    if event.green or (event.model.symmetry and len(event.model.loads) > 1):
        # LOAD checks the active cards before copying cells. Its impedance
        # calculation needs the original tensors, before the read-only snapshot.
        return backend._load_warning(
            replace(event.model, patches=()),
            original,
            start=event.green.model.n if event.green else 0,
        )
    return response.multiply_loaded


def _solution(response: Response, event, geometry, fill, factor, connections, warning):
    ports = tuple(
        Port(tag, index, complex(voltage), complex(current))
        for (tag, index), (_, _, voltage), current in zip(
            event.feeds, event.model.sources, connections.source_current_a, strict=True
        )
    )
    accepted = sum(p.power for p in ports) if event.incident is None else None
    if accepted is not None and (not np.isfinite(accepted) or accepted == 0):
        raise ArithmeticError("invalid accepted power")
    patch_currents = np.empty((0, 3), complex)
    if event.model.patches:
        patch_currents = response.patch_currents_a_per_m
        if (
            patch_currents.shape != (len(event.model.patches), 3)
            or patch_currents.dtype != torch.complex128
        ):
            raise ValueError("expected one complex128 Cartesian current per patch")
        if not torch.isfinite(patch_currents).all():
            raise ArithmeticError("nonfinite patch current")
    return Solution(
        geometry=geometry,
        currents=snapshot(response.segment_currents_a),
        patch_currents=snapshot(patch_currents),
        charge=snapshot(response.line_charge_c_per_m),
        ports=ports,
        accepted=accepted,
        loss=float(response.loss_w.detach()),
        network_loss=connections.network_loss,
        networks=connections.networks,
        terminals=connections.terminals,
        kcl_error=connections.kcl_error,
        asymmetry=connections.asymmetry,
        network_pivots=connections.network_pivots,
        fill_seconds=fill,
        factor_seconds=factor,
        multiply_loaded=warning,
    )


def _project(response: Response, grid, points):
    if grid.kind != "RP":
        return response.near_field(points, "E" if grid.kind == "NE" else "H")
    if grid.mode == 1:
        rho, phi, height = torch.from_numpy(points.T)
        field = response.ground_wave(rho, phi * NEC2.radians_per_degree, height)
        return torch.stack(field, 1).detach().numpy()
    theta, phi = torch.from_numpy(points.T) * NEC2.radians_per_degree
    et, ep = far_field(response, theta, phi, mode=grid.mode, cliff=grid.cliff)
    return torch.stack((et, ep), 1).detach().numpy()


def _conditions(
    event, sampling, grids, dialect, incoming=None, *, default_cutoff=None, jump_positions=None
):
    model = event.model
    if model.ground == -1:
        ground = None
    elif model.ground == 1:
        ground = PerfectGround()
    elif model.ground in (0, 2):
        ground = model.soil
    else:
        raise ValueError("unsupported ground for the wire calculation")
    loads = loading.resolve(model, sampling, start=incoming.model.n if incoming else 0)
    if incoming is not None:
        original = incoming.model
        if incoming.native and incoming.loading:
            # NGF stores ZARRAY per unit of normalized length, without LD declarations.
            laws = tuple(
                (4, 0, i, i, z.real, z.imag, 0.0)
                for i, z in enumerate(incoming.loading * incoming.geometry.length, 1)
                if z
            )
            original = replace(original, loads=laws, symmetry=0)
        loads = loading.resolve(original, sampling) + loads
    if incoming is not None and not incoming.native:
        extended, cutoff = incoming.controls(event)
    else:
        extended = model.ek
        # An omitted KH leaves Galerkin unlimited. Resolve the method's
        # default before setup so CP sees the cutoff actually used.
        cutoff = event.kh if event.kh_explicit or event.kh != NEC2_CUTOFF else default_cutoff
    return Conditions(
        loads=loads,
        patches=model.patches,
        patch_connections=model.patch_connections,
        ground=ground,
        screen=model.screen,
        plane_connections=model.ge == 1,
        extended_kernel=extended,
        cutoff_wavelengths=cutoff,
        sommerfeld_table=grids[event.job] if model.ground == 2 else None,
        magnetic_via_curl=model.ground == 2 and dialect == "free",
        jump_positions=jump_positions,
    )


@dataclass(frozen=True)
class _NativeReuse:
    saved: SavedGreen
    indices: Partition

    @property
    def unchanged(self):
        return not self.indices.size

    def assemble(self, system):
        if system.surface is not None:
            return Blocks.from_matrix(self.indices, system._assemble())
        system._restore()
        applied = system.loads.diagonal(system.plan) if system.loads is not None else None
        return Blocks.wires(self.indices, system.plan, system.geometry, system.basis, applied)

    def factor(self, system, matrix):
        return matrix.factor(self.saved)


def _continuation(event, incoming, plan, conditions):
    if incoming is None:
        return None, 0
    indices = Partition.from_plan(plan, event.model, incoming.model)
    if incoming.native:
        return _NativeReuse(incoming, indices), indices.size
    reuse = Reuse(
        incoming,
        replace(event.model, ek=conditions.extended_kernel),
        rebuild=incoming.rebuild(event),
    )
    return reuse, indices.size


class _WireJobs:
    """Per-iterator inputs and the one historical plan that can outlive its setup."""

    def __init__(self, solver, program, ground_table, subdivisions):
        self.solver = solver
        self.dialect = program.dialect
        self.subdivisions = subdivisions
        self.native = solver._native_factors(subdivisions)
        self.jobs = _preflight(solver, program, subdivisions)
        self.grids = program_grids(program, ground_table)
        self.active = None
        self.power_warnings = set()

    def _plan(self, event, table, incoming):
        if self.native:
            self.active = execution_plan(event, self.dialect, table, incoming, self.active)
            return self.active
        return Plan(replace(event.model, sources=(), patches=()), ground_table=table)

    def build(self, actions, incoming):
        event = actions[0]
        sampling = self.jobs[event.job]
        conditions = _conditions(
            event,
            sampling,
            self.grids,
            self.dialect,
            incoming,
            default_cutoff=self.solver._default_cutoff,
            jump_positions=tuple(
                circuits.jump_position(a, sampling)
                for a in actions
                if a.new_solution and a.source_kind == 5
            ),
        )
        report_plan = self._plan(event, conditions.sommerfeld_table, incoming)
        reuse, added = _continuation(event, incoming, report_plan, conditions)
        system = self.solver.prepare(
            _wires(event.model),
            sampling,
            event.model.f * 1e6,
            conditions=conditions,
            reuse=reuse,
            retain=self.native and any(a.writes_green for a in actions),
        )
        original = report_plan.geometry()
        geometry = _report_geometry(original)
        unchanged_native = incoming is not None and incoming.native and not added
        # One drive may supply later RP requests with a second medium.
        # Screen only setups whose fields use the homogeneous half-space.
        screen_power = (
            self.solver.name == "default"
            and event.model.ground in (0, 2)
            and not (incoming or event.model.screen or event.model.patches)
            and all(ld[4] >= 0 for ld in event.model.loads)
            and not any(grid.cliff for a in actions for grid in a.requests)
        )
        output = None

        def save(action):
            nonlocal output
            if output is None:
                operator = system.saved_operator(native=self.native)
                if self.native:
                    output = _save(action, operator, self.dialect, conditions.sommerfeld_table)
                else:
                    output = checkpoint.save(
                        self.solver.name, action, self.dialect, sampling, operator, conditions
                    )
            return GreenResult(
                action,
                output,
                system.fill_seconds if action.matrix_setup else 0.0,
                system.factor_seconds if action.matrix_setup else 0.0,
                backend._load_warning(action.model, original),
                solver=self.solver.name,
                subdivisions=self.subdivisions,
            )

        def drive(action):
            if action.incident is None:
                response, connections = circuits.drive(system, sampling, action, original)
            else:
                response = checked_response(system.illuminate(action.incident), 0, sampling)
                connections = circuits.Connections(response.port_currents_a)
            if unchanged_native and self.dialect == "free":
                # The historical unextended restart retains /DATAJ/ for NEFLD.
                response = replace(response, _plan=report_plan)
            solution = _solution(
                response,
                action,
                geometry,
                system.fill_seconds if action.matrix_setup else 0.0,
                system.factor_seconds if action.matrix_setup else 0.0,
                connections,
                _load_warning(response, action, original),
            )
            m = action.model
            if (
                screen_power
                and action.job not in self.power_warnings
                and solution.accepted is not None
                and action.source_kind == 0
                and len(m.sources) == 1
                and not action.networks
            ):
                points = [p for w in m.wires for p in (w.a, w.b)]
                if passivity.check(
                    response, points, solution.accepted, m.f, sommerfeld=m.ground == 2
                ):
                    self.power_warnings.add(action.job)
            return backend._Response(
                solution, partial(_project, response), connections.coupling_currents
            )

        controls = (
            None
            if unchanged_native
            else (conditions.extended_kernel, conditions.cutoff_wavelengths)
        )
        writer = save if isinstance(system, checkpoint.Savable) else None
        return backend._Prepared(drive, controls, writer, added)


def execute(solver, program, ground_table, subdivisions):
    if not isinstance(program, Program):
        raise TypeError("execute requires a parsed Program")
    if solver._use_installed(subdivisions):
        if isinstance(subdivisions, tuple) and any(
            len(subdivisions) != e.model.n for e in program.executions
        ):
            raise ValueError("subdivisions needs one count per input interval")
        for action in backend.execute(program, ground_table=ground_table):
            yield action if subdivisions == 1 else replace(action, subdivisions=subdivisions)
        return
    jobs = _WireJobs(solver, program, ground_table, subdivisions)
    yield from backend._schedule(program, jobs.build, solver=solver.name, subdivisions=subdivisions)
