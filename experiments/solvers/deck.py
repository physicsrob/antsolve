"""Ordered program adapter. The numerical methods never read a card or write a row."""

from dataclasses import dataclass, fields, replace
from functools import partial

import numpy as np
import torch

import necneo
from necneo import Unsupported, backend
from necneo.design.physical import PerfectGround
from necneo.kernels import NEC2, Geometry, Plan
from necneo.kernels.arrays import snapshot
from necneo.kernels.extension import Blocks, Partition
from necneo.results import GreenResult, Port, Solution
from necneo.system import _save, execution_plan, program_grids

from . import checkpoint, circuits, loading
from .extension import Reuse
from .kernels import NEC2_CUTOFF
from .problem import Conditions, Response, Sampling, Wires, checked_response, far_field


def _native(method, subdivisions):
    return method == "nec2" and (
        subdivisions == 1 or isinstance(subdivisions, tuple) and all(k == 1 for k in subdivisions)
    )


def _preflight(solver, program, subdivisions):
    """Check all scheduled requests before preparing the first operator."""
    jobs = {}
    saved = None
    for event in program.executions:
        m = event.model
        if event.job not in jobs:
            counts = tuple(w.n for w in m.wires)
            jobs[event.job] = Sampling.from_counts(counts, subdivisions)
        parts = jobs[event.job].parts
        if event.writes_green:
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
                not _native(solver.name, subdivisions)
                and m.patch_connections
                and not event.ek_explicit
                and event.green.model.ek
            ):
                raise Unsupported(
                    event.trigger,
                    "use EK -1 to disable the inherited extended kernel at a patch contact",
                )
    return jobs


def _wires(model):
    # GE has already split interior junctions and reconciled endpoints.
    nodes = {}

    def index(p):
        return nodes.setdefault(p, len(nodes))

    ends = tuple((index(w.a), index(w.b)) for w in model.wires)

    def tensor(x):
        return torch.tensor(x, device="cpu", dtype=torch.float64)

    return Wires(tuple(map(tensor, nodes)), ends, tuple(tensor(w.radius) for w in model.wires))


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


def _conditions(event, sampling, grids, dialect, incoming=None, *, default_cutoff=None):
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
    )


@dataclass(frozen=True)
class _NativeReuse:
    saved: necneo.SavedGreen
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


def _wire_setup(
    solver, sampling, dialect, subdivisions, event, incoming, retain, conditions, report_plan
):
    hz = event.model.f * 1e6
    native = _native(solver.name, subdivisions)
    added = 0
    reuse = None
    if incoming is not None:
        indices = Partition.from_plan(report_plan, event.model, incoming.model)
        added = indices.size
        if incoming.native:
            reuse = _NativeReuse(incoming, indices)
        else:
            reuse = Reuse(
                incoming,
                replace(event.model, ek=conditions.extended_kernel),
                rebuild=incoming.rebuild(event),
            )
    system = solver.prepare(
        _wires(event.model),
        sampling,
        hz,
        conditions=conditions,
        reuse=reuse,
        retain=native and (event.writes_green or retain),
    )
    original = report_plan.geometry()
    geometry = _report_geometry(original)
    output = None

    def save(action):
        nonlocal output
        if output is None:
            if native:
                output = _save(action, system.matrix, dialect, conditions.sommerfeld_table)
            else:
                output = checkpoint.save(
                    solver.name, action, dialect, sampling, system, conditions.sommerfeld_table
                )
        return GreenResult(
            action,
            output,
            system.fill_seconds if action.matrix_setup else 0.0,
            system.factor_seconds if action.matrix_setup else 0.0,
            backend._load_warning(action.model, original),
            solver=solver.name,
            subdivisions=subdivisions,
        )

    def drive(action):
        if action.incident is None:
            response, connections = circuits.drive(system, sampling, action, original)
        else:
            response = checked_response(system.illuminate(action.incident), 0, sampling)
            connections = circuits.Connections(response.port_currents_a)
        if incoming is not None and incoming.native and not added and dialect == "free":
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
        return backend._Response(
            solution, partial(_project, response), connections.coupling_currents
        )

    controls = conditions.extended_kernel, conditions.cutoff_wavelengths
    if incoming is not None and incoming.native and not added:
        controls = None
    return backend._Prepared(drive, controls, save, added)


def execute(solver, program, ground_table, subdivisions):
    if not isinstance(program, necneo.Program):
        raise TypeError("execute requires a parsed Program")
    if solver._use_installed(subdivisions):
        if isinstance(subdivisions, tuple) and any(
            len(subdivisions) != e.model.n for e in program.executions
        ):
            raise ValueError("subdivisions needs one count per input interval")
        for action in necneo.execute(program, ground_table=ground_table):
            yield action if subdivisions == 1 else replace(action, subdivisions=subdivisions)
        return
    jobs = _preflight(solver, program, subdivisions)
    grids = program_grids(program, ground_table)
    active = None

    def build(event, incoming, retain):
        nonlocal active
        sampling = jobs[event.job]
        conditions = _conditions(
            event, sampling, grids, program.dialect, incoming, default_cutoff=solver._default_cutoff
        )
        if _native(solver.name, subdivisions):
            active = execution_plan(
                event, program.dialect, conditions.sommerfeld_table, incoming, active
            )
        else:
            active = Plan(
                replace(event.model, sources=(), patches=()),
                ground_table=conditions.sommerfeld_table,
            )
        return _wire_setup(
            solver,
            sampling,
            program.dialect,
            subdivisions,
            event,
            incoming,
            retain,
            conditions,
            active,
        )

    yield from backend._schedule(
        program,
        build,
        solver=solver.name,
        subdivisions=subdivisions,
    )
