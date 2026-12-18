"""Ordered program adapter. The numerical methods never read a card or write a row."""

from dataclasses import fields, replace
from functools import partial

import numpy as np
import torch

import necneo
from necneo import Unsupported, backend
from necneo.design.physical import PerfectGround, Soil
from necneo.kernels import NEC2, Geometry, Plan
from necneo.kernels.arrays import snapshot
from necneo.results import Port, Solution
from necneo.system import program_grids

from . import circuits, loading
from .problem import Conditions, Response, Sampling, Wires, checked_response, far_field


def _preflight(solver, program, subdivisions):
    """Check all scheduled requests before preparing the first operator."""
    jobs = {}
    for event in program.executions:
        m = event.model
        checks = (
            (event.green is not None, "saved factors (WG/GF)"),
            (m.ground in (0, 2) and m.soil == (1.0, 0.0), "ground with vacuum parameters"),
            (
                m.ground == -1 and m.ge == 1 and any(min(w.a[2], w.b[2]) == 0 for w in m.wires),
                "a GE 1 plane contact without electrical ground",
            ),
            (event.source_kind == 5, "discontinuity sources"),
            (any(g.kind == "RP" and g.mode for g in event.requests), "RP mode other than 0"),
        )
        for present, feature in checks:
            if present:
                raise Unsupported(event.trigger, f"wire experiment does not support {feature}")
        if event.job not in jobs:
            counts = tuple(w.n for w in m.wires)
            jobs[event.job] = Sampling.from_counts(counts, subdivisions)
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


def _solution(response: Response, event, geometry, fill, factor, connections):
    ports = tuple(
        Port(tag, index, complex(voltage), complex(current))
        for (tag, index), (_, _, voltage), current in zip(
            event.feeds, event.model.sources, connections.source_current_a, strict=True
        )
    )
    accepted = sum(p.power for p in ports) if event.incident is None else None
    if accepted is not None and (not np.isfinite(accepted) or accepted == 0):
        raise ArithmeticError("invalid accepted power")
    warning = response.multiply_loaded
    if event.model.symmetry and len(event.model.loads) > 1:
        # LOAD checks overlaps before copying the first cell's impedances.
        wire_model = replace(event.model, patches=())
        warning = backend._load_warning(wire_model, Plan(wire_model).geometry())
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
    theta, phi = torch.from_numpy(points.T) * NEC2.radians_per_degree
    et, ep = far_field(response, theta, phi)
    return torch.stack((et, ep), 1).detach().numpy()


def _conditions(event, sampling, grids, dialect):
    model = event.model
    if model.ground == -1:
        ground = None
    elif model.ground == 1:
        ground = PerfectGround()
    elif model.ground in (0, 2):
        ground = Soil(*model.soil)
    else:
        raise ValueError("unsupported ground for the wire calculation")
    return Conditions(
        loads=loading.resolve(model, sampling),
        patches=model.patches,
        patch_connections=model.patch_connections,
        ground=ground,
        screen=model.screen,
        plane_connections=model.ge == 1,
        extended_kernel=model.ek,
        cutoff_wavelengths=event.kh if event.kh_explicit or event.kh != 1.0 else None,
        sommerfeld_table=grids[event.job] if model.ground == 2 else None,
        magnetic_via_curl=model.ground == 2 and dialect == "free",
    )


def _wire_setup(solver, jobs, grids, dialect, event, incoming, retain):
    if incoming is not None or retain:
        raise AssertionError("WG and GF must fail preflight")
    sampling = jobs[event.job]
    hz = event.model.f * 1e6
    system = solver.prepare(
        _wires(event.model), sampling, hz, conditions=_conditions(event, sampling, grids, dialect)
    )
    original = Plan(replace(event.model, sources=(), patches=())).geometry()
    geometry = _report_geometry(original)

    def drive(action):
        if action.incident is None:
            response, connections = circuits.drive(system, sampling, action, original)
        else:
            response = checked_response(system.illuminate(action.incident), 0, sampling)
            connections = circuits.Connections(response.port_currents_a)
        solution = _solution(
            response,
            action,
            geometry,
            system.fill_seconds if action.matrix_setup else 0.0,
            system.factor_seconds if action.matrix_setup else 0.0,
            connections,
        )
        return backend._Response(
            solution, partial(_project, response), connections.coupling_currents
        )

    return backend._Prepared(drive)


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
    yield from backend._schedule(
        program,
        partial(_wire_setup, solver, jobs, grids, program.dialect),
        solver=solver.name,
        subdivisions=subdivisions,
    )
