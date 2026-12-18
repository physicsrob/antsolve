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
from .problem import Conditions, Response, Sampling, Wires, far_field


def _preflight(solver, program, subdivisions):
    """Check all scheduled requests before preparing the first operator."""
    jobs = {}
    for event in program.executions:
        m = event.model
        checks = (
            (event.green is not None, "saved factors (WG/GF)"),
            (m.patches, "surface patches"),
            (m.ground == 2 and not solver._nec2_controls, "GN 2 ground"),
            (m.screen is not None, "a radial ground screen"),
            (m.ground in (0, 2) and m.soil == (1.0, 0.0), "ground with vacuum parameters"),
            (
                m.ground == -1 and m.ge == 1 and any(min(w.a[2], w.b[2]) == 0 for w in m.wires),
                "a GE 1 plane contact without electrical ground",
            ),
            (any(ld[0] != 0 for ld in m.loads), "wire loading other than LD 0"),
            (not solver._nec2_controls and (m.ek or event.kh != 1.0), "EK or nondefault KH"),
            (event.source_kind != 0 or event.incident is not None, "excitation other than EX 0"),
            (any(g.kind == "RP" and g.mode for g in event.requests), "RP mode other than 0"),
        )
        for present, feature in checks:
            if present:
                raise Unsupported(event.trigger, f"wire experiment does not support {feature}")
        if event.job not in jobs:
            if solver._requires_uniform_radius and len({w.radius for w in m.wires}) != 1:
                raise Unsupported(event.trigger, f"{solver.name} requires equal wire radii")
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
    accepted = sum(p.power for p in ports)
    if not np.isfinite(accepted) or accepted == 0:
        raise ArithmeticError("invalid accepted power")
    warning = response.multiply_loaded
    if event.model.symmetry and len(event.model.loads) > 1:
        # LOAD checks overlaps before copying the first cell's impedances.
        warning = backend._load_warning(event.model, Plan(event.model).geometry())
    return Solution(
        geometry=geometry,
        currents=snapshot(response.segment_currents_a),
        patch_currents=snapshot(np.empty((0, 3), complex)),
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
    elif model.ground in (0, 2) and model.screen is None:
        ground = Soil(*model.soil)
    else:
        raise ValueError("unsupported ground for the wire calculation")
    return Conditions(
        loads=loading.resolve(model, sampling),
        ground=ground,
        plane_connections=model.ge == 1,
        extended_kernel=model.ek,
        cutoff_wavelengths=event.kh,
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
    original = Plan(replace(event.model, sources=())).geometry()
    geometry = _report_geometry(original)

    def drive(action):
        response, connections = circuits.drive(system, sampling, action, original)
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
