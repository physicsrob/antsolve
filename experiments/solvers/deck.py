"""Ordered program adapter. The numerical methods never read a card or write a row."""

from dataclasses import dataclass, fields, replace
from functools import cached_property, partial
from time import process_time

import numpy as np
import torch

import necneo
from necneo import Unsupported, backend
from necneo.kernels import NEC2, Geometry, Plan
from necneo.kernels.arrays import snapshot
from necneo.results import Port, Solution
from necneo.writer import records, report_layout

from .problem import Response, Sampling, Subdivisions, Wires, excite, far_field


@dataclass(frozen=True, kw_only=True)
class Result(necneo.Result):
    solver: str
    subdivisions: Subdivisions


@dataclass(frozen=True, kw_only=True)
class GreenResult(necneo.GreenResult):
    solver: str
    subdivisions: Subdivisions


def _preflight(solver, program, subdivisions):
    """Check all scheduled requests before preparing the first operator."""
    jobs = {}
    for event in program.executions:
        m = event.model
        checks = (
            (event.green is not None, "saved factors (WG/GF)"),
            (m.patches, "surface patches"),
            (m.ground != -1 or m.ge == 1, "ground or ground connections"),
            (m.loads, "wire loading"),
            (m.ek or event.kh != 1.0, "EK or nondefault KH"),
            (event.networks, "NT/TL networks"),
            (event.coupling, "CP coupling"),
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


def _report_geometry(model):
    """The input intervals in wavelengths, irrespective of internal resolution."""
    g = Plan(replace(model, sources=())).geometry()
    return Geometry(*[snapshot(getattr(g, f.name)) for f in fields(g)])


def _solution(response: Response, event, geometry, fill, factor):
    ports = tuple(
        Port(tag, index, complex(voltage), complex(current))
        for (tag, index), (_, _, voltage), current in zip(
            event.feeds, event.model.sources, response.port_currents_a, strict=True
        )
    )
    accepted = sum(p.power for p in ports)
    if not np.isfinite(accepted) or accepted == 0:
        raise ArithmeticError("invalid accepted power")
    return Solution(
        geometry=geometry,
        currents=snapshot(response.segment_currents_a),
        patch_currents=snapshot(np.empty((0, 3), complex)),
        charge=snapshot(response.line_charge_c_per_m),
        ports=ports,
        accepted=accepted,
        loss=0.0,
        network_loss=0.0,
        networks=(),
        terminals=(),
        kcl_error=0.0,
        fill_seconds=fill,
        factor_seconds=factor,
        multiply_loaded=False,
    )


def _project(response: Response, grid, points):
    if grid.kind != "RP":
        return response.near_field(points, "E" if grid.kind == "NE" else "H")
    theta, phi = torch.from_numpy(points.T) * NEC2.radians_per_degree
    et, ep = far_field(response, theta, phi)
    return torch.stack((et, ep), 1).detach().numpy()


def _wire_setup(solver, jobs, event, incoming, retain):
    if incoming is not None or retain:
        raise AssertionError("WG and GF must fail preflight")
    sampling = jobs[event.job]
    hz = torch.tensor(event.model.f * 1e6, dtype=torch.float64, device="cpu")
    system = solver.prepare(_wires(event.model), sampling, hz)
    geometry = _report_geometry(event.model)

    def drive(action):
        sources = tuple(
            sampling.voltage_on_segment(number, complex(v))
            for (_, number), (_, _, v) in zip(action.feeds, action.model.sources, strict=True)
        )
        response = excite(system, sources, sampling)
        solution = _solution(
            response,
            action,
            geometry,
            system.fill_seconds if action.matrix_setup else 0.0,
            system.factor_seconds if action.matrix_setup else 0.0,
        )
        return backend._Response(solution, partial(_project, response))

    return backend._Prepared(drive)


def execute(solver, program, ground_table, subdivisions):
    if not isinstance(program, necneo.Program):
        raise TypeError("execute requires a parsed Program")
    if solver._use_installed(subdivisions):
        if isinstance(subdivisions, tuple) and any(
            len(subdivisions) != e.model.n for e in program.executions
        ):
            raise ValueError("subdivisions needs one count per input interval")
        actions = necneo.execute(program, ground_table=ground_table)
    else:
        if ground_table is not None:
            raise ValueError("wire experiment cannot use a ground table")
        jobs = _preflight(solver, program, subdivisions)
        actions = backend._schedule(program, partial(_wire_setup, solver, jobs))
    for action in actions:
        kind = GreenResult if isinstance(action, necneo.GreenResult) else Result
        yield kind(**vars(action), solver=solver.name, subdivisions=subdivisions)


@dataclass(frozen=True)
class Run:
    """Preserve run metadata, including for a geometry-only program."""

    solver: str
    subdivisions: Subdivisions
    _run: necneo.Run
    _historical: bool

    @property
    def program(self):
        return self._run.program

    @property
    def layout(self):
        return self._run.layout

    @property
    def cpu_seconds(self):
        return self._run.cpu_seconds

    @property
    def actions(self):
        return self._run.actions

    @property
    def results(self):
        return self._run.results

    @property
    def saves(self):
        return self._run.saves

    @property
    def artifacts(self):
        return self._run.artifacts

    def render(self, *, layout=None):
        if self._historical:
            return self._run.render(layout=layout)
        target = self.layout if layout is None else layout

        # Keep the output tables. Label this as an experiment and avoid a
        # false claim about the KH cutoff in an integrated calculation.
        def rows():
            for row in records(self.program, self.actions, target, self.cpu_seconds):
                if row.startswith("\n" + " " * 36 + "NUMERICAL ELECTROMAGNETICS CODE (NEC-Neo"):
                    row = row.replace("NEC-Neo", f"NEC-Neo, {self.solver} experiment", 1)
                if self.solver == "galerkin" and row.startswith(
                    "\n\n\n\n" + " " * 20 + "APPROXIMATE INTEGRATION EMPLOYED"
                ):
                    row = "\n\n\n\n" + " " * 20 + "GALERKIN TESTING WITH THE REDUCED WIRE KERNEL"
                yield row

        return "\n".join(rows()) + "\n"

    @cached_property
    def listing(self):
        return self.render()


def simulate(solver, data, dialect, layout, ground_table, green, subdivisions):
    layout = report_layout(dialect, layout)
    historical = solver._use_installed(subdivisions)
    if green is not None and not historical:
        raise ValueError("wire experiment cannot import NEC-2 factors")
    start = process_time()
    program = necneo.parse_program(data, dialect=dialect, green=green)
    actions = tuple(solver.execute(program, ground_table=ground_table, subdivisions=subdivisions))
    run = necneo.Run(program, actions, layout, process_time() - start)
    return Run(solver.name, subdivisions, run, historical)
