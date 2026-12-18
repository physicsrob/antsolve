"""Ordered program adapter. The numerical methods never read a card or write a row."""

from dataclasses import fields, replace

import numpy as np
import torch

import necneo
from necneo import Unsupported
from necneo.kernels import NEC2, Geometry, Plan
from necneo.kernels.arrays import snapshot
from necneo.pattern import pattern
from necneo.results import Observation, Port, Solution
from necneo.summaries import Summaries

from .problem import Response, Sampling, Wires, excite, far_field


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


def _observe(response: Response, solution, grid):
    far = grid.kind == "RP"
    points = np.fromiter(grid.samples(), dtype=(np.float64, 2 if far else 3))
    values = np.empty_like(points, dtype=np.complex128)
    for i in range(0, len(points), 128):
        part = points[i : i + 128]
        if far:
            theta, phi = torch.from_numpy(part.T) * NEC2.radians_per_degree
            et, ep = far_field(response, theta, phi)
            values[i : i + 128] = torch.stack((et, ep), 1).detach().numpy()
        else:
            near = response.near_field(part, "E" if grid.kind == "NE" else "H")
            if near.shape != part.shape or near.dtype != np.complex128:
                raise ValueError("expected a complex128 field vector per observation point")
            values[i : i + 128] = near
    if not np.isfinite(values).all():
        raise ArithmeticError(f"nonfinite {grid.kind} field")
    data = None
    if far:
        data = pattern(
            grid,
            points,
            values,
            solution.accepted,
            float(solution.geometry.wavelength),
            radiated=solution.radiated,
        )
        data = replace(
            data,
            **{
                key: snapshot(value)
                for key, value in vars(data).items()
                if isinstance(value, np.ndarray)
            },
        )
    return Observation(grid, snapshot(points), snapshot(values), data)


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
    if ground_table is not None:
        raise ValueError("wire experiment cannot use a ground table")
    jobs = _preflight(solver, program, subdivisions)
    summaries = Summaries()
    prepared = response = previous = key = None
    for event in program.executions:
        model = event.model
        structure = event.job, replace(model, sources=()), event.kh
        try:
            if event.matrix_setup:
                prepared = response = None
                hz = torch.tensor(model.f * 1e6, dtype=torch.float64, device="cpu")
                prepared = solver.prepare(_wires(model), jobs[event.job], hz)
                geometry = _report_geometry(model)
                key = structure
            elif key != structure:
                raise AssertionError("structure changed without setup")
            if event.new_solution:
                drives = tuple(
                    jobs[event.job].voltage_on_segment(number, complex(v))
                    for (_, number), (_, _, v) in zip(event.feeds, model.sources, strict=True)
                )
                response = excite(prepared, drives, jobs[event.job])
                solution = _solution(
                    response,
                    event,
                    geometry,
                    prepared.fill_seconds if event.matrix_setup else 0.0,
                    prepared.factor_seconds if event.matrix_setup else 0.0,
                )
                previous = structure, model.sources
            elif response is None or previous != (structure, model.sources):
                raise AssertionError("excitation changed without a solve")
            observations = tuple(_observe(response, solution, r) for r in event.requests)
            impedance, receiving = summaries.add(event, solution)
            yield necneo.Result(
                event,
                solution,
                observations,
                (),
                impedance,
                receiving,
                solver=solver.name,
                subdivisions=subdivisions,
            )
        except ValueError as exc:
            raise Unsupported(event.trigger, str(exc)) from exc
        except (ArithmeticError, torch.linalg.LinAlgError) as exc:
            raise ArithmeticError(
                f"line {event.trigger.line} ({event.trigger.code}): {exc}"
            ) from exc
