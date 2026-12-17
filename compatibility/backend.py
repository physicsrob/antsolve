"""Project ordered requests through the unmodified study solvers into report data."""

from dataclasses import dataclass, replace
from time import process_time

import numpy as np

from experiments.tensor.near import charge, fields
from experiments.tensor.wire import Geometry, Plan
from .program import Execution, Grid, Unsupported


@dataclass(frozen=True)
class Solution:
    geometry: Geometry
    currents: np.ndarray
    charge: np.ndarray
    accepted: float
    loss: float
    fill_seconds: float
    solve_seconds: float
    multiply_loaded: bool


@dataclass(frozen=True)
class Observation:
    grid: Grid
    points: np.ndarray
    values: np.ndarray


@dataclass(frozen=True)
class Result:
    execution: Execution
    solution: Solution
    observations: tuple


def _plan(event, backend):
    if backend == "numpy":
        return Plan(event.model, kh=event.kh)
    if backend == "torch":
        return Plan(event.model, "cpu", kh=event.kh)
    if backend == "torch-op":
        if event.kh != 1.0:
            return Plan(event.model, "cpu", kh=event.kh)
        from experiments.tensor.torch_op import cpu_plan

        return cpu_plan(event.model)
    raise ValueError(f"Unknown backend {backend!r}")


def _host(value):
    return value.detach().cpu().numpy() if hasattr(value, "detach") else np.asarray(value)


def _load_warning(model, geom):
    """LOAD checks the existing impedance before adding a second card.

    Only project the accumulated loads if their tag/segment ranges overlap.
    Use the existing study model, in normalized segment lengths, for the
    report diagnostic and leave the original solve untouched.
    """
    if len(model.loads) < 2:
        return False
    tags = np.repeat([w.tag for w in model.wires], [w.n for w in model.wires])
    seen = set()
    for index, (_, tag, first, last, *_) in enumerate(model.loads):
        chosen = np.flatnonzero(tags == tag) if tag else np.arange(len(tags))
        chosen = chosen[(first or 1) - 1 : last or len(chosen)]
        if not seen.isdisjoint(chosen):
            prior = Plan(replace(model, loads=model.loads[:index]))
            value = prior.model_loads(geom)[chosen] / geom.length[chosen]
            if np.any(abs(value.real) + abs(value.imag) > 1e-20):
                return True
        seen.update(chosen)
    return False


def _project(p, g, abc, fill_seconds, solve_seconds):
    current = abc[0] + abc[2]
    pin = float(_host(0.5 * (p.voltage * current.conj()).real.sum()))
    loss = float(_host(0.5 * (abs(current) ** 2 * p.model_loads(g).real).sum()))
    if not np.isfinite([pin, loss]).all() or pin <= 0:
        raise ArithmeticError("invalid accepted power or loss")
    geom = Geometry(*map(_host, (g.center, g.direction, g.length, g.radius, g.wavelength)))
    rho = charge(geom, tuple(map(_host, abc)), p.m.f * 1e6)
    return Solution(
        geom, _host(current), rho, pin, loss, fill_seconds, solve_seconds, _load_warning(p.m, geom)
    )


def _observe(p, g, abc, solution, grid):
    points = np.array(list(grid.samples()), dtype=float)
    chunks = []
    for start in range(0, len(points), 128):
        part = points[start : start + 128]
        if grid.kind == "RP":
            theta, phi = p.alg.arr(np.deg2rad(part)).T
            et, ep = p.field(g, abc, theta, phi)
            chunks.append(np.stack((_host(et), _host(ep)), axis=1))
        else:
            # The archived near-field projector is NumPy-only. Use the same
            # solved coefficients, including when the solve was in PyTorch.
            e, h = fields(solution.geometry, tuple(map(_host, abc)), part)
            chunks.append(e if grid.kind == "NE" else h)
    values = np.concatenate(chunks)
    if not np.isfinite(values).all():
        raise ArithmeticError(f"nonfinite {grid.kind} result")
    return Observation(grid, points, values)


def execute(program, backend="torch"):
    """Yield one record per requested action. Never substitute a different physics model."""
    previous = None
    active_matrix = None
    for event in program.executions:
        try:
            if event.new_solution:
                p = _plan(event, backend)
                matrix_key = (event.job, replace(event.model, sources=()), event.kh)
                # Same operations as Plan.solve. Keep the assembled matrix
                # and basis on a drive-only restart. The bundled solve still
                # factors internally. Never infer reuse just from equality.
                fill_seconds = 0.0
                if event.matrix_setup:
                    before = process_time()
                    g = p.geometry()
                    basis = p.basis(g)
                    matrix = p.assemble(g, basis, order="legacy", tile=64)
                    fill_seconds = process_time() - before
                    active_matrix = matrix_key
                elif matrix_key != active_matrix:
                    raise AssertionError("matrix requested across a state change")
                rhs = p.rhs(g)
                before = process_time()
                coeff = p.alg.xp.linalg.solve(matrix, rhs[..., None])[..., 0]
                solve_seconds = process_time() - before
                abc = p.currents(g, basis, coeff)
                solution = _project(p, g, abc, fill_seconds, solve_seconds)
                if not (
                    np.isfinite(solution.currents).all() and np.isfinite(solution.charge).all()
                ):
                    raise ArithmeticError("nonfinite current or charge")
                if tuple(i + 1 for i in p.feeds) != tuple(i for _, i in event.feeds):
                    raise AssertionError("mismatched segment selection")
                previous = (event.job, event.model, event.kh)
            elif previous != (event.job, event.model, event.kh):
                raise AssertionError("attempted reuse across a state change")
            observations = tuple(_observe(p, g, abc, solution, r) for r in event.requests)
            yield Result(event, solution, observations)
        except ValueError as exc:
            raise Unsupported(event.trigger, str(exc)) from exc
