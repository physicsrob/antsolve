"""Run the ordered NEC-2 program and return unrounded results, independently of printing."""

from dataclasses import dataclass, fields as dataclass_fields, replace
from time import process_time
from typing import Iterator

import numpy as np
import torch

from .kernels import NEC2, Geometry, Plan, charge, fields
from .networks import Network, solve_network
from .pattern import Pattern, pattern
from .program import Execution, Grid, Program, Unsupported


@dataclass(frozen=True)
class Port:
    """A source or terminal phasor pair in V and A. Segment is absolute, one-based."""

    tag: int
    segment: int
    voltage: complex
    current: complex

    @property
    def impedance(self) -> complex:
        return self.voltage / self.current

    @property
    def admittance(self) -> complex:
        return self.current / self.voltage

    @property
    def power(self) -> float:
        return 0.5 * (self.voltage * self.current.conjugate()).real


@dataclass(frozen=True)
class Solution:
    """Wire currents in A, line charge in C/m and powers in W.

    Geometry is normalized to the wavelength in metres. Source currents
    include the external circuit. Terminal currents describe the wire only.
    """

    geometry: Geometry
    currents: np.ndarray
    charge: np.ndarray
    ports: tuple[Port, ...]
    accepted: float
    loss: float
    network_loss: float
    networks: tuple[Network, ...]
    terminals: tuple[Port, ...]
    kcl_error: float
    fill_seconds: float
    factor_seconds: float
    multiply_loaded: bool

    @property
    def radiated(self) -> float:
        return self.accepted - self.loss - self.network_loss


@dataclass(frozen=True)
class Observation:
    """RP points are (theta, phi) in degrees and values are complex rE in V.

    NE/NH points are Cartesian metres and values are complex XYZ components
    in V/m or A/m. The pattern is present on RP observations only.
    """

    grid: Grid
    points: np.ndarray
    values: np.ndarray
    pattern: Pattern | None = None


@dataclass(frozen=True)
class Result:
    """One requested action. Multiple observations can share a solution."""

    execution: Execution
    solution: Solution
    observations: tuple[Observation, ...]

    @property
    def frequency_mhz(self) -> float:
        return self.execution.model.f

    @property
    def impedances(self) -> tuple[complex, ...]:
        return tuple(port.impedance for port in self.solution.ports)


@dataclass(frozen=True)
class _System:
    key: tuple
    geometry: Geometry
    basis: list
    matrix: torch.Tensor
    factors: tuple[torch.Tensor, torch.Tensor]


def _host(value):
    return (
        value.detach().resolve_conj().cpu().numpy() if torch.is_tensor(value) else np.asarray(value)
    )


def _snapshot(value):
    """Do not let an array handed to a caller alias a reusable solver tensor."""
    array = _host(value)
    return np.frombuffer(array.tobytes(), dtype=array.dtype).reshape(array.shape)


def _load_warning(model, geom):
    """LOAD warns if an earlier card already gave a segment nonzero impedance."""
    if len(model.loads) < 2:
        return False
    tags = np.repeat([w.tag for w in model.wires], [w.n for w in model.wires])
    seen = set()
    for index, (_, tag, first, last, *_) in enumerate(model.loads):
        chosen = np.flatnonzero(tags == tag) if tag else np.arange(len(tags))
        chosen = chosen[(first or 1) - 1 : last or len(chosen)]
        if not seen.isdisjoint(chosen):
            prior = Plan(replace(model, loads=model.loads[:index]))
            value = _host(prior.model_loads(geom))[chosen] / _host(geom.length)[chosen]
            if np.any(abs(value.real) + abs(value.imag) > 1e-20):
                return True
        seen.update(chosen)
    return False


def _prepare(event, plan, system):
    key = (event.job, replace(event.model, sources=()), event.kh)
    if not event.matrix_setup:
        if system is None or system.key != key:
            raise AssertionError("invalid structure reuse")
        return system, 0.0, 0.0
    before = process_time()
    geometry = plan.geometry()
    basis = plan.basis(geometry)
    matrix = plan.assemble(geometry, basis, order="legacy", tile=64)
    filled = process_time()
    factors = torch.linalg.lu_factor(matrix)
    factored = process_time()
    return _System(key, geometry, basis, matrix, factors), filled - before, factored - filled


def _solve(event, plan, system, fill_time, factor_time):
    if tuple(i + 1 for i in plan.feeds) != tuple(i for _, i in event.feeds):
        raise AssertionError("mismatched feed selection")
    g = system.geometry
    networks = terminals = ()
    network_loss = kcl = 0.0
    if event.networks:
        network = solve_network(
            plan, g, system.basis, system.matrix, event.networks, factors=system.factors
        )
        abc = network.abc
        source = network.source_current
        network_loss = float(network.network_loss)
        kcl = float(network.kcl_error)
        networks = network.networks
        tags = event.tags
        terminals = tuple(
            Port(tags[i - 1], i, complex(v), complex(c))
            for i, v, c in zip(
                network.terminal_segments,
                network.terminal_voltage,
                network.terminal_current,
                strict=True,
            )
        )
    else:
        coeff = torch.linalg.lu_solve(*system.factors, plan.rhs(g)[:, None])[:, 0]
        abc = plan.currents(g, system.basis, coeff)
        source = (abc[0] + abc[2])[plan.feeds]
    ports = tuple(
        Port(tag, i, complex(plan.voltage[i - 1]), complex(c))
        for (tag, i), c in zip(event.feeds, source, strict=True)
    )
    current = abc[0] + abc[2]
    accepted = sum(port.power for port in ports)
    loss = float(0.5 * (abs(current) ** 2 * plan.model_loads(g).real).sum())
    geom = Geometry(*map(_snapshot, (g.center, g.direction, g.length, g.radius, g.wavelength)))
    rho = charge(g, abc, plan.m.f * 1e6)
    if not np.isfinite([accepted, loss, network_loss, kcl]).all() or accepted <= 0:
        raise ArithmeticError("invalid accepted power or loss")
    if not (np.isfinite(_host(current)).all() and np.isfinite(_host(rho)).all()):
        raise ArithmeticError("nonfinite current or charge")
    solution = Solution(
        geom,
        _snapshot(current),
        _snapshot(rho),
        ports,
        accepted,
        loss,
        network_loss,
        networks,
        terminals,
        kcl,
        fill_time,
        factor_time,
        _load_warning(plan.m, g),
    )
    return solution, abc


def _observe(plan, geom, abc, solution, grid):
    points = np.array(list(grid.samples()), dtype=float)
    chunks = []
    for start in range(0, len(points), 128):
        part = points[start : start + 128]
        if grid.kind == "RP":
            theta, phi = plan.alg.arr(part * NEC2.radians_per_degree).T
            et, ep = plan.field(geom, abc, theta, phi)
            chunks.append(np.stack((_host(et), _host(ep)), axis=1))
        else:
            e, h = fields(geom, abc, part, kh=plan.kh)
            chunks.append(e if grid.kind == "NE" else h)
    values = np.concatenate(chunks)
    if not np.isfinite(values).all():
        raise ArithmeticError(f"nonfinite {grid.kind} result")
    data = None
    if grid.kind == "RP":
        data = pattern(grid, points, values, solution.accepted, float(geom.wavelength))
        for item in dataclass_fields(data):
            array = getattr(data, item.name)
            if isinstance(array, np.ndarray):
                array.setflags(write=False)
    points.setflags(write=False)
    values.setflags(write=False)
    return Observation(grid, points, values, data)


def execute(program: Program) -> Iterator[Result]:
    """Yield one result per action. Reuse factors only on explicit drive restarts."""
    previous = system = None
    for event in program.executions:
        key = (event.job, event.model, event.kh, event.networks)
        try:
            if event.new_solution:
                plan = Plan(event.model, kh=event.kh, profile=NEC2)
                system, fill, factor = _prepare(event, plan, system)
                solution, abc = _solve(event, plan, system, fill, factor)
                previous = key
            elif previous != key:
                raise AssertionError("attempted reuse across a state change")
            observations = tuple(
                _observe(plan, system.geometry, abc, solution, r) for r in event.requests
            )
            yield Result(event, solution, observations)
        except ValueError as exc:
            raise Unsupported(event.trigger, str(exc)) from exc
        except (ArithmeticError, torch.linalg.LinAlgError) as exc:
            raise ArithmeticError(
                f"line {event.trigger.line} ({event.trigger.code}): {exc}"
            ) from exc
