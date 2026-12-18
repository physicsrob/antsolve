"""Run the ordered program and yield unrounded measurements at each action."""

from collections.abc import Callable, Iterator
from dataclasses import dataclass, replace
from functools import partial

import numpy as np
import torch

from .cards import Unsupported
from .coupling import CouplingSweep
from .kernels import Plan, charge, somnec
from .kernels.arrays import host, snapshot
from .kernels.discontinuity import solve as solve_discontinuity
from .kernels.incident import plane_rhs
from .networks import solve_network
from .ngf import SavedGreen
from .observations import observe, project_nec2
from .requests import Execution, Grid, Program
from .results import GreenResult, Port, Result, Solution
from .summaries import Summaries
from .system import execution_plan, prepare, program_grids


def _load_warning(model, geom, start=0):
    """LOAD warns if an earlier card already gave a segment nonzero impedance."""
    if len(model.loads) < 2:
        return False
    tags = np.repeat([w.tag for w in model.wires], [w.n for w in model.wires])
    seen = set()
    for index, (_, tag, first, last, *_) in enumerate(model.loads):
        chosen = np.flatnonzero(tags == tag) if tag else np.arange(len(tags))
        if start and (tag or not first):
            chosen = chosen[chosen >= start]
        chosen = chosen[(first or 1) - 1 : last or len(chosen)]
        if not seen.isdisjoint(chosen):
            prior = Plan(replace(model, loads=model.loads[:index]))
            value = (
                host(prior.model_loads(geom, start=start, repeat=False))[chosen]
                / host(geom.length)[chosen]
            )
            if np.any(abs(value.real) + abs(value.imag) > 1e-20):
                return True
        seen.update(chosen)
    return False


def _solve(event, plan, system, fill_time, factor_time):
    if tuple(i + 1 for i in plan.feeds) != tuple(i for _, i in event.feeds):
        raise AssertionError("mismatched feed selection")
    g = system.geometry
    patch_currents = plan.voltage.new_empty((0, 3))
    networks = terminals = ()
    network_loss = kcl = 0.0
    if event.networks:
        network = solve_network(
            plan,
            g,
            system.basis,
            system.factors,
            event.networks,
            patch_count=len(event.model.patches),
            asymmetry=event.asymmetry,
        )
        abc = network.abc
        if system.surface is not None:
            patch_currents = system.surface.currents(network.patch_coefficients)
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
    elif event.source_kind == 5:
        abc, source = solve_discontinuity(plan, g, system.basis, system.factors)
    else:
        if event.incident is not None:
            rhs = plane_rhs(event.incident, g, system.surface, plan.ground, plan.soil, plan.profile)
        else:
            rhs = plan.rhs(g)
            if system.surface is not None:
                rhs = torch.cat((rhs, rhs.new_zeros(2 * len(event.model.patches))))
        coeff = system.factors.solve(rhs)
        abc = plan.currents(g, system.basis, coeff[: plan.n])
        if system.surface is not None:
            patch_currents = system.surface.currents(coeff[plan.n :])
        source = (abc[0] + abc[2])[plan.feeds]
    ports = tuple(
        Port(tag, i, complex(plan.voltage[i - 1]), complex(c))
        for (tag, i), c in zip(event.feeds, source, strict=True)
    )
    current = abc[0] + abc[2]
    accepted = sum(port.power for port in ports)
    loss = float(0.5 * (abs(current) ** 2 * system.loads.real).sum())
    geom = system.host_geometry
    rho = charge(g, abc, plan.m.f * 1e6)
    # MAIN retains the sign of NETWK's total input power. Zero would
    # make both the efficiency and voltage-source gain undefined.
    if not np.isfinite([accepted, loss, network_loss, kcl]).all() or (
        event.incident is None and accepted == 0
    ):
        raise ArithmeticError("invalid accepted power or loss")
    if not all(np.isfinite(host(x)).all() for x in (current, patch_currents, rho)):
        raise ArithmeticError("nonfinite current or charge")
    solution = Solution(
        geometry=geom,
        currents=snapshot(current),
        patch_currents=snapshot(patch_currents),
        charge=snapshot(rho),
        ports=ports,
        accepted=accepted if event.incident is None else None,
        loss=loss,
        network_loss=network_loss,
        networks=networks,
        terminals=terminals,
        kcl_error=kcl,
        fill_seconds=fill_time,
        factor_seconds=factor_time,
        multiply_loaded=_load_warning(plan.m, g, event.green.model.n if event.green else 0),
        asymmetry=network.asymmetry if event.networks else None,
        network_pivots=network.network_pivots if event.networks else (),
    )
    return solution, abc, patch_currents


@dataclass(frozen=True)
class _Response:
    """Unrounded measurements and a field projector for this drive only.

    project(grid, points) returns complex128 values in the units and column
    order of Observation, with the exact shape of the requested host array.
    """

    solution: Solution
    project: Callable[[Grid, np.ndarray], np.ndarray]
    # Some formulations use work currents distinct from reported center samples.
    coupling_currents: np.ndarray | None = None


@dataclass(frozen=True)
class _Prepared:
    """Operations bound to one structure at one frequency, private to this run."""

    excite: Callable[[Execution], _Response]
    # Effective (EK, KH) for comparing CP drives. An unextended native GF
    # always uses the same saved operator, whose controls are unavailable.
    controls: tuple[bool, float | None] | None
    save: Callable[[Execution], GreenResult] | None = None
    added_unknowns: int = 0


class _NEC2:
    """Retain the last plan for NEC-2 source mapping and unextended GF conventions."""

    def __init__(self, program, ground_table):
        self.dialect = program.dialect
        self.grids = program_grids(program, ground_table)
        self.active = None

    def build(self, actions, incoming):
        event = actions[0]
        retain = not event.writes_green and any(a.writes_green for a in actions)
        table = self.grids.get(event.job) if event.model.ground == 2 else None
        self.active = execution_plan(event, self.dialect, table, incoming, self.active)
        system, fill, factor = prepare(event, self.active, self.dialect, table, incoming, retain)
        output = None

        def bind(action):
            # EX may change the RHS and port addresses without another matrix fill.
            if action.matrix_setup:
                return self.active, fill, factor
            self.active = execution_plan(action, self.dialect, table, incoming, self.active)
            return self.active, 0.0, 0.0

        def excite(action):
            plan, fill_time, factor_time = bind(action)
            solution, abc, patches = _solve(action, plan, system, fill_time, factor_time)
            project = partial(project_nec2, plan, system, abc, patches, self.dialect)
            return _Response(solution, project)

        def save(action):
            nonlocal output
            plan, fill_time, factor_time = bind(action)
            if output is None:
                output = system.save(action, self.dialect, table)
            warning = _load_warning(plan.m, system.geometry)
            return GreenResult(action, output, fill_time, factor_time, warning)

        controls = self.active.ek, self.active.kh
        if incoming is not None and not system.added_unknowns:
            controls = None
        return _Prepared(excite, controls, save, system.added_unknowns)


def _sharing_setup(executions, start):
    """Include only the scheduled actions that use this particular preparation."""
    end = start + 1
    while end < len(executions) and not executions[end].matrix_setup:
        end += 1
    return executions[start:end]


def _schedule(
    program: Program,
    build: Callable[[tuple[Execution, ...], SavedGreen | None], _Prepared],
    *,
    solver: str = "nec2",
    subdivisions: int | tuple[int, ...] = 1,
) -> Iterator[Result | GreenResult]:
    """Consume resolved actions in order, sharing only within this iterator.

    Each setup replaces the structure, each drive replaces its response, and
    additional observations use that response unchanged. A save needs no drive.
    The builder sees this setup's actions and any incoming file. It can retain
    just the data required by the scheduled drives and saves.
    """
    # Only an in-program GF needs a WG after the file has been yielded.
    # One producer can have several readers across unrelated NX jobs.
    last_read = {
        e.green.line: i
        for i, e in enumerate(program.executions)
        if e.matrix_setup
        and e.green is not None
        and not e.writes_green
        and e.green.external is None
    }
    saved = prepared = response = None
    setup_key = drive_key = None
    coupling = CouplingSweep()
    summaries = Summaries()
    for index, event in enumerate(program.executions):
        # A reused setup requires the same request. CP can span separate
        # setups, so compare the resolved controls of the actual operators.
        structure = replace(event.model, sources=(), ek=False)
        setup = (
            event.job,
            structure,
            event.model.ek,
            event.ek_explicit,
            event.kh,
            event.kh_explicit,
        )
        drive = event.model.sources, event.networks, event.incident, event.source_kind
        pairs = ()
        try:
            if event.matrix_setup:
                incoming = None
                if event.green is not None and not event.writes_green:
                    incoming = event.green.external if event.green.external is not None else saved
                    if incoming is None:
                        raise AssertionError("missing WG producer")
                    if last_read.get(event.green.line) == index:
                        saved = None
                # Both callbacks may retain the current dense factors. Drop them
                # before starting the next allocation, even on a long sweep.
                prepared = response = None
                prepared = build(_sharing_setup(program.executions, index), incoming)
                setup_key = setup
            elif setup_key != setup:
                raise AssertionError("invalid structure reuse")
            if event.writes_green:
                if prepared.save is None:
                    raise ValueError("the selected solver cannot save this structure")
                action = prepared.save(event)
                saved = action.file if event.trigger.line in last_read else None
                yield action
                del action
                continue
            if event.new_solution:
                response = prepared.excite(event)
                drive_key = drive
                pairs = coupling.add(
                    event,
                    response.solution,
                    (structure, prepared.controls),
                    target_currents=response.coupling_currents,
                )
            elif response is None or drive_key != drive:
                raise AssertionError("attempted reuse across a state change")
            solution = response.solution
            observations = tuple(
                observe(solution, response.project, grid, event.incident) for grid in event.requests
            )
            impedance, receiving = summaries.add(event, solution)
            yield Result(
                execution=event,
                solution=solution,
                observations=observations,
                coupling=pairs,
                impedance_sweep=impedance,
                receiving=receiving,
                added_unknowns=prepared.added_unknowns,
                solver=solver,
                subdivisions=subdivisions,
            )
        except Unsupported:
            raise
        except ValueError as exc:
            raise Unsupported(event.trigger, str(exc)) from exc
        except (ArithmeticError, torch.linalg.LinAlgError) as exc:
            raise ArithmeticError(
                f"line {event.trigger.line} ({event.trigger.code}): {exc}"
            ) from exc


def execute(
    program: Program, *, ground_table: somnec.GroundTable | None = None
) -> Iterator[Result | GreenResult]:
    """Yield one result per action. A GN 2 table lasts until GF loads another."""
    if not isinstance(program, Program):
        raise TypeError("execute requires a parsed Program")
    for event in program.executions:
        if event.green and event.green.external and not event.green.external.native:
            raise Unsupported(event.trigger, "NEC-2 requires native saved factors")
    yield from _schedule(program, _NEC2(program, ground_table).build)
