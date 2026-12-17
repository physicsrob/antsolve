"""Run the ordered program and yield unrounded measurements at each action."""

from dataclasses import replace
from typing import Iterator

import numpy as np
import torch

from .cards import Unsupported
from .coupling import CouplingSweep
from .kernels import Plan, charge, somnec
from .kernels.arrays import host, snapshot
from .kernels.discontinuity import solve as solve_discontinuity
from .kernels.incident import plane_rhs
from .networks import solve_network
from .observations import observe
from .requests import Program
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


def execute(
    program: Program, *, ground_table: somnec.GroundTable | None = None
) -> Iterator[Result | GreenResult]:
    """Yield one result per action. A GN 2 table lasts until GF loads another."""
    grids = program_grids(program, ground_table)
    saved = None
    keep = {e.job for e in program.executions if e.writes_green and not e.matrix_setup}
    previous = system = active = None
    coupling = CouplingSweep()
    summaries = Summaries()
    for event in program.executions:
        key = (event.job, event.model, event.kh, event.networks, event.incident, event.source_kind)
        pairs = ()
        try:
            if event.new_solution or event.writes_green:
                incoming = None
                if event.green is not None and not event.writes_green:
                    incoming = event.green.external if event.green.external is not None else saved
                    if incoming is None:
                        raise AssertionError("missing WG producer")
                grid = grids.get(event.job) if event.model.ground == 2 else None
                active = execution_plan(event, program.dialect, grid, incoming, active)
                if event.matrix_setup:
                    # Drop the previous dense factors before allocating a new system.
                    system = None
                system, fill, factor, output = prepare(
                    event,
                    active,
                    system,
                    program.dialect,
                    grid,
                    incoming,
                    event.job in keep,
                )
                if event.writes_green:
                    saved = output
                    yield GreenResult(
                        event, output, fill, factor, _load_warning(active.m, system.geometry)
                    )
                    continue
                plan = active
                solution, abc, patch_currents = _solve(event, plan, system, fill, factor)
                previous = key
                pairs = coupling.add(event, solution, system.key)
            elif previous != key:
                raise AssertionError("attempted reuse across a state change")
            observations = tuple(
                observe(
                    plan, system, abc, patch_currents, solution, r, program.dialect, event.incident
                )
                for r in event.requests
            )
            impedance, receiving = summaries.add(event, solution)
            yield Result(
                execution=event,
                solution=solution,
                observations=observations,
                coupling=pairs,
                impedance_sweep=impedance,
                receiving=receiving,
                added_unknowns=system.added_unknowns,
            )
        except ValueError as exc:
            raise Unsupported(event.trigger, str(exc)) from exc
        except (ArithmeticError, torch.linalg.LinAlgError) as exc:
            raise ArithmeticError(
                f"line {event.trigger.line} ({event.trigger.code}): {exc}"
            ) from exc
