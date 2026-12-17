"""Run the ordered program and yield unrounded measurements at each action."""

from dataclasses import replace
from typing import Iterator

import numpy as np
import torch

from .arrays import host, snapshot
from .cards import Unsupported
from .coupling import compute as compute_coupling
from .kernels import NEC2, Plan, charge, somnec
from .kernels.discontinuity import solve as solve_discontinuity
from .kernels.incident import plane_rhs
from .networks import solve_network
from .observations import observe
from .requests import Program
from .results import GreenResult, Port, Result, Solution
from .summaries import Summaries
from .system import prepare, program_grids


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
            value = host(prior.model_loads(geom,start=start,repeat=False))[chosen] / host(geom.length)[chosen]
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
    if not np.isfinite([accepted, loss, network_loss, kcl]).all() or (
        event.incident is None and accepted <= 0
    ):
        raise ArithmeticError("invalid accepted power or loss")
    if not all(np.isfinite(host(x)).all() for x in (current, patch_currents, rho)):
        raise ArithmeticError("nonfinite current or charge")
    solution = Solution(
        geom,
        snapshot(current),
        snapshot(patch_currents),
        snapshot(rho),
        ports,
        accepted if event.incident is None else None,
        loss,
        network_loss,
        networks,
        terminals,
        kcl,
        fill_time,
        factor_time,
        _load_warning(plan.m, g, event.green.model.n if event.green else 0),
        network.asymmetry if event.networks else None,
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
    cp_group = cp_matrix = None
    summaries = Summaries()
    rows = []
    for event in program.executions:
        key = (event.job, event.model, event.kh, event.networks, event.incident, event.source_kind)
        pairs = ()
        try:
            if event.new_solution or event.writes_green:
                wires = replace(event.model, patches=())
                incoming = None
                if event.green is not None and not event.writes_green:
                    incoming = event.green.external if event.green.external is not None else saved
                    if incoming is None:
                        raise AssertionError("missing WG producer")
                grid = grids.get(event.job) if wires.ground == 2 else None
                # An incident-angle sweep changes only the right-hand side.
                # Reuse the source mapping when the wire drives also agree.
                if event.matrix_setup or active is None or active.m.sources != wires.sources:
                    kh = event.kh
                    if (
                        program.dialect == "free"
                        and incoming is not None
                        and incoming.model.unknowns == event.model.unknowns
                    ):
                        # Unextended GF skips CMNGF in NEC2DX. NEFLD still
                        # uses the last matrix fill's /DATAJ/ values, zero
                        # at program start. The echoed controls stay intact.
                        kh = active.kh if active is not None else 0.0
                        wires = replace(wires, ek=active.ek if active is not None else False)
                    active = Plan(wires, kh=kh, profile=NEC2, ground_table=grid)
                system, fill, factor, output = prepare(
                    event, active, system, program.dialect, grid, incoming, event.job in keep,
                )
                if event.writes_green:
                    saved = output
                    yield GreenResult(event, output, fill, factor, _load_warning(wires, system.geometry))
                    continue
                plan = active
                solution, abc, patch_currents = _solve(event, plan, system, fill, factor)
                previous = key
                if targets := event.coupling:
                    # COUPLE samples one ordered drive at a time. Reused
                    # observations never count as a second drive.
                    if cp_group != (event.job, event.coupling_line):
                        cp_group = (event.job, event.coupling_line)
                        cp_matrix = None
                        rows = []
                    if len(rows) == len(targets):
                        raise ValueError("a new CP group is required after a completed sequence")
                    if (
                        len(solution.ports) == 1
                        and solution.ports[0].segment == targets[len(rows)][2]
                    ):
                        if rows and cp_matrix != system.key:
                            raise ValueError("structure changed between CP drives")
                        cp_matrix = system.key
                        indices = [s[2] - 1 for s in targets]
                        rows.append(solution.currents[indices] / solution.ports[0].voltage)
                        if len(rows) == len(targets):
                            pairs = compute_coupling(targets, rows)
            elif previous != key:
                raise AssertionError("attempted reuse across a state change")
            observations = tuple(
                observe(
                    plan, system, abc, patch_currents, solution, r, program.dialect, event.incident
                )
                for r in event.requests
            )
            impedance, receiving = summaries.add(event, solution)
            yield Result(event, solution, observations, pairs, impedance, receiving, system.added_unknowns)
        except ValueError as exc:
            raise Unsupported(event.trigger, str(exc)) from exc
        except (ArithmeticError, torch.linalg.LinAlgError) as exc:
            raise ArithmeticError(
                f"line {event.trigger.line} ({event.trigger.code}): {exc}"
            ) from exc
