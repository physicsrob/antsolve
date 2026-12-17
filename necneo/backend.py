"""Run the ordered NEC-2 program and return unrounded results, independently of printing."""

from dataclasses import dataclass, fields as dataclass_fields, replace
from typing import Iterator

import numpy as np
import torch

from .coupling import Coupling, compute as compute_coupling
from .kernels import NEC2, Geometry, Plan, charge, fields, mixed
from .kernels import somnec
from .kernels.discontinuity import solve as solve_discontinuity
from .kernels.ground_wave import field as ground_wave_field
from .kernels.near import dx_curl
from .kernels.incident import plane_rhs
from .ngf import SavedGreen
from .system import prepare
from .networks import Asymmetry, Network, solve_network
from .pattern import Pattern, pattern
from .summaries import ImpedanceSweep, ReceivingPattern, Summaries
from .cards import Unsupported
from .requests import Execution, Grid, Program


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

    Patch currents are Cartesian surface densities in A/m, one (x,y,z)
    triple per patch. Wire-only jobs return an empty (0,3) array.
    Geometry is normalized to the wavelength in metres. Source currents
    include the external circuit. Terminal currents describe the wire only.
    With an incident wave there are no ports or feed-based power budget.
    The accepted and radiated power attributes are then None.
    """

    geometry: Geometry
    currents: np.ndarray
    patch_currents: np.ndarray
    charge: np.ndarray
    ports: tuple[Port, ...]
    accepted: float | None
    loss: float
    network_loss: float
    networks: tuple[Network, ...]
    terminals: tuple[Port, ...]
    kcl_error: float
    fill_seconds: float
    factor_seconds: float
    multiply_loaded: bool
    asymmetry: Asymmetry | None = None

    @property
    def radiated(self) -> float | None:
        if self.accepted is None:
            return None
        return self.accepted - self.loss - self.network_loss


@dataclass(frozen=True)
class Observation:
    """RP points are (theta, phi) in degrees and values are complex rE in V.

    RP 1 returns (rho in m, phi in degrees, z in m) with complex theta,
    phi and radial E in V/m at that point, including propagation phase.
    NE/NH points are Cartesian metres and values are complex XYZ components
    in V/m or A/m. Only RP 0 includes a pattern.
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
    coupling: tuple[Coupling, ...] = ()
    impedance_sweep: ImpedanceSweep | None = None
    receiving: ReceivingPattern | None = None
    added_unknowns: int = 0

    @property
    def frequency_mhz(self) -> float:
        return self.execution.model.f

    @property
    def impedances(self) -> tuple[complex, ...]:
        return tuple(port.impedance for port in self.solution.ports)


@dataclass(frozen=True)
class GreenResult:
    """A WG factorization has no drive, feed, currents or power budget."""

    execution: Execution
    file: SavedGreen
    fill_seconds: float
    factor_seconds: float
    multiply_loaded: bool

    @property
    def geometry(self):
        return self.file.geometry


def _host(value):
    return (
        value.detach().resolve_conj().cpu().numpy() if torch.is_tensor(value) else np.asarray(value)
    )


def _snapshot(value):
    """Do not let an array handed to a caller alias a reusable solver tensor."""
    array = _host(value)
    return np.frombuffer(array.tobytes(), dtype=array.dtype).reshape(array.shape)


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
            value = _host(prior.model_loads(geom,start=start,repeat=False))[chosen] / _host(geom.length)[chosen]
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
    geom = Geometry(*map(_snapshot, (g.center, g.direction, g.length, g.radius, g.wavelength)))
    rho = charge(g, abc, plan.m.f * 1e6)
    if not np.isfinite([accepted, loss, network_loss, kcl]).all() or (
        event.incident is None and accepted <= 0
    ):
        raise ArithmeticError("invalid accepted power or loss")
    if not all(np.isfinite(_host(x)).all() for x in (current, patch_currents, rho)):
        raise ArithmeticError("nonfinite current or charge")
    solution = Solution(
        geom,
        _snapshot(current),
        _snapshot(patch_currents),
        _snapshot(rho),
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


def _near(plan, system, abc, currents, points, kind, dialect):
    # The input profile determines NHFLD. Choosing another print layout
    # must not change a field that was already computed.
    magnetic = kind == "NH"
    curl = magnetic and plan.ground == 2 and dialect == "free"
    g = system.geometry
    if plan.n:
        e, h = fields(g, abc, points, plan=plan, dx_ground_h=curl)
        values = h if magnetic else e
    else:
        if plan.ground != -1 and (points[:, 2] < 0).any():
            raise ValueError("near-field observation below ground")
        values = np.zeros_like(points, dtype=np.complex128)
    if system.surface is None:
        return values

    def patches(samples, magnetic=False):
        return _host(
            mixed.near_field(plan, g, system.surface, currents, samples, magnetic=magnetic)
        )

    extra = dx_curl(patches, points, g.wavelength) if curl else patches(points, magnetic)
    return values + extra


def _observe(plan, system, abc, patch_currents, solution, grid, dialect, incident):
    geom = system.geometry
    points = np.array(list(grid.samples()), dtype=float)
    chunks = []
    for start in range(0, len(points), 128):
        part = points[start : start + 128]
        if grid.kind == "RP" and grid.mode == 1:
            rho, phi, z = plan.alg.arr(part).T
            field = ground_wave_field(plan, geom, abc, rho, phi * NEC2.radians_per_degree, z)
            chunks.append(np.stack(tuple(map(_host, field)), axis=1))
        elif grid.kind == "RP":
            theta, phi = plan.alg.arr(part * NEC2.radians_per_degree).T
            et, ep = plan.field(geom, abc, theta, phi, mode=grid.mode, cliff=grid.cliff)
            if system.surface is not None:
                pt, pp = mixed.field(plan, geom, system.surface, patch_currents, theta, phi)
                et, ep = et + pt, ep + pp
            chunks.append(np.stack((_host(et), _host(ep)), axis=1))
        else:
            chunks.append(_near(plan, system, abc, patch_currents, part, grid.kind, dialect))
    values = np.concatenate(chunks)
    if not np.isfinite(values).all():
        raise ArithmeticError(f"nonfinite {grid.kind} result")
    data = None
    if grid.kind == "RP" and grid.mode != 1:
        data = pattern(
            grid,
            points,
            values,
            solution.accepted,
            float(geom.wavelength),
            incident=incident,
            radiated=solution.radiated,
        )
        for item in dataclass_fields(data):
            array = getattr(data, item.name)
            if isinstance(array, np.ndarray):
                array.setflags(write=False)
    points.setflags(write=False)
    values.setflags(write=False)
    return Observation(grid, points, values, data)


def _program_grids(program, supplied):
    """Validate the live SOMNEC table at every job before the first solve.

    GFIL reads a stored grid into GGRID. Later NX jobs inherit that table,
    even when the external unit 21 file would have supplied a different one.
    """
    if supplied is not None and not isinstance(supplied, somnec.GroundTable):
        raise ValueError("expected a SOMNEC GroundTable")
    first = embedded = None
    grids = {}
    expected = supplied.epsc if supplied is not None else None
    for event in program.executions:
        model = event.model
        if model.ground != 2:
            continue
        if event.green is not None and event.green.external is not None and embedded is None:
            embedded = event.green.external.ground_table
            expected = embedded.epsc
        grids[event.job] = embedded
        eps, sigma = model.soil
        epsc = complex(eps, -sigma * NEC2.wavelength(model.f) * NEC2.soil_loss)
        if first is None and embedded is None:
            first = event
            if expected is None:
                expected = epsc
        if not somnec.matches(expected, epsc):
            raise Unsupported(
                event.trigger,
                f"GN 2 requires a single matching SOMNEC table across jobs and frequencies "
                f"(job {event.job}, {model.f:g} MHz)",
            )
    if first is None:
        if supplied is not None and not grids:
            raise ValueError("a ground table requires GN 2")
        return grids
    if supplied is not None:
        # Own a snapshot even when execute() yields between jobs.
        initial = somnec.GroundTable(
            supplied.epsc, tuple(region.detach().cpu().clone() for region in supplied.regions)
        )
    else:
        try:
            initial = somnec.generate(*first.model.soil, first.model.f)
        except (ArithmeticError, ValueError) as exc:
            raise Unsupported(first.trigger, f"GN 2 table generation failed: {exc}") from exc
    return {job: initial if grid is None else grid for job, grid in grids.items()}


def execute(
    program: Program, *, ground_table: somnec.GroundTable | None = None
) -> Iterator[Result | GreenResult]:
    """Yield one result per action. A GN 2 table lasts until GF loads another."""
    grids = _program_grids(program, ground_table)
    saved = None
    keep = {e.job for e in program.executions if e.writes_green and not e.matrix_setup}
    previous = system = None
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
                active = Plan(wires, kh=event.kh, profile=NEC2, ground_table=grid)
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
                _observe(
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
