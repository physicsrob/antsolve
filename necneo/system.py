"""Prepare a structure once and reuse it across drives and observations."""

from dataclasses import dataclass, replace
from functools import cached_property
from time import process_time

import torch

from .cards import Unsupported
from .kernels import NEC2, Geometry, Plan, mixed, somnec
from .kernels.arrays import snapshot
from .kernels.extension import Blocks, Dense, Factor, Partition
from .ngf import SavedGreen, save_green
from .requests import Program


@dataclass(frozen=True)
class System:
    key: tuple
    geometry: Geometry
    basis: list
    surface: mixed.PatchGeometry | None
    loads: torch.Tensor
    factors: Factor
    matrix: torch.Tensor | None
    added_unknowns: int = 0

    @cached_property
    def host_geometry(self) -> Geometry:
        """Every excitation on this structure shares one read-only snapshot."""
        g = self.geometry
        return Geometry(*map(snapshot, (g.center, g.direction, g.length, g.radius, g.wavelength)))


def wire_plan(
    program: Program, *, index: int | None = None, ground_table: somnec.GroundTable | None = None
) -> Plan:
    """Select a voltage-driven wire calculation for low-level tensor work.

    Use a zero-based execution index for a multi-action program. The returned
    plan covers matrix assembly, the ordinary voltage RHS and wire currents.
    Use execute() for network terminals, other drives and full report products.
    """
    if not isinstance(program, Program):
        raise TypeError("wire_plan requires a parsed Program")
    actions = program.executions
    if not actions:
        raise ValueError("this program has no calculations")
    if index is None:
        if len(actions) != 1:
            raise ValueError("choose an execution index from program.executions")
        index = 0
    if type(index) is not int or not 0 <= index < len(actions):
        raise IndexError("execution index out of range")
    event = actions[index]
    if event.writes_green or event.green is not None:
        raise Unsupported(event.trigger, "use execute() for WG or GF calculations")
    if event.model.patches:
        raise Unsupported(event.trigger, "use execute() for surfaces and mixed geometry")
    if event.networks:
        raise Unsupported(event.trigger, "use execute() for NT and TL networks")
    if event.incident is not None or event.source_kind != 0 or not event.model.sources:
        raise Unsupported(event.trigger, "wire_plan requires an ordinary EX 0 voltage drive")
    grids = program_grids(program, ground_table)
    grid = grids.get(event.job) if event.model.ground == 2 else None
    return execution_plan(event, program.dialect, grid, None, None)


def execution_plan(event, dialect, table, saved, active) -> Plan:
    """Reuse topology and drive mapping when only the incidence changes."""
    if active is not None and not event.matrix_setup and active.m.sources == event.model.sources:
        return active
    wires = replace(event.model, patches=())
    kh = event.kh
    if dialect == "free" and saved is not None and saved.model.unknowns == event.model.unknowns:
        # Unextended GF skips CMNGF in NEC2DX. NEFLD still uses the last
        # matrix fill's /DATAJ/ values, zero at program start. This is
        # local to execute() and does not affect the echoed controls.
        kh = active.kh if active is not None else 0.0
        wires = replace(wires, ek=active.ek if active is not None else False)
    return Plan(wires, kh=kh, profile=NEC2, ground_table=table)


def _complete(plan, geometry, basis, surface, loads):
    matrix = (
        plan.assemble(geometry, basis, loads=loads) if plan.n else plan.voltage.new_empty((0, 0))
    )
    if surface is not None:
        matrix = mixed.assemble(plan, geometry, basis, matrix, surface)
    return matrix


def _save(event, matrix, dialect, table):
    return save_green(
        event.model,
        matrix,
        dialect=dialect,
        comments=event.green.comments,
        ground_table=table,
        kh=event.kh,
        reserve=event.ordinal == 1,
    )


def prepare(event, plan: Plan, previous, dialect, table, saved: SavedGreen | None, retain=False):
    """Return the system, CPU times and any new file for this event.

    The last full operator is needed only if a later WG can request its
    serialization. A GF continuation always consumes the stored factors.
    """
    model = event.model
    key = (event.job, replace(model, sources=()), event.kh)
    if not event.matrix_setup:
        if previous is None or previous.key != key:
            raise AssertionError("invalid structure reuse")
        result = None
        if event.writes_green:
            if isinstance(previous.factors, SavedGreen):
                result = previous.factors
            else:
                result = _save(event, previous.matrix, dialect, table)
        return previous, 0.0, 0.0, result

    before = process_time()
    geometry = plan.geometry()
    basis = plan.basis(geometry)
    surface = None
    if model.patches:
        surface = mixed.PatchGeometry.from_model(model.patches, geometry.wavelength, plan.alg)
    count = saved.model.n if saved is not None else 0
    loads = plan.model_loads(geometry, start=count)
    if saved is not None and saved.loading:
        loads[:count] = plan.alg.arr(saved.loading, "complex128") * geometry.length[:count]
    applied = loads if model.loads or (saved is not None and saved.loading) else None
    matrix = output = None
    added = 0
    if saved is None:
        matrix = _complete(plan, geometry, basis, surface, applied)
        filled = process_time()
        if event.writes_green:
            output = _save(event, matrix, dialect, table)
            factors = output
        else:
            factors = Dense.factor(matrix)
    else:
        partition = Partition.from_plan(plan, model, saved.model)
        added = partition.size
        if not added:
            filled = process_time()
            factors = saved
        else:
            if surface is None:
                blocks = Blocks.wires(partition, plan, geometry, basis, applied)
            else:
                # Mixed contact corrections act on the wire diagonal too.
                whole = _complete(plan, geometry, basis, surface, applied)
                blocks = Blocks.from_matrix(partition, whole)
            filled = process_time()
            factors = blocks.factor(saved)
    system = System(
        key, geometry, basis, surface, loads, factors, matrix if retain else None, added
    )
    return system, filled - before, process_time() - filled, output


def program_grids(program, supplied):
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
