"""Prepare a structure once and reuse it across drives and observations."""

from dataclasses import dataclass, replace
from time import process_time

import torch

from .kernels import Geometry, Plan, mixed
from .kernels.extension import Blocks, Dense, Factor, Partition
from .ngf import SavedGreen, save_green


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


def _complete(plan, geometry, basis, surface, loads):
    matrix = (
        plan.assemble(geometry, basis, loads=loads)
        if plan.n
        else plan.voltage.new_empty((0, 0))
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
    system = System(key, geometry, basis, surface, loads, factors, matrix if retain else None, added)
    return system, filled - before, process_time() - filled, output
