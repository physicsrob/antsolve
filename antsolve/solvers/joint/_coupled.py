"""Solve thin wires, round conductors and dielectric solids as one dense system.

Distances are metres and phasors are peak values with exp(+j omega t). The
wire block, when present, comes first, followed by the round tubes and then
the solids. Only the lower triangle of interactions is integrated.
"""

from dataclasses import dataclass

import torch

from . import _wire, _wire_round, _wire_solid, budget, mesh
from ._system import Operators
from .assembly import Reactions, live
from .solve import _materials
from .types import K_PER_HZ, Currents, Surface, _shape

_ORDER = 11  # self reactions of tubes and solids
_MUTUAL_ORDER = 8  # body pairs, wire samples and wire-to-body reactions


@dataclass(frozen=True, eq=False)
class Coupled:
    """Solved currents of one drive at one frequency.

    bodies lists the tubes in the given order, then the solids in mapping
    order. incident holds, for each solid, the tested field of the drive
    and of every other object. feed is the peak current in amperes that
    flows in the direction of the voltage rise.
    """

    wire: object | None
    bodies: tuple[Currents, ...]
    incident: tuple[torch.Tensor, ...]
    feed: torch.Tensor
    k: float


def _solids(dielectrics):
    """Snapshot each closed surface and validate its relative permittivity."""
    surfaces, epsilon = [], []
    for name, entry in dielectrics.items():
        if not isinstance(entry, tuple) or len(entry) != 2 or not isinstance(entry[0], Surface):
            raise ValueError(
                f"dielectric {name!r} must be (closed surface, relative permittivity)"
            )
        if _shape(entry[1], "epsilon_r") != ():
            raise ValueError(f"dielectric {name!r} requires one scalar relative permittivity")
        surface = mesh.snapshot(entry[0], closed=True)
        surfaces.append(surface)
        # The validated tensor keeps any derivative of a live permittivity.
        epsilon += _materials(entry[1], (surface,))
    return tuple(surfaces), tuple(epsilon)


def _excitation(system, drive, tubes, solids, voltage):
    """Tested peak excitation per block. Exactly one conductor carries the source."""
    driven = [t for t in tubes if t.drive is not None]
    if len(driven) + (drive is not None) != 1:
        raise ValueError("drive exactly one wire or round span")
    # A passive wire has no drive and receives zeros.
    rhs = [] if system is None else [_wire.rhs(system, drive)]
    for tube in tubes:
        if tube.drive is None:
            rhs.append(voltage.new_zeros(tube.surface.n))
        else:
            rhs.append(torch.tensor(tube.drive, dtype=torch.complex128) * voltage)
    rhs += [voltage.new_zeros(2 * s.n) for s in solids]
    return tuple(rhs)


def _operators(system, tubes, solids, epsilon, k):
    """Join the retained wire operator with the surface reactions."""
    metals = tuple(t.surface for t in tubes)
    if system is not None:
        for surface in solids:
            _wire_solid.check_clearance(system, surface)
    shifts = tuple(torch.zeros(3, dtype=torch.float64) for _ in metals + solids)
    ops = Reactions(k, _ORDER, _MUTUAL_ORDER).assemble(
        metals, solids, (None,) * len(metals), shifts, epsilon
    )
    if system is None:
        return ops
    samples = _wire.samples(system, _MUTUAL_ORDER)
    # The wire becomes block 0, so every surface block moves up by one.
    lower = {(i + 1, j + 1): block for (i, j), block in ops.lower.items()}
    for i, body in enumerate(metals + solids, 1):
        kernel = _wire_round.cross if i <= len(metals) else _wire_solid.cross
        lower[i, 0] = _wire.lift(system, kernel(body, samples, k, order=_MUTUAL_ORDER))
    wire = system.matrix.to(torch.complex128)
    return Operators((wire, *ops.diagonal), lower, len(solids))


def solve(system, drive, tubes, dielectrics, hz, voltage, *, max_matrix_bytes):
    """Solve the joint currents for one voltage source in free space.

    system is the retained wire preparation or None, with drive its
    voltage source or None when a round span is driven. tubes come from
    the route lowering and dielectrics maps each name to a closed surface
    and its relative permittivity. hz is the frequency in hertz and voltage
    the complex peak volts. max_matrix_bytes caps the full dense matrix.
    """
    tubes = tuple(tubes)
    solids, epsilon = _solids(dielectrics)
    if not tubes and not solids:
        raise ValueError("a joint solve needs a round conductor or a dielectric solid")
    k = float(hz) * K_PER_HZ
    voltage = torch.as_tensor(voltage, dtype=torch.complex128)
    if voltage.ndim:
        raise ValueError("voltage must be one complex peak value in volts")

    wires = 0 if system is None else system.plan.n
    rounds = sum(t.surface.n for t in tubes)
    budget.guard(
        wires + rounds + 2 * sum(s.n for s in solids),
        bodies=len(tubes) + len(solids) + (system is not None),
        circular=rounds,
        max_matrix_bytes=max_matrix_bytes,
        order=_ORDER,
        gradients=live((*epsilon, voltage, None if system is None else system.matrix)),
    )
    rhs = _excitation(system, drive, tubes, solids, voltage)
    parts, incident, _ = _operators(system, tubes, solids, epsilon, k).solve(rhs)

    first = system is not None
    zero = torch.zeros(3, dtype=torch.float64)
    currents = [
        Currents(t.surface, zero, j) for t, j in zip(tubes, parts[first:], strict=False)
    ]
    for surface, u in zip(solids, parts[first + len(tubes) :], strict=True):
        currents.append(Currents(surface, zero, u[: surface.n], u[surface.n :]))

    response = None if system is None else _wire.response(system, parts[0], drive)
    if drive is not None:
        feed = response.port_currents_a[0].to(torch.complex128).reshape(())
    else:
        # The signed unit drive tests the current across the source span.
        feed = next(
            torch.tensor(t.drive, dtype=torch.complex128) @ c.j
            for t, c in zip(tubes, currents, strict=False)
            if t.drive is not None
        )
    return Coupled(
        wire=response,
        bodies=tuple(currents),
        incident=() if incident is None else incident.split([2 * s.n for s in solids]),
        feed=feed,
        k=k,
    )
