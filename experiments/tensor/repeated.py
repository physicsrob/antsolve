"""Pure tensor shortcut for aligned, equally spaced, identical free-space rods."""

import torch


def repeated_rods(p, g, basis, order, tile, loads):
    """First block row determines all others. Only the fixed geometry is eligible.

    With direction along x and spacing along y, reversing the displacement
    along y leaves the tested scalar field unchanged. This symmetry holds
    between whole rods, not between arbitrary NEC segments.
    """
    wires = p.m.wires
    first = wires[0]
    m, count = first.n, len(wires)
    if (
        p.alg.xp is not torch
        or p.m.ground != -1
        or p.m.ek
        or loads is not None
        or p.uniform
        or count < 2
        or first.a[1] != 0
        or first.b[1] != 0
        or first.a[2] != first.b[2]
        or first.a[0] == first.b[0]
    ):
        raise ValueError("Expected an unloaded free-space row of identical rods")
    step = wires[1].a[1]
    if step <= 2 * first.radius:
        raise ValueError("Overlapping rods")
    for k, w in enumerate(wires):
        if (
            w.n != m
            or w.radius != first.radius
            or w.a != (first.a[0], k * step, first.a[2])
            or w.b != (first.b[0], k * step, first.b[2])
        ):
            raise ValueError("Array has lost translation or reflection symmetry")
    reference = p.geometry()
    for val, expected in zip(vars(g).values(), vars(reference).values(), strict=True):
        if val.requires_grad or not torch.equal(val, expected):
            raise ValueError(
                "Arbitrary geometry edits or geometry gradients require the general fill"
            )
    # Construct the matrix of small blocks explicitly so all experiments
    # retain the same dense solution, solver tolerance and near interactions.
    first_row = p.block(g, basis, slice(0, m), order).view(m, count, m).transpose(0, 1)
    indices = torch.arange(count, device=g.center.device)
    separation = (indices[:, None] - indices[None, :]).abs()
    return first_row[separation].transpose(1, 2).reshape(p.n, p.n)
