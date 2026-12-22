"""Recover the radial profiles condensed out of the routed jacket solve."""

from unittest.mock import patch

import numpy as np
import torch

from antsolve.solvers.joint import _polarization as basis


def _expand(matrix, fixed):
    """The discarded rows of the material gradient vanish at the minimum."""
    size = fixed.shape[-1]
    gram = matrix[..., size:, size:]
    if not gram.shape[-1]:
        return fixed
    rhs = -matrix[..., size:, :size] @ fixed[..., None]
    scale = 1 / np.sqrt(gram.diagonal(axis1=-2, axis2=-1))
    system = scale[..., :, None] * gram * scale[..., None, :]
    free = scale * np.linalg.solve(system, scale[..., :, None] * rhs)[..., 0]
    return np.concatenate((fixed, free), axis=-1)


def recover(tube, b, p, *, order=10):
    """Expand retained fluxes to the local columns of _polarization._station.

    Input p is a vector of retained polarization coefficients with any
    annular ends. Each result row holds one panel's main coefficients
    followed by the extra radial profiles at left, right and bubble.
    """
    saved = []
    eliminate = basis._eliminate

    def capture(gram, extra):
        saved.append(gram.numpy())
        return eliminate(gram, extra)

    with torch.no_grad(), patch.object(basis, "_eliminate", capture):
        radius = torch.as_tensor(b, dtype=torch.float64)
        reduced = basis.material(tube, radius, order=order, ends=True).numpy()
    local, joined = saved
    p = np.asarray(p)
    full = _expand(joined, p)
    # The last shared unknowns are the extra radial profiles at joined
    # rings. On open tubes their two rim values already belong to p.
    main = basis._indices(tube)
    nodes = basis._nodes(tube, len(p), basis._EXTRA)
    if not tube.closed:
        rims = basis._rims(len(p))
        modes = 2 * tube.m + 1
        main[0, 2 * modes], main[-1, 3 * modes] = rims[:, 0]
        nodes[0, 0], nodes[-1, 1] = rims[:, 1:]
    slots = np.column_stack((main, nodes.reshape(tube.panels, -1)))
    values = np.where(slots >= 0, full[slots], 0)
    expanded = _expand(local, values)
    direct = np.einsum("ni,nij,nj->", expanded.conj(), local, expanded)
    np.testing.assert_allclose(direct, np.vdot(p, reduced @ p), rtol=1e-9, atol=0)
    return expanded
