"""Electrostatic loading on one radiating tube, for the controlled decompositions."""

from unittest.mock import patch

import torch

from antsolve.solvers.joint import _jacket, _polarization, _sheets


def solve(problem, jacket, *, gram=None, trace=None, metric=None):
    """Keep the metal equation and replace just the polarization blocks.

    Setting the projected current to zero confines the correction to
    the scalar potential. Use a Coulomb kernel in the same normalization.
    The radial and end-face studies can supply their own trace and metric.
    """

    def blocks(metals, k, layers, shifts, order, mutual_order, cache, resistance):
        (tube,), (layer,) = metals, layers
        outer = layer.outer_radius
        t = _polarization.trace(tube) if trace is None else torch.as_tensor(trace)
        m = (
            _polarization.material(tube, outer, order=order)
            if metric is None
            else torch.as_tensor(metric)
        )
        g = (
            _sheets.gram(tube, outer, order, cache, k=0, ends=False)
            if gram is None
            else torch.as_tensor(gram)
        )
        d = _sheets.divergence(tube, k)
        tested = t.T @ g
        bound = tested @ t
        link = (tested[:, : len(d)] @ d).T.to(torch.complex128)
        return (bound + bound.T) * 0.5, link, torch.zeros_like(link), (m,)

    with patch.object(_jacket, "_blocks", blocks):
        return problem.solve(jacket=jacket)
