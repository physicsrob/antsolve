"""Expose a prepared sinusoidal wire system to a coupled surface solve.

The wire keeps its own matrix, basis and report. This module only samples
its local test functions for mutual reactions, reduces local reactions to
basis coefficients, and builds the excitation and the response.

On each internal interval the local functions of the arc length s from the
center are 1, sin(ks) and cos(ks) - 1. Their derivatives divided by k are
0, cos(ks) and -sin(ks).
"""

from dataclasses import dataclass

import numpy as np
import torch

from .. import sinusoidal


def _array(value):
    """Read detached wire data for clearance checks and quadrature planning."""
    data = value.detach().cpu()
    try:
        return data.numpy()
    except RuntimeError:
        # Some torch.func wrappers expose scalar values but no NumPy storage.
        if data.dtype != torch.float64 or data.layout != torch.strided:
            raise
        flat = data.reshape(-1)
        values = (flat[i].item() for i in range(flat.numel()))
        return np.fromiter(values, dtype=np.float64, count=flat.numel()).reshape(data.shape)


@dataclass(frozen=True, eq=False)
class Samples:
    """Gauss samples of the local wire tests on n intervals with q nodes each.

    points: (n, q, 3) positions in metres.
    tangent: (n, 3) unit direction of each interval.
    current: (n, q, 3) local functions times the Gauss length in metres.
    charge: (n, q, 3) their arc-length derivatives divided by k, times the
        same Gauss length.
    """

    points: torch.Tensor
    tangent: torch.Tensor
    current: torch.Tensor
    charge: torch.Tensor


def samples(system, order):
    """Sample every internal interval of a prepared wire system.

    The intervals include the end and corner grading of the system, in its
    own order. Live wire dimensions keep their gradients.
    """
    g = system.geometry
    x, w = sinusoidal._rule(order, g.center.device)
    # The wire geometry is in wavelengths. s runs from the interval center.
    s = 0.5 * g.length[:, None] * x
    weights = 0.5 * g.length[:, None] * g.wavelength * w
    points = (g.center[:, None] + s[..., None] * g.direction[:, None]) * g.wavelength
    phase = sinusoidal.K * s
    slopes = torch.stack((torch.zeros_like(phase), phase.cos(), -phase.sin()), -1)
    return Samples(
        points,
        g.direction,
        sinusoidal._weighted_tests(s, weights),
        weights[..., None] * slopes,
    )


def lift(system, local):
    """Reduce local reactions (rows, n, 3) to basis coefficients (rows, n).

    The basis map is real, so this is a plain product without conjugation.
    """
    local = local.flatten(1)
    trial = system.trial
    if trial.is_sparse:
        return torch.sparse.mm(trial.t(), local.mT).mT
    return local @ trial.flatten(0, 1)


def _ports(system, drive):
    return () if drive is None else system._ports((drive,))


def rhs(system, drive):
    """Tested wire excitation (n,) for one peak voltage, or zeros if passive."""
    voltage = system.plan.voltage.new_zeros(system.plan.n)
    for s, weights in _ports(system, drive):
        voltage[s] += drive.peak_v * weights
    return system.mean.mH @ voltage


def response(system, coeff, drive):
    """Wire response for solved basis coefficients (n,).

    A driven wire reports its feed current. A passive wire has no ports.
    """
    return system._response(_ports(system, drive), *system._expand(coeff))
