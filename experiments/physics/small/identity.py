"""Differentiate both sides of the graph-cycle identity on a branched mesh."""

import torch

from antsolve.solvers.kernels import _wire_plan
from antsolve.solvers.problem import Sampling, Wires
from antsolve.solvers.sinusoidal import K, open_trial

from .split import weights
from .square import real


def _shared(t, hz):
    # Two adjacent cells with opposite currents on a shared edge, one
    # open spur, assorted reversed wires and unequal junction radii.
    points = real(
        (
            (0, 0, 0),
            (1, 0, 0),
            (2, -0.1, 0.2),
            (0, 0.7, 0.1),
            (0.8, 1, 0),
            (2, 1.4, 0),
            (0.75, 2, 0.4),
        )
    )
    motion = real(
        (
            (0, 0, 0),
            (0.1, 0, 0),
            (0, 0.2, 0),
            (0, -0.2, 0),
            (0.3, 0.1, 0.4),
            (0, -0.1, 0.1),
            (0.2, 0.1, 0),
        )
    )
    edges = ((0, 1), (4, 1), (4, 3), (0, 3), (1, 2), (5, 2), (5, 4), (4, 6))
    counts = (3, 2, 5, 4, 1, 3, 4, 2)
    radii = real([0.9, 0.6, 1, 0.8, 0.7, 0.4, 0.3, 0.5]) * 1e-3
    wires = Wires(tuple(points + t * motion), edges, tuple(radii + t * radii.flip(0)))
    plan, g = _wire_plan(wires, Sampling((1,) * 8, counts), hz, integrated=True)
    signed = real(((1, -1, 1, -1, 0, 0, 0, 0), (0, 1, 0, 0, 1, -1, 1, 0))).mT
    q = signed.repeat_interleave(torch.tensor(counts), dim=0)
    trial = open_trial(plan, g).real
    u = weights(g, trial, q)
    result = trial.flatten(0, 1) @ u
    a, b, c = result.view(-1, 3, 2).unbind(1)
    h = K * g.length[:, None] / 2
    return u, torch.stack((a - q, h * b, h.square() * c))


def check_identity(hz):
    t = real(0.0)
    ad = torch.autograd.forward_ad
    with ad.dual_level():
        u, error = _shared(ad.make_dual(t, real(1.0)), hz)
        _, du = ad.unpack_dual(u)
        r, dr = ad.unpack_dual(error)
    step = 1e-5
    fd = (_shared(t + step, hz)[0] - _shared(t - step, hz)[0]) / (2 * step)
    return dict(
        hz=hz,
        error=float(r.abs().max()),
        slope=float(dr.abs().max()),
        du=float(du.abs().max()),
        fd_error=float((du - fd).abs().max()),
    )
